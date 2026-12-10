import { get, put } from "@vercel/blob";

export const RETENTION_DAYS = 7;

export type Contrast = {
  id: string; factor: string; numerator: string; denominator: string;
  covariates?: string[]; paired_by?: string | null; filter?: Record<string, string[]>;
};

export type Job = {
  id: string; owner: string; project: string; createdAt: string;
  state: "queued" | "setup" | "running" | "done" | "rejected" | "failed";
  detail?: string; sandbox?: string; countsName: string; samplesName: string;
  errors?: string[]; finishedAt?: string;
};

export const ID_RE = /^[a-z0-9]{16,40}$/;
const SAFE = /^[A-Za-z0-9 _.()+-]{1,80}$/;

export function jobPath(id: string, name: string) {
  return `jobs/${id}/${name}`;
}

export async function readJob(id: string): Promise<Job | null> {
  if (!ID_RE.test(id)) return null;
  const r = await get(jobPath(id, "job.json"), { access: "private", useCache: false });
  if (!r) return null;
  return JSON.parse(await new Response(r.stream).text()) as Job;
}

export async function writeJob(job: Job) {
  await put(jobPath(job.id, "job.json"), JSON.stringify(job), {
    access: "private", contentType: "application/json", allowOverwrite: true, addRandomSuffix: false,
  });
}

export async function readBlobBuffer(path: string): Promise<Buffer | null> {
  const r = await get(path, { access: "private", useCache: false });
  if (!r) return null;
  return Buffer.from(await new Response(r.stream).arrayBuffer());
}

/** Validates the contrast definitions sent by the browser before anything runs. */
export const CONTEXT_RE = /^[A-Za-z0-9 ,'_.()+-]{2,60}$/;

export function checkProject(p: unknown): { project: string; contrasts: Contrast[]; literature: boolean; literature_context: string[] } {
  if (!p || typeof p !== "object") throw new Error("project missing");
  const o = p as { project?: unknown; contrasts?: unknown; literature?: unknown; literature_context?: unknown };
  const name = String(o.project ?? "").trim();
  if (!SAFE.test(name)) throw new Error("project name: 1-80 letters, digits, spaces or _.-()+");
  if (!Array.isArray(o.contrasts) || o.contrasts.length < 1 || o.contrasts.length > 12) throw new Error("1 to 12 contrasts");
  const contrasts = o.contrasts.map((c: Contrast, i: number) => {
    for (const k of ["id", "factor", "numerator", "denominator"] as const) {
      if (typeof c?.[k] !== "string" || !SAFE.test(c[k])) throw new Error(`contrast ${i + 1}: invalid ${k}`);
    }
    if (c.numerator === c.denominator) throw new Error(`contrast ${i + 1}: numerator equals denominator`);
    const covariates = (c.covariates ?? []).filter((x) => SAFE.test(x));
    const filter: Record<string, string[]> = {};
    for (const [k, v] of Object.entries(c.filter ?? {})) {
      if (SAFE.test(k) && Array.isArray(v)) filter[k] = v.map(String).filter((x) => SAFE.test(x));
    }
    return { id: c.id, factor: c.factor, numerator: c.numerator, denominator: c.denominator, covariates,
             paired_by: c.paired_by && SAFE.test(c.paired_by) ? c.paired_by : null, filter };
  });
  const ctx = Array.isArray(o.literature_context) ? o.literature_context.map((x) => String(x).trim()) : [];
  if (ctx.length > 3 || ctx.some((x) => !CONTEXT_RE.test(x))) throw new Error("literature keywords: up to 3, 2-60 English letters, digits or ,'_.()+-");
  return { project: name, contrasts, literature: o.literature !== false, literature_context: ctx };
}
