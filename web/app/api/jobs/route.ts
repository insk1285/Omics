import { Sandbox } from "@vercel/sandbox";
import { currentUser } from "@/lib/auth";
import { checkProject, ID_RE, readBlobBuffer, writeJob, type Job } from "@/lib/jobs";

export const maxDuration = 120;

const REPO = process.env.OMICS_REPO_URL ?? "https://github.com/insk1285/Omics.git";
const REVISION = process.env.OMICS_REPO_REVISION ?? "main";

export async function POST(req: Request) {
  const owner = await currentUser();
  if (!owner) return Response.json({ error: "로그인이 필요합니다." }, { status: 401 });
  const body = (await req.json().catch(() => null)) as
    | { id?: string; countsName?: string; samplesName?: string; project?: unknown; consent?: boolean }
    | null;
  if (!body?.id || !ID_RE.test(body.id)) return Response.json({ error: "invalid job id" }, { status: 400 });
  if (!body.consent) return Response.json({ error: "연구용 사용과 보관 기간에 동의해야 합니다." }, { status: 400 });
  const okName = (n?: string, kind?: string) => !!n && new RegExp(`^${kind}\\.(tsv|csv|txt|tsv\\.gz|csv\\.gz)$`).test(n);
  if (!okName(body.countsName, "counts") || !okName(body.samplesName, "samples"))
    return Response.json({ error: "invalid file names" }, { status: 400 });

  let project;
  try {
    project = checkProject(body.project);
  } catch (e) {
    return Response.json({ error: (e as Error).message }, { status: 400 });
  }
  // the workflow compares exactly two levels: restrict each contrast to its two groups
  const contrasts = project.contrasts.map((c) => ({ ...c, filter: { ...c.filter, [c.factor]: [c.numerator, c.denominator] } }));
  const projectJson = JSON.stringify({ project: project.project, species: "Homo sapiens", contrasts,
  literature: project.literature, literature_context: project.literature_context }, null, 1);

  const id = body.id;
  const counts = await readBlobBuffer(`uploads/${id}/${body.countsName}`);
  const samples = await readBlobBuffer(`uploads/${id}/${body.samplesName}`);
  if (!counts || !samples) return Response.json({ error: "업로드한 파일을 찾을 수 없습니다." }, { status: 400 });

  const job: Job = {
    id, owner, project: project.project, createdAt: new Date().toISOString(), state: "queued",
    countsName: body.countsName!, samplesName: body.samplesName!, sandbox: `job-${id}`,
  };
  await writeJob(job);

  const sandbox = await Sandbox.create({
    name: job.sandbox,
    source: { type: "git", url: REPO, revision: REVISION, depth: 1 },
    resources: { vcpus: 4 },
    timeout: 40 * 60 * 1000,
    persistent: false,
    region: "icn1",
  });
  const enc = (s: string) => Buffer.from(s);
  await sandbox.writeFiles([
    { path: `/vercel/job/in/${body.countsName}`, content: counts },
    { path: `/vercel/job/in/${body.samplesName}`, content: samples },
    { path: "/vercel/job/in/counts_name", content: enc(body.countsName!) },
    { path: "/vercel/job/in/samples_name", content: enc(body.samplesName!) },
    { path: "/vercel/job/in/project.json", content: enc(projectJson) },
  ]);
  await sandbox.runCommand({ cmd: "bash", args: ["/vercel/Omics/web/worker/run_job.sh"], detached: true });
  job.state = "setup";
  await writeJob(job);
  return Response.json({ id });
}
