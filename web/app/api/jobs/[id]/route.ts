import { Sandbox } from "@vercel/sandbox";
import { put } from "@vercel/blob";
import { currentUser } from "@/lib/auth";
import { jobPath, readJob, writeJob, type Job } from "@/lib/jobs";

export const maxDuration = 120;

/** Status poll. Also moves finished results from the sandbox into private Blob storage and stops the sandbox. */
export async function GET(_req: Request, ctx: { params: Promise<{ id: string }> }) {
  const owner = await currentUser();
  if (!owner) return Response.json({ error: "로그인이 필요합니다." }, { status: 401 });
  const { id } = await ctx.params;
  const job = await readJob(id);
  if (!job || job.owner !== owner) return Response.json({ error: "not found" }, { status: 404 });
  if (["done", "rejected", "failed"].includes(job.state)) return Response.json(job);

  let sandbox: Sandbox;
  try {
    sandbox = await Sandbox.get({ name: job.sandbox!, resume: false });
  } catch {
    job.state = "failed";
    job.detail = "분석 환경이 종료되었습니다 (시간 초과).";
    await writeJob(job);
    return Response.json(job);
  }
  const raw = await sandbox.readFileToBuffer({ path: "/vercel/job/status.json" }).catch(() => null);
  if (!raw) {
    if (sandbox.status !== "running" && sandbox.status !== "pending") {
      job.state = "failed";
      job.detail = "분석 환경이 종료되었습니다 (시간 초과).";
      await writeJob(job);
    }
    return Response.json(job);
  }
  const st = JSON.parse(raw.toString()) as { state: Job["state"]; detail: string };
  job.state = st.state;
  job.detail = st.detail;
  if (st.state === "done") {
    const report = await sandbox.readFileToBuffer({ path: "/vercel/job/out_parent/result/report.html" });
    const zip = await sandbox.readFileToBuffer({ path: "/vercel/job/results.zip" });
    if (!report || !zip) {
      job.state = "failed";
      job.detail = "결과 파일을 찾을 수 없습니다.";
    } else {
      const opt = { access: "private" as const, allowOverwrite: true, addRandomSuffix: false };
      await put(jobPath(id, "report.html"), report, { ...opt, contentType: "text/html; charset=utf-8" });
      await put(jobPath(id, "results.zip"), zip, { ...opt, contentType: "application/zip" });
    }
  } else if (st.state === "rejected") {
    const v = await sandbox.readFileToBuffer({ path: "/vercel/job/validation.json" }).catch(() => null);
    job.errors = v ? (JSON.parse(v.toString()).errors as string[]) : ["입력 검증 실패"];
  } else if (st.state === "failed") {
    const log = await sandbox.readFileToBuffer({ path: "/vercel/job/run.log" }).catch(() => null);
    job.errors = log ? log.toString().split("\n").filter((l) => l && !l.includes("Warning")).slice(-8) : [];
  }
  if (["done", "rejected", "failed"].includes(job.state)) {
    job.finishedAt = new Date().toISOString();
    await sandbox.stop().catch(() => undefined);
  }
  await writeJob(job);
  return Response.json(job);
}

