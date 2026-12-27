import { get } from "@vercel/blob";
import { currentUser } from "@/lib/auth";
import { jobPath, readJob } from "@/lib/jobs";

/** Streams the private report or results archive to the job's owner. */
export async function GET(req: Request, ctx: { params: Promise<{ id: string }> }) {
  const owner = await currentUser();
  if (!owner) return new Response("로그인이 필요합니다.", { status: 401 });
  const { id } = await ctx.params;
  const job = await readJob(id);
  if (!job || job.owner !== owner || job.state !== "done") return new Response("not found", { status: 404 });
  const kind = new URL(req.url).searchParams.get("kind") === "zip" ? "zip" : "html";
  const name = kind === "zip" ? "results.zip" : "report.html";
  const r = await get(jobPath(id, name), { access: "private" });
  if (!r) return new Response("not found", { status: 404 });
  const safe = job.project.replace(/[^A-Za-z0-9_.-]+/g, "_");
  return new Response(r.stream, {
    headers: {
      "content-type": kind === "zip" ? "application/zip" : "text/html; charset=utf-8",
      "content-disposition": kind === "zip" ? `attachment; filename="${safe}_results.zip"` : "inline",
      "cache-control": "private, no-store",
      "x-content-type-options": "nosniff",
    },
  });
}
