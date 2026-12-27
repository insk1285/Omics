import { del, list } from "@vercel/blob";
import { RETENTION_DAYS } from "@/lib/jobs";

/** Daily: deletes uploads and results older than the retention period. */
export async function GET(req: Request) {
  if (req.headers.get("authorization") !== `Bearer ${process.env.CRON_SECRET}`) return new Response("unauthorized", { status: 401 });
  const cutoff = Date.now() - RETENTION_DAYS * 24 * 3600 * 1000;
  let cursor: string | undefined;
  let deleted = 0;
  do {
    const page = await list({ cursor, limit: 1000 });
    const old = page.blobs.filter((b) => new Date(b.uploadedAt).getTime() < cutoff).map((b) => b.url);
    if (old.length) await del(old);
    deleted += old.length;
    cursor = page.hasMore ? page.cursor : undefined;
  } while (cursor);
  return Response.json({ deleted });
}
