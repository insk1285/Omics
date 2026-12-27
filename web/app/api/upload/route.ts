import { handleUpload, type HandleUploadBody } from "@vercel/blob/client";
import { currentUser } from "@/lib/auth";
import { ID_RE, RETENTION_DAYS } from "@/lib/jobs";

const MAX_BYTES = 300 * 1024 * 1024;

export async function POST(req: Request) {
  const body = (await req.json()) as HandleUploadBody;
  try {
    const result = await handleUpload({
      body,
      request: req,
      onBeforeGenerateToken: async (pathname) => {
        if (!(await currentUser())) throw new Error("not signed in");
        const m = pathname.match(/^uploads\/([a-z0-9]+)\/(counts|samples)\.(tsv|csv|txt|tsv\.gz|csv\.gz)$/);
        if (!m || !ID_RE.test(m[1])) throw new Error("invalid upload path");
        return { maximumSizeInBytes: MAX_BYTES, addRandomSuffix: false, allowOverwrite: true, ttlDays: RETENTION_DAYS };
      },
    });
    return Response.json(result);
  } catch (e) {
    return Response.json({ error: (e as Error).message }, { status: 400 });
  }
}
