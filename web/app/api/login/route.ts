import { labelForCode, setSession } from "@/lib/auth";

export async function POST(req: Request) {
  const { code } = (await req.json().catch(() => ({}))) as { code?: string };
  const label = typeof code === "string" ? labelForCode(code) : null;
  if (!label) {
    await new Promise((r) => setTimeout(r, 800)); // slow down guessing
    return Response.json({ error: "접근 코드가 올바르지 않습니다." }, { status: 401 });
  }
  await setSession(label);
  return Response.json({ ok: true });
}
