import { createHmac, timingSafeEqual } from "node:crypto";
import { cookies } from "next/headers";

// ACCESS_CODES="clientA:longcode1,clientB:longcode2"  (label:code pairs, set in Vercel env)
const COOKIE = "om_session";

function secret(): string {
  const s = process.env.SESSION_SECRET;
  if (!s || s.length < 32) throw new Error("SESSION_SECRET is not configured");
  return s;
}

function sign(label: string): string {
  return `${label}.${createHmac("sha256", secret()).update(label).digest("hex")}`;
}

export function labelForCode(code: string): string | null {
  for (const pair of (process.env.ACCESS_CODES ?? "").split(",")) {
    const i = pair.indexOf(":");
    if (i < 1) continue;
    const label = pair.slice(0, i).trim();
    const expected = Buffer.from(pair.slice(i + 1).trim());
    const given = Buffer.from(code.trim());
    if (expected.length >= 12 && expected.length === given.length && timingSafeEqual(expected, given)) return label;
  }
  return null;
}

export async function setSession(label: string) {
  (await cookies()).set(COOKIE, sign(label), { httpOnly: true, secure: true, sameSite: "lax", path: "/", maxAge: 60 * 60 * 12 });
}

export async function clearSession() {
  (await cookies()).delete(COOKIE);
}

/** Returns the client label of the signed-in user, or null. */
export async function currentUser(): Promise<string | null> {
  const v = (await cookies()).get(COOKIE)?.value;
  if (!v) return null;
  const label = v.slice(0, v.lastIndexOf("."));
  const a = Buffer.from(v);
  const b = Buffer.from(sign(label));
  return a.length === b.length && timingSafeEqual(a, b) ? label : null;
}
