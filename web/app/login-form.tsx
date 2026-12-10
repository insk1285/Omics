"use client";
import { useState } from "react";

export default function LoginForm() {
  const [code, setCode] = useState("");
  const [err, setErr] = useState("");
  const [busy, setBusy] = useState(false);
  async function submit(e: React.FormEvent) {
    e.preventDefault();
    setBusy(true);
    setErr("");
    const r = await fetch("/api/login", { method: "POST", headers: { "content-type": "application/json" }, body: JSON.stringify({ code }) });
    setBusy(false);
    if (r.ok) location.href = "/new";
    else setErr((await r.json()).error ?? "로그인 실패");
  }
  return (
    <form className="card" onSubmit={submit} style={{ maxWidth: 420 }}>
      <label htmlFor="code">접근 코드</label>
      <input id="code" type="password" value={code} onChange={(e) => setCode(e.target.value)} autoComplete="off" />
      <p><button disabled={busy || code.length < 4}>로그인</button></p>
      {err && <p className="err">{err}</p>}
    </form>
  );
}
