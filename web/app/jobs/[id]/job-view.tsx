"use client";
import { useEffect, useState } from "react";

type Job = { id: string; project: string; state: string; detail?: string; errors?: string[]; createdAt: string; finishedAt?: string };
const STEPS = [["setup", "환경 준비"], ["running", "분석 중"], ["done", "완료"]] as const;

export default function JobView({ id }: { id: string }) {
  const [job, setJob] = useState<Job | null>(null);
  const [err, setErr] = useState("");
  useEffect(() => {
    let stop = false;
    async function poll() {
      const r = await fetch(`/api/jobs/${id}`, { cache: "no-store" });
      const j = await r.json();
      if (stop) return;
      if (!r.ok) { setErr(j.error ?? "조회 실패"); return; }
      setJob(j);
      if (!["done", "rejected", "failed"].includes(j.state)) setTimeout(poll, 8000);
    }
    poll();
    return () => { stop = true; };
  }, [id]);

  if (err) return <p className="err">{err}</p>;
  if (!job) return <p className="muted">불러오는 중…</p>;
  const idx = STEPS.findIndex(([s]) => s === job.state);
  return (
    <>
      <h1>{job.project}</h1>
      <p className="muted">접수 {new Date(job.createdAt).toLocaleString("ko-KR")} · 이 페이지 주소를 저장해 두면 나중에 다시 볼 수 있습니다 (7일간).</p>
      <div className="steps">{STEPS.map(([s, t], i) => <span key={s} className={i <= idx ? "on" : ""}>{t}</span>)}</div>
      {["queued", "setup", "running"].includes(job.state) && <p className="muted">보통 3–10분 걸립니다. 이 창을 닫아도 분석은 계속됩니다.</p>}
      {job.state === "rejected" && (
        <div className="card"><p className="err">입력 파일 검증에서 멈췄습니다. 아래 내용을 고쳐 다시 올려 주세요.</p>
          <ul>{job.errors?.map((e, i) => <li key={i}>{e}</li>)}</ul><a href="/new">새로 의뢰하기</a></div>
      )}
      {job.state === "failed" && (
        <div className="card"><p className="err">분석 중 오류가 났습니다: {job.detail}</p>
          {job.errors?.length ? <pre style={{ whiteSpace: "pre-wrap", fontSize: 12 }}>{job.errors.join("\n")}</pre> : null}<a href="/new">새로 의뢰하기</a></div>
      )}
      {job.state === "done" && (
        <>
          <p>
            <a href={`/api/jobs/${id}/file?kind=html`} target="_blank" rel="noreferrer"><button>리포트 새 창으로 열기</button></a>{" "}
            <a href={`/api/jobs/${id}/file?kind=zip`}><button className="secondary">전체 결과 다운로드 (표 + 그림, zip)</button></a>
          </p>
          <iframe src={`/api/jobs/${id}/file?kind=html`} sandbox="" title="report" />
        </>
      )}
      <p><a href="/new">← 새 분석 의뢰</a></p>
    </>
  );
}
