"use client";
import { upload } from "@vercel/blob/client";
import { useMemo, useState } from "react";

type Row = Record<string, string>;
type C = { id: string; factor: string; numerator: string; denominator: string; covariates: string[]; paired_by: string; fcol: string; fvals: string[] };

const SAFE = /^[A-Za-z0-9 _.()+-]{1,80}$/;

function splitLine(line: string, sep: string) {
  return line.replace(/\r$/, "").split(sep).map((x) => x.trim().replace(/^"|"$/g, ""));
}
function sepOf(name: string, first: string) {
  return /\.csv(\.gz)?$/i.test(name) ? "," : first.includes("\t") ? "\t" : ",";
}
function ext(name: string) {
  const m = name.toLowerCase().match(/\.(tsv|csv|txt)(\.gz)?$/);
  return m ? m[0].slice(1) : null;
}

export default function NewJob({ user }: { user: string }) {
  const [counts, setCounts] = useState<File | null>(null);
  const [countCols, setCountCols] = useState<string[]>([]);
  const [samplesFile, setSamplesFile] = useState<File | null>(null);
  const [rows, setRows] = useState<Row[]>([]);
  const [cols, setCols] = useState<string[]>([]);
  const [project, setProject] = useState("");
  const [contrasts, setContrasts] = useState<C[]>([]);
  const [consent, setConsent] = useState(false);
  const [litOn, setLitOn] = useState(true);
  const [litCtx, setLitCtx] = useState("");
  const ctxTerms = litCtx.split(";").map((x) => x.trim()).filter(Boolean);
  const ctxOk = ctxTerms.length <= 3 && ctxTerms.every((x) => /^[A-Za-z0-9 ,'_.()+-]{2,60}$/.test(x));
  const [msg, setMsg] = useState("");
  const [busy, setBusy] = useState(false);

  async function onCounts(f: File | null) {
    setCounts(f);
    setCountCols([]);
    if (!f) return;
    if (/\.gz$/i.test(f.name)) return; // header check happens on the server for compressed files
    const head = await f.slice(0, 256 * 1024).text();
    const first = head.split("\n")[0];
    setCountCols(splitLine(first, sepOf(f.name, first)).slice(1));
  }
  async function onSamples(f: File | null) {
    setSamplesFile(f);
    setRows([]);
    setCols([]);
    setContrasts([]);
    if (!f) return;
    const text = await f.text();
    const lines = text.split("\n").filter((l) => l.trim());
    const sep = sepOf(f.name, lines[0]);
    const header = splitLine(lines[0], sep);
    setCols(header);
    setRows(lines.slice(1).map((l) => Object.fromEntries(splitLine(l, sep).map((v, i) => [header[i], v]))));
  }
  const factors = cols.filter((c) => c !== "sample_id");
  const levels = (col: string) => Array.from(new Set(rows.map((r) => r[col]).filter(Boolean))).sort();

  const checks = useMemo(() => {
    const out: { level: "err" | "warn" | "ok"; text: string }[] = [];
    if (cols.length && !cols.includes("sample_id")) out.push({ level: "err", text: "샘플 정보 파일에 sample_id 열이 필요합니다." });
    if (rows.length && countCols.length) {
      const ids = rows.map((r) => r.sample_id);
      const missing = ids.filter((s) => !countCols.includes(s));
      if (missing.length) out.push({ level: "err", text: `count table에 없는 샘플: ${missing.slice(0, 6).join(", ")}${missing.length > 6 ? " …" : ""}` });
      else out.push({ level: "ok", text: `샘플 ${ids.length}개가 count table 열과 모두 일치합니다.` });
    }
    for (const c of cols) if (!SAFE.test(c)) out.push({ level: "err", text: `열 이름 "${c}"에는 영문, 숫자, 공백, _.-()+ 만 쓸 수 있습니다.` });
    return out;
  }, [cols, rows, countCols]);

  function addContrast() {
    const f = factors[0] ?? "";
    const lv = levels(f);
    setContrasts([...contrasts, { id: lv.length > 1 ? `${lv[1]}_vs_${lv[0]}` : "", factor: f, numerator: lv[1] ?? "", denominator: lv[0] ?? "", covariates: [], paired_by: "", fcol: "", fvals: [] }]);
  }
  function update(i: number, patch: Partial<C>) {
    setContrasts(contrasts.map((c, j) => {
      if (j !== i) return c;
      const n = { ...c, ...patch };
      if (patch.factor !== undefined) {
        const lv = levels(n.factor);
        n.numerator = lv[1] ?? ""; n.denominator = lv[0] ?? "";
        n.covariates = n.covariates.filter((x) => x !== n.factor);
      }
      if (patch.factor !== undefined || patch.numerator !== undefined || patch.denominator !== undefined)
        n.id = `${n.numerator}_vs_${n.denominator}`.replace(/[^A-Za-z0-9_.-]+/g, "_");
      return n;
    }));
  }
  function relabelings(c: C) {
    const a = groupSize(c, c.numerator), b = groupSize(c, c.denominator);
    if (c.paired_by) return 2 ** Math.min(a, b);
    let r = 1;
    for (let k = 1; k <= Math.min(a, b); k++) r = (r * (a + b - k + 1)) / k;
    return Math.round(r);
  }
  function groupSize(c: C, level: string) {
    return rows.filter((r) => r[c.factor] === level && (!c.fcol || !c.fvals.length || c.fvals.includes(r[c.fcol]))).length;
  }

  const ready = counts && samplesFile && rows.length && contrasts.length && consent && SAFE.test(project) && (!litOn || ctxOk) &&
    !checks.some((x) => x.level === "err") &&
    contrasts.every((c) => c.numerator && c.denominator && c.numerator !== c.denominator && SAFE.test(c.id) &&
      groupSize(c, c.numerator) >= 2 && groupSize(c, c.denominator) >= 2);

  async function submit() {
    if (!counts || !samplesFile) return;
    const ce = ext(counts.name), se = ext(samplesFile.name);
    if (!ce || !se) { setMsg("파일 형식은 .tsv, .csv, .txt (또는 .gz)여야 합니다."); return; }
    setBusy(true);
    try {
      const id = crypto.randomUUID().replace(/-/g, "");
      const countsName = `counts.${ce.replace("txt", "tsv")}`;
      const samplesName = `samples.${se.replace("txt", "tsv")}`;
      setMsg("count table 업로드 중…");
      await upload(`uploads/${id}/${countsName}`, counts, { access: "private", handleUploadUrl: "/api/upload", multipart: counts.size > 50e6 });
      setMsg("샘플 정보 업로드 중…");
      await upload(`uploads/${id}/${samplesName}`, samplesFile, { access: "private", handleUploadUrl: "/api/upload" });
      setMsg("분석 환경 준비 중…");
      const body = {
        id, countsName, samplesName, consent,
        project: {
          project,
          literature: litOn,
          literature_context: litOn ? ctxTerms : [],
          contrasts: contrasts.map((c) => ({
            id: c.id, factor: c.factor, numerator: c.numerator, denominator: c.denominator,
            covariates: c.covariates, paired_by: c.paired_by || null,
            filter: c.fcol && c.fvals.length ? { [c.fcol]: c.fvals } : {},
          })),
        },
      };
      const r = await fetch("/api/jobs", { method: "POST", headers: { "content-type": "application/json" }, body: JSON.stringify(body) });
      const j = await r.json();
      if (!r.ok) throw new Error(j.error ?? "작업 생성 실패");
      location.href = `/jobs/${id}`;
    } catch (e) {
      setMsg(`오류: ${(e as Error).message}`);
      setBusy(false);
    }
  }

  return (
    <>
      <h1>새 분석 의뢰</h1>
      <p className="muted">
        로그인: {user} · 올린 파일과 결과는 비공개로 보관되고 7일 뒤 자동 삭제됩니다.{" "}
        <a href="#" onClick={async (e) => { e.preventDefault(); await fetch("/api/logout", { method: "POST" }); location.href = "/"; }}>로그아웃</a>
      </p>

      <div className="card">
        <h2 style={{ marginTop: 0 }}>1. 파일 올리기</h2>
        <p className="muted">
          count table: 첫 열은 유전자 ID(HGNC symbol, Ensembl, Entrez 모두 가능), 나머지 열은 샘플별 raw integer count입니다. TPM/FPKM은 받지 않습니다.
          샘플 정보: <code>sample_id</code> 열과 그룹·성별·배치·환자 같은 설계 열. 예시: <a href="/templates/counts_example.tsv">counts</a>, <a href="/templates/samples_example.tsv">samples</a>. 시험용 공개 데이터(GSE147507, NHBE 세포 SARS-CoV-2 감염 3 vs 3): <a href="/demo/GSE147507_NHBE_counts.tsv">counts</a>, <a href="/demo/GSE147507_NHBE_samples.tsv">samples</a>
        </p>
        <div className="row">
          <div><label>Count table (.tsv/.csv)</label><input type="file" accept=".tsv,.csv,.txt,.gz" onChange={(e) => onCounts(e.target.files?.[0] ?? null)} /></div>
          <div><label>샘플 정보 (.tsv/.csv)</label><input type="file" accept=".tsv,.csv,.txt" onChange={(e) => onSamples(e.target.files?.[0] ?? null)} /></div>
        </div>
        {counts && <p className="muted">{counts.name} · {(counts.size / 1e6).toFixed(1)} MB{countCols.length ? ` · 샘플 열 ${countCols.length}개` : ""}</p>}
        {checks.map((c, i) => <p key={i} className={c.level}>{c.text}</p>)}
        {rows.length > 0 && (
          <table><thead><tr>{cols.map((c) => <th key={c}>{c}</th>)}</tr></thead>
            <tbody>{rows.slice(0, 6).map((r, i) => <tr key={i}>{cols.map((c) => <td key={c}>{r[c]}</td>)}</tr>)}</tbody></table>
        )}
        {rows.length > 6 && <p className="muted">… 총 {rows.length}개 샘플</p>}
      </div>

      {factors.length > 0 && (
        <div className="card">
          <h2 style={{ marginTop: 0 }}>2. 비교 설정</h2>
          <label>프로젝트 이름</label>
          <input type="text" value={project} onChange={(e) => setProject(e.target.value)} placeholder="예: Treated vs Control 2026" />
          <label style={{ marginTop: 12 }}>
            <input type="checkbox" checked={litOn} onChange={(e) => setLitOn(e.target.checked)} /> 유전자 논문 태깅 (PubTator3)
          </label>
          {litOn && (
            <>
              <input type="text" value={litCtx} onChange={(e) => setLitCtx(e.target.value)}
                placeholder="문헌 맥락 키워드 (영어, ;로 구분, 최대 3개). 예: COVID-19; lung" />
              {!ctxOk && <p className="err">키워드는 영어 2–60자, 최대 3개입니다.</p>}
              <p className="muted">상위 DEG와 예측된 upstream regulator의 유전자 기호, 그리고 이 키워드가 NCBI PubTator3 검색에 전송됩니다. 발현값과 샘플 정보는 전송되지 않습니다.</p>
            </>
          )}
          {contrasts.map((c, i) => (
            <div key={i} className="card">
              <div className="row">
                <div><label>비교 기준 열</label>
                  <select value={c.factor} onChange={(e) => update(i, { factor: e.target.value })}>{factors.map((f) => <option key={f}>{f}</option>)}</select></div>
                <div><label>실험군 (분자)</label>
                  <select value={c.numerator} onChange={(e) => update(i, { numerator: e.target.value })}>{levels(c.factor).map((l) => <option key={l}>{l}</option>)}</select></div>
                <div><label>대조군 (분모)</label>
                  <select value={c.denominator} onChange={(e) => update(i, { denominator: e.target.value })}>{levels(c.factor).map((l) => <option key={l}>{l}</option>)}</select></div>
                <div><label>비교 이름</label>
                  <input type="text" value={c.id} onChange={(e) => update(i, { id: e.target.value })} /></div>
              </div>
              <label>보정할 공변량 (선택)</label>
              <div className="chips">{factors.filter((f) => f !== c.factor && f !== c.paired_by).map((f) => (
                <span key={f} className="chip"><input type="checkbox" checked={c.covariates.includes(f)}
                  onChange={(e) => update(i, { covariates: e.target.checked ? [...c.covariates, f] : c.covariates.filter((x) => x !== f) })} />{f}</span>))}
              </div>
              <div className="row">
                <div><label>짝지은 설계 (같은 환자 전/후 등, 선택)</label>
                  <select value={c.paired_by} onChange={(e) => update(i, { paired_by: e.target.value, covariates: c.covariates.filter((x) => x !== e.target.value) })}>
                    <option value="">없음</option>{factors.filter((f) => f !== c.factor).map((f) => <option key={f}>{f}</option>)}</select></div>
                <div><label>샘플 범위 제한 (선택)</label>
                  <select value={c.fcol} onChange={(e) => update(i, { fcol: e.target.value, fvals: [] })}>
                    <option value="">전체 샘플</option>{factors.filter((f) => f !== c.factor).map((f) => <option key={f}>{f}</option>)}</select></div>
              </div>
              {c.fcol && <div className="chips" style={{ marginTop: 6 }}>{levels(c.fcol).map((l) => (
                <span key={l} className="chip"><input type="checkbox" checked={c.fvals.includes(l)}
                  onChange={(e) => update(i, { fvals: e.target.checked ? [...c.fvals, l] : c.fvals.filter((x) => x !== l) })} />{l}</span>))}</div>}
              <p className={groupSize(c, c.numerator) < 2 || groupSize(c, c.denominator) < 2 ? "err" : "muted"}>
                {c.numerator} {groupSize(c, c.numerator)}개 vs {c.denominator} {groupSize(c, c.denominator)}개
                {groupSize(c, c.numerator) < 2 || groupSize(c, c.denominator) < 2 ? " · 그룹마다 2개 이상 필요합니다." :
                  relabelings(c) < 200 ? " · 샘플 수가 적어 GSEA 순열 검정을 적용할 수 없습니다. GSEA 결과는 순위로만 읽어야 합니다 (보통 그룹당 5개, 짝지은 설계는 8쌍 이상 필요)." : ""}
              </p>
              <button className="secondary" onClick={() => setContrasts(contrasts.filter((_, j) => j !== i))}>이 비교 삭제</button>
            </div>
          ))}
          <p><button className="secondary" onClick={addContrast}>+ 비교 추가</button></p>
        </div>
      )}

      {contrasts.length > 0 && (
        <div className="card">
          <h2 style={{ marginTop: 0 }}>3. 확인 및 제출</h2>
          <label style={{ color: "var(--fg)" }}>
            <input type="checkbox" checked={consent} onChange={(e) => setConsent(e.target.checked)} />{" "}
            연구용 분석임을 이해합니다(진단·임상 판단 불가). 샘플 이름에 환자 실명 등 개인정보를 넣지 않았고, 파일과 결과가 7일 뒤 삭제되는 데 동의합니다.
          </label>
          <p><button disabled={!ready || busy} onClick={submit}>분석 시작</button></p>
          {msg && <p className={msg.startsWith("오류") ? "err" : "muted"}>{msg}</p>}
        </div>
      )}
    </>
  );
}
