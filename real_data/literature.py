"""Per-gene literature tagging from PubTator3 (NCBI), in the spirit of IPA's literature findings.

For each tagged gene (top up/down DEGs and predicted upstream regulators):

* the PubTator3 gene entity, matched on the HGNC Entrez ID (no fuzzy name matching);
* total PubMed articles in which PubTator3 annotated the gene (all species, synonyms normalized);
* for each context term from project.json ("literature_context", e.g. ["COVID-19", "lung"]):
  articles that mention both the gene and the context entity, the relation types PubTator3
  extracted between them (associate, stimulate, inhibit, ...), and the top 3 articles;
* the three diseases most often linked to the gene by PubTator3 relation extraction;
* a tag: "relation reported in context" when PubTator3 extracted a gene-context relation from
  >= 3 articles (a statement about the two, as in IPA findings), "co-mentioned only" when they
  appear in the same articles without an extracted relation (often gene lists in omics papers,
  since PubTator3 also indexes PMC full text), "not yet reported in context" (0 articles); and
  "understudied" when the gene has < 50 articles overall.

Counts are co-mentions found by text mining. They say how much has been written, not whether the
finding is true or causal. The API is rate-limited (<= 3 requests/s, per NCBI guidance), cached
on disk, and the retrieval date is recorded. Network failures are reported per gene and never
stop the analysis.
"""
import json
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

API = "https://www.ncbi.nlm.nih.gov/research/pubtator3-api"
UA = "OmicsMechanism-workflow/0.1 (research use)"
REL_MIN, UNDERSTUDIED = 3, 50
MAX_CONTEXTS = 3


class BudgetExceeded(Exception):
    """The run's literature time budget is used up; remaining genes are reported as skipped."""


class ServiceDown(Exception):
    """PubTator3 failed several requests in a row on one endpoint, or said it is under maintenance;
    remaining lookups are skipped, not retried."""


MAX_CONSECUTIVE_FAILURES = 6
# PubTator3 answers HTTP 400 with this detail while its database is being rebuilt (seen 2026-12-27)
MAINTENANCE_HINTS = ("try again later", "updating the database")


class RequestFailed(LookupError):
    """A PubTator3 request failed after retries; `code` is the HTTP status, or None for network errors."""

    def __init__(self, text, code=None):
        super().__init__(text)
        self.code = code

    def client_side(self):
        """HTTP 4xx for this one query (not an outage or maintenance)."""
        return self.code is not None and 400 <= self.code < 500


def http_error_text(e):
    """'HTTP 400: <detail from the JSON body>' or 'HTTP 503'."""
    detail = ""
    try:
        body = e.read().decode("utf-8", "replace")
        detail = str(json.loads(body).get("detail", "")) if body.strip().startswith("{") else ""
    except Exception:
        pass
    return f"HTTP {e.code}: {detail[:160]}" if detail else f"HTTP {e.code}"


class PubTator:
    def __init__(self, cache=None, rate=3.0, timeout=25, opener=None, budget=None):
        self.cache_path = Path(cache) if cache else None
        self.cache = json.loads(self.cache_path.read_text()) if self.cache_path and self.cache_path.exists() else {}
        self.gap, self.timeout, self.last = 1.0 / rate, timeout, 0.0
        self.opener = opener or self._http
        self.calls = self.errors = 0
        self.lock = threading.Lock()
        self.deadline = time.monotonic() + budget if budget else None
        self.failures = {}   # endpoint -> consecutive failed requests; a success elsewhere does not reset it
        self.down = False
        self.last_error = ""

    def _http(self, url):
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=self.timeout) as r:
            return json.loads(r.read().decode("utf-8"))

    def get(self, path, **params):
        url = f"{API}{path}?" + urllib.parse.urlencode(params)
        if url in self.cache:
            return self.cache[url]
        if self.deadline and time.monotonic() > self.deadline:
            raise BudgetExceeded()
        if self.down:
            raise ServiceDown(self.last_error)
        try:
            data = self._fetch(url)
        except Exception as e:
            text = http_error_text(e) if isinstance(e, urllib.error.HTTPError) else type(e).__name__
            with self.lock:
                self.failures[path] = self.failures.get(path, 0) + 1
                self.last_error = text
                if self.failures[path] >= MAX_CONSECUTIVE_FAILURES or any(h in text.lower() for h in MAINTENANCE_HINTS):
                    self.down = True
            if self.down:
                raise ServiceDown(text) from e
            raise RequestFailed(text, getattr(e, "code", None)) from e
        with self.lock:
            self.failures[path] = 0
        self.cache[url] = data
        return data

    def _fetch(self, url):
        for attempt in range(4):
            with self.lock:   # requests start at most `rate` per second, across threads
                wait = self.last + self.gap - time.monotonic()
                if wait > 0:
                    time.sleep(wait)
                self.last = time.monotonic()
                self.calls += 1
            try:
                return self.opener(url)
            except urllib.error.HTTPError as e:
                if e.code not in (429, 500, 502, 503, 504) or attempt == 3:
                    raise
            except (urllib.error.URLError, TimeoutError):
                if attempt == 3:
                    raise
            time.sleep(1.5 * 2 ** attempt)

    def save(self):
        if self.cache_path:
            self.cache_path.write_text(json.dumps(dict(self.cache)))

    # ---- entities
    def gene_entity(self, symbol, entrez=None):
        res = self.get("/entity/autocomplete/", query=symbol, concept="gene", limit=10) or []
        for r in res:
            if entrez and str(r.get("db_id")) == str(entrez):
                return r["_id"]
        for r in res:
            if r.get("name", "").upper() == symbol.upper() and r["_id"] == f"@GENE_{symbol.upper()}":
                return r["_id"]
        return None

    def context_entity(self, term):
        """A context term becomes the best PubTator3 entity (disease, chemical, species, cell line), or stays free text."""
        failed = 0
        for concept in ("disease", "chemical", "species", "cell_line"):
            try:
                res = self.get("/entity/autocomplete/", query=term, concept=concept, limit=5) or []
            except Exception:
                failed += 1
                continue
            for r in res:
                if r.get("name", "").lower() == term.lower() or term.lower() in matched_terms(r.get("match", "")):
                    return dict(term=term, query=r["_id"], name=r.get("name", term), concept=concept)
        if failed == 4:
            return dict(term=term, query=f'"{term}"', name=term, concept="text (entity lookup failed)")
        return dict(term=term, query=f'"{term}"', name=term, concept="text")

    # ---- counts and articles
    def search(self, text):
        d = self.get("/search/", text=text, page=1) or {}
        arts = [dict(pmid=str(a.get("pmid")), title=a.get("title", ""), journal=a.get("journal", ""),
                     year=str(a.get("date", ""))[:4]) for a in d.get("results", [])[:3]]
        return int(d.get("count", 0)), arts

    def relations(self, e1, e2):
        if not e2.startswith("@"):
            return []
        try:
            d = self.get("/relations", e1=e1, e2=e2) or []
        except RequestFailed as e:   # 4xx: PubTator3 rejects this pair; outages still fail the gene
            if e.client_side():
                return []
            raise
        return [(r["type"], int(r.get("publications", 0))) for r in d]

    def top_diseases(self, e1, n=3):
        try:
            d = self.get("/relations", e1=e1, type="associate", e2="DISEASE") or []
        except RequestFailed as e:
            if e.client_side():
                return []
            raise
        d = sorted(d, key=lambda r: -int(r.get("publications", 0)))
        out = []
        for r in d:
            other = r["source"] if r["source"] != e1 else r["target"]
            out.append((other.replace("@DISEASE_", "").replace("_", " "), int(r.get("publications", 0))))
        return out[:n]


def matched_terms(match):
    """Full name or synonym that autocomplete matched, e.g. 'Matched on synonyms <m>lung cancer</m>' -> {'lung cancer'}.
    A partial highlight ('<m>Lung</m> Neoplasms') is not a match for 'lung'."""
    text = re.sub(r"^Matched on \w+\s*", "", match or "")
    full = re.sub(r"</?m>", "", text).strip().lower()
    return {full} if full else set()


def tag(n_ctx, rel_pubs):
    if n_ctx is None:
        return ""
    if rel_pubs >= REL_MIN:
        return "relation reported in context"
    return "co-mentioned only" if n_ctx > 0 else "not yet reported in context"


def tag_genes(genes, entrez, contexts, client, workers=4):
    """genes: DataFrame with gene, role, log2FC, padj. Returns one row per gene and the resolved contexts."""
    ctx = [client.context_entity(t) for t in contexts[:MAX_CONTEXTS]]
    def one(g):
        row = dict(g)
        try:
            ent = client.gene_entity(g["gene"], entrez.get(g["gene"]))
            row["pubtator_entity"] = ent or ""
            if not ent:
                row["status"] = "gene not found in PubTator3"
                return row
            total, arts = client.search(ent)
            row["papers_total"] = total
            row["top_diseases"] = "; ".join(f"{d} ({n})" for d, n in client.top_diseases(ent))
            best, rel_best = None, 0
            for c in ctx:
                n, a = client.search(f"{ent} AND {c['query']}")
                rel = client.relations(ent, c["query"])
                row[f"papers_{c['term']}"] = n
                row[f"relations_{c['term']}"] = ", ".join(f"{t} ({k})" for t, k in sorted(rel, key=lambda x: -x[1]))
                best = n if best is None else max(best, n)
                rel_best = max(rel_best, sum(k for _, k in rel))
                if n and not row.get("articles"):
                    arts = a
            row["papers_context"] = best
            row["relation_papers_context"] = rel_best if ctx else None
            row["tag"] = tag(best, rel_best)
            row["understudied"] = total < UNDERSTUDIED
            row["articles"] = arts
            row["status"] = "ok"
        except BudgetExceeded:
            row["status"] = "skipped: literature time limit reached"
        except ServiceDown as e:
            row["status"] = f"skipped: PubTator3 unavailable ({e})"
        except Exception as e:  # network or API failure: keep the gene, record why
            row["status"] = f"lookup failed: {e}" if isinstance(e, RequestFailed) else f"lookup failed: {type(e).__name__}"
            client.errors += 1
        return row

    # a few requests in flight hide network latency; the shared limiter still caps the start rate
    with ThreadPoolExecutor(max_workers=workers) as ex:
        rows = list(ex.map(one, [g for _, g in genes.iterrows()]))
    df = pd.DataFrame(rows)
    for col in ("pubtator_entity", "papers_total", "papers_context", "tag", "understudied", "top_diseases", "articles", "status"):
        if col not in df:
            df[col] = None
    return df, ctx


def select_genes(symt, regulators=None, n_up=25, n_down=25, padj=0.05, lfc=1.0, n_reg=10):
    t = symt.dropna(subset=["padj"])
    sig = t[(t["padj"] < padj) & (t["log2fc"].abs() >= lfc)]
    up = sig[sig["log2fc"] > 0].sort_values(["padj", "log2fc"], ascending=[True, False]).head(n_up)
    dn = sig[sig["log2fc"] < 0].sort_values(["padj", "log2fc"]).head(n_down)
    parts = [pd.DataFrame(dict(gene=d["gene_id"], role=r, log2FC=d["log2fc"], padj=d["padj"]))
             for d, r in ((up, "DEG up"), (dn, "DEG down"))]
    if regulators is not None and len(regulators):
        reg = regulators.head(n_reg)
        parts.append(pd.DataFrame(dict(gene=reg["regulator"], role=["upstream regulator" + (f" ({s})" if s else "") for s in reg["state"]],
                                       log2FC=reg["regulator_log2fc"], padj=reg["regulator_padj"])))
    df = pd.concat(parts, ignore_index=True)
    return df.drop_duplicates("gene").reset_index(drop=True)


def retrieved():
    return datetime.now(timezone.utc).strftime("%Y-%m-%d")


def to_tsv(df, path):
    out = df.copy()
    for c in [c for c in out.columns if c.startswith("papers_")]:
        out[c] = pd.to_numeric(out[c], errors="coerce").astype("Int64")
    out["articles"] = out["articles"].map(lambda a: " | ".join(f"PMID:{x['pmid']} ({x['year']}, {x['journal']}) {x['title']}" for x in a)
                                          if isinstance(a, list) else "")
    out.to_csv(path, sep="\t", index=False)
