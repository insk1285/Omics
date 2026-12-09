#!/usr/bin/env bash
# Runs inside a Vercel Sandbox. Repository is cloned at /vercel/Omics; job inputs are in /vercel/job/in.
# Writes /vercel/job/status.json: {"state": "setup|running|done|rejected|failed", ...}
set -u
J=/vercel/job
REPO=/vercel/Omics
status() { printf '{"state":"%s","detail":"%s","at":"%s"}\n' "$1" "$2" "$(date -u +%FT%TZ)" > "$J/status.json.tmp" && mv "$J/status.json.tmp" "$J/status.json"; }
fail() { status failed "$1"; exit 1; }
mkdir -p "$J/out_parent"
status setup "installing packages"
{ uv venv -q -p 3.13 /vercel/venv && uv pip install -q -p /vercel/venv/bin/python -r "$REPO/real_data/requirements.txt"; } > "$J/setup.log" 2>&1 || fail "package install failed"
status setup "downloading pinned references"
mkdir -p /vercel/refs && cd /vercel/refs || fail "refs dir"
while read -r name sha url; do
  [ -z "$name" ] && continue
  curl -sfL --retry 3 -o "$name" "$url" || fail "download $name"
  # "-": the file is served in varying order, its content is checked by the analysis code (see upstream.py)
  [ "$sha" = "-" ] || { echo "$sha  $name" | sha256sum -c --quiet - || fail "checksum mismatch $name"; }
done < "$REPO/web/worker/refs.txt"
status running "analysis"
cd "$REPO" || fail "repo"
/vercel/venv/bin/python -B real_data/standard_workflow.py --counts "$J/in/$(cat $J/in/counts_name)" --samples "$J/in/$(cat $J/in/samples_name)" \
  --project "$J/in/project.json" --refs /vercel/refs --output "$J/out_parent/result" \
  --literature-cache /vercel/pubtator_cache.json > "$J/run.log" 2>&1
rc=$?
if [ $rc -eq 0 ]; then
  cd "$J/out_parent" && /vercel/venv/bin/python -c "import shutil; shutil.make_archive('$J/results', 'zip', '.', 'result')" || fail "zip"
  status done "ok"
elif [ $rc -eq 2 ]; then
  cp "$J/out_parent/result/validation.json" "$J/validation.json" 2>/dev/null
  status rejected "input validation failed"
else
  fail "analysis error (exit $rc)"
fi
