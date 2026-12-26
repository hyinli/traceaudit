#!/usr/bin/env python3
"""Archive traceaudit on Zenodo (sandbox or production).

Usage:
  python scripts/22_zenodo_deposit.py --check
  export ZENODO_TOKEN=...                  # scopes: deposit:write deposit:actions
  python scripts/22_zenodo_deposit.py --sandbox          # draft only, test DOI
  python scripts/22_zenodo_deposit.py --publish          # draft + publish (irreversible)

The token is read from the environment only and is never written to disk or logs.
Publication is irreversible: a published deposition cannot be deleted, only superseded
by a new version. Review the draft in the browser before passing --publish.
"""
import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from traceaudit import __version__

META_PATH = ROOT / ".zenodo.json"
USER_AGENT = "traceaudit/0.1.0 (Zenodo deposition helper)"


def check_metadata() -> dict:
    meta = json.loads(META_PATH.read_text(encoding="utf-8"))
    required = ["title", "description", "upload_type", "license", "creators", "version"]
    missing = [k for k in required if not meta.get(k)]
    blob = json.dumps(meta, ensure_ascii=False)
    problems = []
    if missing:
        problems.append("missing required keys: " + ", ".join(missing))
    if "TODO" in blob:
        problems.append("placeholder 'TODO' remains in .zenodo.json")
    if meta.get("version") != __version__:
        problems.append(f"version mismatch: .zenodo.json={meta.get('version')} vs code={__version__}")
    for c in meta.get("creators", []):
        if ", " not in c.get("name", ""):
            problems.append("creator name must use 'Family, Given' format: " + c.get("name", ""))
        if "orcid" in c:
            orcid = str(c["orcid"]).replace("-", "").strip()
            if len(orcid) != 16 or not orcid.isdigit():
                problems.append("invalid ORCID (expected 16 digits): " + c["orcid"])
            else:
                c["orcid"] = orcid
    return {"meta": meta, "problems": problems}


def api(base: str, method: str, url: str, token: str, payload=None):
    headers = {"Authorization": f"Bearer {token}", "User-Agent": USER_AGENT}
    data = None
    if payload is not None:
        data = json.dumps(payload).encode("utf-8")
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=120) as resp:
            raw = resp.read().decode("utf-8")
            return resp.status, (json.loads(raw) if raw else {})
    except urllib.error.HTTPError as e:
        raise RuntimeError(f"HTTP {e.code} for {method} {url}: {e.read().decode('utf-8', 'replace')[:600]}") from e


def upload_file(bucket: str, path: Path, token: str, base: str):
    url = f"{bucket.rstrip('/')}/{path.name}"
    headers = {
        "Authorization": f"Bearer {token}",
        "User-Agent": USER_AGENT,
        "Content-Type": "application/octet-stream",
    }
    payload = path.read_bytes()
    last_err = None
    for attempt in range(1, 5):
        req = urllib.request.Request(url, data=payload, headers=headers, method="PUT")
        try:
            with urllib.request.urlopen(req, timeout=300) as resp:
                return resp.status, json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            last_err = f"HTTP {e.code} uploading {path.name}: {e.read().decode('utf-8', 'replace')[:300]}"
            if e.code not in (429, 500, 502, 503, 504) or attempt == 4:
                raise RuntimeError(last_err) from e
            time.sleep(2 * attempt)
    raise RuntimeError(last_err)


def collect_files() -> list[Path]:
    patterns = ["dist/*.whl", "dist/*.tar.gz", "README.md", "LICENSE", "pyproject.toml", ".zenodo.json", "schema/*.json"]
    out = []
    for pat in patterns:
        out.extend(sorted(p for p in ROOT.glob(pat) if p.is_file()))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="Validate local metadata only, no network")
    ap.add_argument("--sandbox", action="store_true", help="Use sandbox.zenodo.org (test DOI 10.5072)")
    ap.add_argument("--publish", action="store_true", help="Publish the deposition (irreversible)")
    ap.add_argument("--draft-id", type=int, help="Resume an existing unpublished draft deposition")
    args = ap.parse_args()

    res = check_metadata()
    print(json.dumps({"metadata_check": "OK" if not res["problems"] else "FAILED",
                      "problems": res["problems"]}, indent=2, ensure_ascii=False))
    if args.check:
        return 0 if not res["problems"] else 1
    if res["problems"]:
        print("Fix .zenodo.json before depositing.", file=sys.stderr)
        return 1

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        print("Set ZENODO_TOKEN in the environment (scopes: deposit:write, deposit:actions).", file=sys.stderr)
        return 2

    base = "https://sandbox.zenodo.org/api" if args.sandbox else "https://zenodo.org/api"
    files = collect_files()
    if not files:
        print("No files to upload; run 'python scripts/21_a2_release_check.py' first.", file=sys.stderr)
        return 3
    print("Files to upload:", [p.relative_to(ROOT).as_posix() for p in files])

    if args.draft_id:
        status, dep = api(base, "GET", f"{base}/deposit/depositions/{args.draft_id}", token)
        if dep.get("state") not in ("unsubmitted", "unpublished"):
            raise RuntimeError(f"Draft {args.draft_id} is not unpublished (state={dep.get('state')})")
        dep_id = dep["id"]
        bucket = dep["links"]["bucket"]
        print(f"Resuming draft deposition {dep_id} (status {status}): {dep['links'].get('html')}")
    else:
        status, dep = api(base, "POST", f"{base}/deposit/depositions", token, {})
        dep_id = dep["id"]
        bucket = dep["links"]["bucket"]
        print(f"Created draft deposition {dep_id} (status {status}): {dep['links'].get('html')}")

    _, existing = api(base, "GET", f"{base}/deposit/depositions/{dep_id}", token)
    uploaded_names = {f.get("key") for f in existing.get("files", [])}
    for p in files:
        if p.name in uploaded_names:
            print(f"  already uploaded {p.name}")
            continue
        st, _ = upload_file(bucket, p, token, base)
        print(f"  uploaded {p.name} ({p.stat().st_size} bytes, status {st})")

    status, dep = api(base, "PUT", f"{base}/deposit/depositions/{dep_id}", token, {"metadata": res["meta"]})
    print(f"Metadata set (status {status})")

    if args.publish:
        status, dep = api(base, "POST", f"{base}/deposit/depositions/{dep_id}/actions/publish", token)
        print(json.dumps({
            "published": True,
            "status": status,
            "doi": dep.get("doi"),
            "doi_url": dep.get("doi_url"),
            "record_url": dep.get("links", {}).get("record_html") or dep.get("record_url"),
        }, indent=2, ensure_ascii=False))
    else:
        print(json.dumps({
            "published": False,
            "draft_id": dep_id,
            "review_url": dep["links"].get("html"),
            "next": "Review in browser, then re-run with --publish (or click Publish) to mint the DOI.",
        }, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
