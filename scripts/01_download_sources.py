#!/usr/bin/env python3
"""Download public HRMS annotation sources with full provenance.

Usage:
    python scripts/01_download_sources.py --source gnps2
    python scripts/01_download_sources.py --source massbank
"""
import argparse
import hashlib
import json
import os
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
MANIFEST = RAW / "manifest.json"

GNPS_LIBS = [
    "GNPS-LIBRARY",                 # community-contributed reference spectra
    "GNPS-SUSPECTLIST",             # suspect list annotations
    "GNPS-SELLECKCHEM-FDA-PART2",   # commercial standard library
]
MASSBANK_TARBALL = "https://codeload.github.com/MassBank/MassBank-data/tar.gz/refs/heads/main"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_manifest() -> dict:
    if MANIFEST.exists():
        return json.loads(MANIFEST.read_text(encoding="utf-8"))
    return {"created_utc": datetime.now(timezone.utc).isoformat(), "sources": {}}


def save_manifest(m: dict) -> None:
    MANIFEST.write_text(json.dumps(m, indent=2, ensure_ascii=False), encoding="utf-8")


def download(url: str, dest: Path, max_bytes: int | None = None, timeout: int = 180) -> dict:
    t0 = time.time()
    with requests.get(url, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        size = 0
        with dest.open("wb") as f:
            for chunk in r.iter_content(1 << 18):
                if not chunk:
                    continue
                size += len(chunk)
                if max_bytes and size > max_bytes:
                    raise RuntimeError(f"exceeded max_bytes={max_bytes}")
                f.write(chunk)
    return {
        "url": url,
        "file": str(dest.relative_to(ROOT)).replace("\\", "/"),
        "bytes": size,
        "sha256": sha256(dest),
        "download_seconds": round(time.time() - t0, 2),
        "accessed_utc": datetime.now(timezone.utc).isoformat(),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", choices=["gnps2", "massbank"], required=True)
    ap.add_argument("--max-mb", type=int, default=400)
    args = ap.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    m = load_manifest()

    if args.source == "gnps2":
        for lib in GNPS_LIBS:
            url = f"https://library.gnps2.org/api/libraries/{lib}/json"
            dest = RAW / f"gnps2_{lib.lower()}.json"
            if dest.exists() and dest.stat().st_size > 1000:
                print("skip existing", dest.name)
                continue
            rec = download(url, dest, max_bytes=args.max_mb * 1024 * 1024)
            rec["license"] = "CC0 for GNPS-contributed spectra; third-party imports vary"
            rec["library"] = lib
            m["sources"][f"gnps2:{lib}"] = rec
            print("ok", lib, rec["bytes"], rec["download_seconds"], "s")
            save_manifest(m)
    else:
        dest = RAW / "massbank_data_main.tar.gz"
        if not dest.exists():
            rec = download(MASSBANK_TARBALL, dest, max_bytes=args.max_mb * 1024 * 1024, timeout=600)
            rec["license"] = "per-record LICENSE field (CC0 / CC BY)"
            m["sources"]["massbank:github_main"] = rec
            print("ok massbank", rec["bytes"], rec["download_seconds"], "s")
            save_manifest(m)
        else:
            print("skip existing", dest.name, dest.stat().st_size)


if __name__ == "__main__":
    main()
