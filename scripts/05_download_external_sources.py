#!/usr/bin/env python3
"""Download MetaboLights MAF annotation tables (second independent source).

Source: EBI MetaboLights public FTP under CC BY 4.0 / study-specific license.
Records URL, SHA256, bytes, row count in data/raw/metabolights_manifest.json.
"""
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "metabolights"
BASE = "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/"

STUDIES = {
    "MTBLS14007": [
        "m_MTBLS14007_LC-MS_positive_reverse-phase_metabolite_profiling_v2_maf.tsv",
        "m_MTBLS14007_LC-MS_negative_reverse-phase_metabolite_profiling_v2_maf.tsv",
        "m_MTBLS14007_LC-MS_positive_reverse-phase_metabolite_profiling-1_v2_maf.tsv",
        "m_MTBLS14007_LC-MS_negative_reverse-phase_metabolite_profiling-1_v2_maf.tsv",
    ],
    "MTBLS11531": [
        "m_MTBLS11531_LC-MS_positive_reverse-phase_metabolite_profiling_v2_maf.tsv",
        "m_MTBLS11531_LC-MS_negative_reverse-phase_metabolite_profiling_v2_maf.tsv",
        "m_MTBLS11531_LC-MS_positive_reverse-phase_metabolite_profiling-1_v2_maf.tsv",
        "m_MTBLS11531_LC-MS_negative_reverse-phase_metabolite_profiling-1_v2_maf.tsv",
    ],
    "MTBLS7365": [
        "m_MTBLS7365_LC-MS_positive_reverse-phase_metabolite_profiling-1_v2_maf.tsv",
    ],
    "MTBLS5196": [
        "m_MTBLS5196_FIA-MS_NEG_metabolite_profiling_v2_maf.tsv",
        "m_MTBLS5196_FIA-MS_POS_metabolite_profiling_v2_maf.tsv",
    ],
}


def fetch(url: str, tries: int = 5) -> bytes:
    last = None
    for i in range(tries):
        try:
            r = requests.get(url, timeout=90)
            if r.status_code == 200 and b"metabolite_identification" in r.content[:2000]:
                return r.content
            last = f"HTTP {r.status_code}"
        except Exception as e:
            last = f"{type(e).__name__}: {str(e)[:80]}"
        time.sleep(1.5 * (i + 1))
    raise RuntimeError(f"Failed {url}: {last}")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = {"source": "EBI MetaboLights public FTP", "accessed_utc": datetime.now(timezone.utc).isoformat(),
                "license": "MetaboLights data are CC BY 4.0 unless stated otherwise in the study metadata",
                "files": {}}
    for study, files in STUDIES.items():
        for fn in files:
            url = BASE + study + "/" + fn
            try:
                content = fetch(url)
            except RuntimeError as e:
                print("SKIP", study, fn, e)
                continue
            name = study + "__" + fn
            p = OUT / name
            p.write_bytes(content)
            rows = [l for l in content.decode("utf-8", "replace").splitlines() if l.strip()]
            manifest["files"][name] = {
                "study": study, "file": fn, "url": url,
                "bytes": len(content), "sha256": hashlib.sha256(content).hexdigest(),
                "n_data_rows": max(0, len(rows) - 1),
            }
            print("OK", study, fn, len(content), "rows=", max(0, len(rows) - 1))
    (ROOT / "data" / "raw" / "metabolights_manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TOTAL FILES", len(manifest["files"]),
          "TOTAL ROWS", sum(v["n_data_rows"] for v in manifest["files"].values()))


if __name__ == "__main__":
    main()
