"""Download GNPS2 full slim spectral metadata (All_GNPS) via ranged chunks.

The single-connection stream drops after ~2.7 MB; HTTP Range (206) is supported,
so we fetch independent 8 MB chunks with retries and 4 worker threads.
"""
import hashlib
import json
import pathlib
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone

import requests

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
URL = "https://library.gnps2.org/api/exports/merged/All_GNPS/spectra"
OUT = RAW / "gnps2_all_spectra.json"
MANIFEST = RAW / "manifest.json"
CHUNK = 8 << 20
WORKERS = 4
RETRIES = 5


def fetch_chunk(args):
    idx, start, end, total = args
    expected = end - start + 1
    for attempt in range(RETRIES):
        try:
            r = requests.get(URL, headers={"Range": f"bytes={start}-{end}"}, timeout=90)
            if r.status_code == 206 and len(r.content) == expected:
                return idx, start, r.content
            raise IOError(f"status={r.status_code} len={len(r.content)} expected={expected}")
        except Exception as e:
            if attempt == RETRIES - 1:
                raise RuntimeError(f"chunk {idx} ({start}-{end}) failed: {e}") from e
            time.sleep(0.5 * (attempt + 1))


def main():
    t0 = time.time()
    h = requests.head(URL, timeout=30, allow_redirects=True)
    total = int(h.headers["content-length"])
    n_chunks = (total + CHUNK - 1) // CHUNK
    tasks = [(i, i * CHUNK, min((i + 1) * CHUNK - 1, total - 1), total) for i in range(n_chunks)]
    print(f"total={total} bytes, chunks={n_chunks}, workers={WORKERS}", flush=True)

    with OUT.with_suffix(".json.part").open("wb") as f:
        f.truncate(total)
        done = 0
        with ThreadPoolExecutor(max_workers=WORKERS) as ex:
            futs = [ex.submit(fetch_chunk, t) for t in tasks]
            for fut in as_completed(futs):
                idx, start, data = fut.result()
                f.seek(start)
                f.write(data)
                done += len(data)
                if done % (160 << 20) < CHUNK:
                    print(f"  {done/1e6:.0f}/{total/1e6:.0f} MB  {done/1e6/(time.time()-t0):.1f} MB/s", flush=True)
    part = OUT.with_suffix(".json.part")
    part.replace(OUT)
    dt = time.time() - t0
    sha = hashlib.sha256(OUT.read_bytes()).hexdigest()
    m = json.loads(MANIFEST.read_text(encoding="utf-8"))
    m["sources"]["gnps2:ALL_GNPS"] = {
        "url": URL,
        "file": "data/raw/gnps2_all_spectra.json",
        "bytes": OUT.stat().st_size,
        "sha256": sha,
        "download_seconds": round(dt, 1),
        "accessed_utc": datetime.now(timezone.utc).isoformat(),
        "license": "CC0 for GNPS-contributed spectra; third-party imports vary by library",
    }
    MANIFEST.write_text(json.dumps(m, indent=2, ensure_ascii=False), encoding="utf-8")
    print("DONE", OUT.stat().st_size, "bytes", round(dt, 1), "s", sha)


if __name__ == "__main__":
    main()
