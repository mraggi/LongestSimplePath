"""Download raw external large benchmark graphs from SNAP."""
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "external" / "large_raw"
OUT.mkdir(parents=True, exist_ok=True)

URLS = {
    "p2p-Gnutella31.txt.gz": "https://snap.stanford.edu/data/p2p-Gnutella31.txt.gz",
    "soc-sign-Slashdot090221.txt.gz": "https://snap.stanford.edu/data/soc-sign-Slashdot090221.txt.gz",
    "soc-sign-epinions.txt.gz": "https://snap.stanford.edu/data/soc-sign-epinions.txt.gz",
    "web-Google.txt.gz": "https://snap.stanford.edu/data/web-Google.txt.gz",
    "roadNet-PA.txt.gz": "https://snap.stanford.edu/data/roadNet-PA.txt.gz",
    "wiki-Talk.txt.gz": "https://snap.stanford.edu/data/wiki-Talk.txt.gz",
}

for fname, url in URLS.items():
    dest = OUT / fname
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"exists: {fname} ({dest.stat().st_size} bytes)", flush=True)
        continue
    print(f"downloading {fname} ...", flush=True)
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as r, open(dest, "wb") as f:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
    print(f"done: {fname} ({dest.stat().st_size} bytes)", flush=True)
