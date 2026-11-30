"""Post-cutover soak: replay random entity pages and require zero 5xx.

A spot check of the popular pages cannot see a cache-boundary bug: the first pages
served stay in memory, so they keep answering 200 while everything else fails. This
walks a random sample (not the famous genes), which fills the cache and forces the
eviction path.

    python migration/soak_atlas.py --base http://127.0.0.1:8014 --sample 2000
    python migration/soak_atlas.py --base https://sugi.bio --sample 500 --slow
"""
from __future__ import annotations

import argparse
import collections
import random
import sqlite3
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor


def get(base, path):
    req = urllib.request.Request(base.rstrip("/") + path, headers={"Accept": "*/*"})
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            return r.status, len(r.read())
    except urllib.error.HTTPError as e:
        return e.code, 0
    except Exception:
        return 0, 0


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="http://127.0.0.1:8014")
    ap.add_argument("--index", default="/data2/sugi-variant-cache/atlas/atlas_index.db")
    ap.add_argument("--sample", type=int, default=2000)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--slow", action="store_true", help="pace requests (through Cloudflare)")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)

    conn = sqlite3.connect(f"file:{a.index}?mode=ro", uri=True)
    rows = conn.execute("SELECT type, slug FROM entity").fetchall()
    conn.close()
    random.Random(a.seed).shuffle(rows)
    sample = rows[: a.sample]
    print(f"soaking {len(sample):,} of {len(rows):,} entities through {a.base}")

    counts = collections.Counter()
    failures = []
    t0 = time.time()

    def check(row):
        etype, slug = row
        code, size = get(a.base, f"/atlas/{etype}/{slug}/")
        return etype, slug, code, size

    with ThreadPoolExecutor(max_workers=1 if a.slow else a.threads) as pool:
        for etype, slug, code, size in pool.map(check, sample):
            counts[code] += 1
            if code != 200 and len(failures) < 20:
                failures.append((etype, slug, code))
            if a.slow:
                time.sleep(0.15)

    # A missing entity must be a real 404, not a soft page.
    miss, _ = get(a.base, "/atlas/gene/NOTAREALGENE123/")
    counts[f"missing:{miss}"] += 1

    dt = time.time() - t0
    print("  status:", dict(sorted(counts.items(), key=lambda kv: str(kv[0]))))
    print(f"  {len(sample)/max(dt, 0.001):.1f} req/s over {dt:.1f}s")
    for etype, slug, code in failures:
        print(f"  FAIL {code} /atlas/{etype}/{slug}/")
    bad = sum(n for c, n in counts.items() if isinstance(c, int) and c >= 500)
    ok = counts.get(200, 0) == len(sample) and miss == 404 and not bad
    print("RESULT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
