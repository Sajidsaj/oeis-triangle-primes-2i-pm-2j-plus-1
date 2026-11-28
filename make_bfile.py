#!/usr/bin/env python3
"""Regenerate the OEIS b-file (rows 3 <= n <= 400, flattened, "index value" per line) and the DATA line
from the proved certificates.  Standard library only.

  python3 make_bfile.py [certificates.json.gz [out.txt]]     (about 75 s on 2 cores)

The result can be compared with the b-file attached to the OEIS entry (e.g. with cmp / diff).
"""
import gzip, json, sys
from multiprocessing import Pool
import verify_all as V

def main():
    cert = sys.argv[1] if len(sys.argv) > 1 else "certificates.json.gz"
    out = sys.argv[2] if len(sys.argv) > 2 else "b_rows3to400.txt"
    certs = json.load(gzip.open(cert, "rt"))
    with Pool() as pool:
        res = pool.map(V.check_row, [(n, certs[str(n)]) for n in range(3, 401)], chunksize=1)
    flat = []
    for n, P, _, errs in res:
        assert not errs, errs[:3]
        flat += [sum(1 for p in P if (p - 1) % 2**m == 0) for m in range(2, n)]
    assert len(flat) == 79401
    with open(out, "w", newline="\n") as f:
        for k, v in enumerate(flat):
            f.write(f"{3 + k} {v}\n")
    print(f"wrote {out}: {len(flat)} terms, indices 3..{2 + len(flat)}")
    print("DATA:", ", ".join(map(str, flat[:78])))

if __name__ == "__main__":
    main()
