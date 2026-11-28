#!/usr/bin/env python3
"""Complete lists of word-size primes of the family (rows re-verified with verify_all.check_row; n<=64)."""
import gzip, json
import verify_all as V
certs = json.load(gzip.open("certificates.json.gz", "rt"))
for n in (16, 31, 32, 61, 62, 63, 64):
    _, P, reps, errs = V.check_row((n, certs[str(n)])); assert not errs
    print(f"n = {n}: {len(P)} primes; (listed by decreasing two-adicity j = v2(p-1))")
    for p in sorted(P, key=lambda p: -V.v2(p - 1)):
        j = V.v2(p - 1); k = (p - 1) >> j; i, jj, s = reps[p][0]
        print(f"    p = {p}  = 2^{i} {'-' if s < 0 else '+'} 2^{jj} + 1 = {k}*2^{j} + 1   j = {j}   {'Proth' if 2*j >= n else ''}")
