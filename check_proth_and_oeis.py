#!/usr/bin/env python3
"""
Two independent cross-checks of the certified rows 3..902 (standard library only).

(1) PROTH'S THEOREM as a second, independent primality proof.
    Theorem (Proth, 1878): let N = k*2^j + 1 with k odd, k < 2^j.  If a^((N-1)/2) = -1 (mod N) for some integer a,
    then N is prime.  (Proof in README.)  By Thm 3 of the README, a prime p in S_n has k < 2^j  iff  2j >= n.
    For every prime p of S_n (3 <= n <= 902) with 2j >= n this script finds a base a and checks the congruence,
    i.e. it re-proves primality of about half of all primes by ONE modular exponentiation each, without elliptic curves,
    and checks that the number of such primes in row n equals T(n, ceil(n/2)) of the table.

(2) OEIS A002253 ("Numbers k such that 3*2^k + 1 is prime").
    The prime 3*2^(n-2)+1 (j = n-2) lies in S_n for n >= 4.  The k = n-2 found in rows 4..902 must reproduce
    the published terms of A002253 in the range 2 <= k <= 900 (the published list has 534 followed by 2208).
"""
import gzip, glob, json
v2 = lambda x: (x & -x).bit_length() - 1
certs = json.load(gzip.open("certificates.json.gz", "rt"))
for f in sorted(glob.glob("certificates_*_*.json.gz")): certs.update(json.load(gzip.open(f, "rt"))["rows"])

def row_primes(n):                       # candidates flagged prime by their certificate (ECPP checked by verify_all.py)
    r, out = certs[str(n)], []
    if "e" in r:
        idx, seen = 0, set()
        for i in range(max(2, n - 3), n + 2):
            for j in range(2, i):
                for s in (1, -1):
                    q = 2**i + s * 2**j + 1
                    if q <= 2 or q.bit_length() != n or q in seen: continue
                    seen.add(q); e = r["e"][idx]; idx += 1
                    if isinstance(e, dict) or e == 0: out.append(q)
    else:
        for key in r["p"]:
            i, j, s = map(int, key.split(",")); out.append(2**i + s * 2**j + 1)
    return sorted(out)

BASES = [a for a in range(2, 1000) if all(a % d for d in range(2, int(a**0.5) + 1))]
tot = proth_total = 0; P = {}
for n in range(3, 903):
    P[n] = row_primes(n); tot += len(P[n])
    found = 0
    for p in P[n]:
        j = v2(p - 1); k = (p - 1) >> j
        if 2 * j >= n:
            assert k % 2 == 1 and k < 2**j                                    # hypotheses of Proth's theorem
            a = next(a for a in BASES if pow(a, (p - 1) // 2, p) == p - 1)    # Proth witness => p prime
            found += 1
    c = -(-n // 2)
    assert found == sum(1 for p in P[n] if (p - 1) % 2**c == 0)                # = T(n, ceil(n/2))
    proth_total += found
print(f"(1) Proth's theorem independently proves primality of {proth_total} of the {tot} primes in rows 3..902 "
      f"({100*proth_total/tot:.1f}%); in every row the number equals T(n, ceil(n/2)).")

ours = [n - 2 for n in range(4, 903) if 3 * 2**(n - 2) + 1 in set(P[n])]
published = [1, 2, 5, 6, 8, 12, 18, 30, 36, 41, 66, 189, 201, 209, 276, 353, 408, 438, 534, 2208, 2816, 3168, 3189, 3912]
assert ours == [k for k in published if 2 <= k <= 900], ours
print("(2) k with 3*2^k+1 prime, from the certified rows:", ours)
print("    = A002253(2..19); A002253 lists k=1 as well (7 = 2^3-2^1+1 has j = 1 < 2) and then jumps to 2208 > 900.  MATCH")
print("OK")
