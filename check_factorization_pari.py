#!/usr/bin/env python3
"""Direct check (needs cypari/PARI) of the factorization claim: for every prime p counted by A401981(n)
(n <= 40 here) and 2 <= m <= 8, x^(2^(m-1)) + 1 over F_p factors into 2^(m-1)/d irreducibles, all of degree
d = 2^max(0, m-j), j = v_2(p-1).  Primes are taken from the certified list (certificates.json.gz)."""
import gzip, json
from cypari import pari
pari.allocatemem(10**9)
certs = json.load(gzip.open("certificates.json.gz", "rt"))
v2 = lambda x: (x & -x).bit_length() - 1
checked = 0
for n in range(3, 41):
    seen = set()
    for key in certs[str(n)]["p"]:
        i, j_, s = map(int, key.split(",")); p = 2**i + s * 2**j_ + 1
        j = v2(p - 1)
        for m in range(2, 9):
            F = pari(f"my(F=factormod(x^{2**(m-1)}+1,{p}));[poldegree(F[k,1])|k<-[1..#F~]]")
            mult = pari(f"my(F=factormod(x^{2**(m-1)}+1,{p}));[F[k,2]|k<-[1..#F~]]")
            d = 2 ** max(0, m - j)
            assert all(int(x) == d for x in F) and all(int(x) == 1 for x in mult) and len(F) * d == 2**(m - 1), (n, p, m, F)
            checked += 1
print(f"OK: {checked} (prime, m) factorizations match the predicted degrees")
