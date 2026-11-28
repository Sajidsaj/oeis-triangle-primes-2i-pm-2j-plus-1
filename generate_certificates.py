#!/usr/bin/env python3
"""
Generate machine-checkable certificates for every candidate q = 2^i +- 2^j + 1
(i > j >= 2, q has exactly n bits, 3 <= n <= 400):

  * q prime      -> an ECPP certificate produced by PARI/GP (primecert)
  * q composite  -> a Fermat witness: a small prime base b with b^(q-1) != 1 (mod q)

Needs: cypari (PARI/GP 2.15+).  Output: certificates.json.gz
Verification does NOT need PARI: see verify_all.py
"""
import ast, gzip, json, sys, time
from cypari import pari
pari.allocatemem(2 * 10**9)

NMIN, NMAX = 3, int(sys.argv[1]) if len(sys.argv) > 1 else 400
BASES = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71]

def fermat_witness(q):
    for b in BASES:
        if b < q and pow(b, q - 1, q) != 1:
            return b
    return None

out, t0, nprimes = {}, time.time(), 0
for n in range(NMIN, NMAX + 1):
    seen, prim, comp = set(), {}, {}
    for i in range(2, n + 2):                      # same enumeration as the PARI program in the entry
        for j in range(2, i):
            for s in (1, -1):
                q = 2**i + s * 2**j + 1
                if q <= 2 or q.bit_length() != n or q in seen:
                    continue
                seen.add(q)
                key = f"{i},{j},{s}"
                w = fermat_witness(q)
                if w is not None:
                    comp[key] = w
                    continue
                # no Fermat witness among small bases: prove primality (PARI) and certify
                if not int(pari(f"isprime({q})")):
                    raise SystemExit(f"composite without witness: {q}")
                c = pari(f"primecert({q})")
                prim[key] = 0 if q < 2**64 else ast.literal_eval(str(c).replace("\n", ""))
                nprimes += 1
    out[str(n)] = {"p": prim, "c": comp}
    if n % 25 == 0 or n == NMAX:
        print(f"n={n} primes so far={nprimes} elapsed={time.time()-t0:.0f}s", flush=True)

with gzip.open("certificates.json.gz", "wt") as f:
    json.dump(out, f, separators=(",", ":"))
print("done; primes certified:", nprimes)
