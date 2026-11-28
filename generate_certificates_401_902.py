#!/usr/bin/env python3
"""
Certificates for rows NMIN <= n <= NMAX (default 401..902), compact format v2.

For every candidate q = 2^i +- 2^j + 1 (i > j >= 2, exactly n bits), taken in the enumeration order
  for i in 2..n+1: for j in 2..i-1: for s in (+1,-1)      (first occurrence of each integer only)
one entry is stored, in that order:
   integer w > 0  : Fermat witness (w^(q-1) != 1 mod q)  -> q composite
   dict {"v":2,"s":[[t,s,a4,x,y],...]} : ECPP chain (PARI primecert) with N_0 = q and
                                          N_{k+1} = (N_k + 1 - t_k)/s_k  (the N_k are not stored)
Output: certificates_<lo>_<hi>.json.gz for blocks of 100 rows.
Needs cypari (PARI/GP 2.15+) only for generation, not for verification.
"""
import ast, gzip, json, sys, time
from multiprocessing import Pool

BASES = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71]
NMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 401
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 902

def init():
    global pari
    from cypari import pari as P
    P.allocatemem(10**9)
    pari = P

def work(n):
    entries, seen = [], set()
    for i in range(2, n + 2):
        for j in range(2, i):
            for s in (1, -1):
                q = 2**i + s * 2**j + 1
                if q <= 2 or q.bit_length() != n or q in seen: continue
                seen.add(q)
                w = next((b for b in BASES if b < q and pow(b, q - 1, q) != 1), None)
                if w is not None:
                    entries.append(w); continue
                steps = ast.literal_eval(str(pari(f"primecert({q})")).replace("\n", ""))
                assert isinstance(steps, list) and steps[0][0] == q
                entries.append({"v": 2, "s": [[t, s_, a, x, y] for (_, t, s_, a, (x, y)) in steps]})
    return n, entries

if __name__ == "__main__":
    t0, block, nprimes = time.time(), {}, 0
    with Pool(2, initializer=init) as pool:
        for n, entries in pool.imap(work, range(NMIN, NMAX + 1), chunksize=1):
            block[str(n)] = {"e": entries}
            nprimes += sum(1 for e in entries if isinstance(e, dict))
            if n % 100 == 0 or n == NMAX:
                lo = (n - 1) // 100 * 100 + 1 if n % 100 == 0 else min(block, key=int)
                lo = min(map(int, block))
                with gzip.open(f"certificates_{lo}_{n}.json.gz", "wt") as f:
                    json.dump({"fmt": 2, "rows": block}, f, separators=(",", ":"))
                print(f"wrote certificates_{lo}_{n}.json.gz ; primes so far {nprimes} ; {time.time()-t0:.0f}s", flush=True)
                block = {}
    print("done; primes certified:", nprimes, flush=True)
