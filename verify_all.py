#!/usr/bin/env python3
"""
Independent verifier (pure Python 3, standard library only, no PARI, no sympy).

  python3 verify_all.py certificates.json.gz bfile.txt entry.txt [NMAX [more_certificate_files ...]]

  bfile.txt and entry.txt are optional: pass - to skip that comparison (the b-file can be downloaded from the OEIS
  entry, or regenerated with make_bfile.py; the DATA line is the first 78 terms of the same list).

It re-derives, from scratch, everything claimed in the OEIS entry for rows 3 <= n <= NMAX (default 400):

  1. For every candidate q = 2^i +- 2^j + 1 (i > j >= 2, exactly n bits) it checks a certificate:
        prime      -> ECPP certificate (Goldwasser-Kilian / Atkin-Morain), checked by this script;
        composite  -> Fermat witness b with b^(q-1) != 1 (mod q).
     Hence every row is a *proved* count (no probable-prime assumption anywhere).
  2. Lemmas used in the proofs (see README.md) are re-checked by brute force on all rows:
        completeness (i in {n-1, n}), v_2(p-1) = j, Proth equivalence, mod-3 parity,
        bound T(n,m) <= 2(n-m-1), Fermat-number statement, factorization degrees (order of p mod 2^m),
        row-sum / difference formulas, weakly decreasing rows, T(n,n)=0.
  3. The triangle is recomputed and compared with the DATA field of the entry and with the b-file.
  4. Every numerical example quoted in the entry is re-checked.
"""
import gzip, json, re, sys
from math import isqrt, gcd
from multiprocessing import Pool

# ----------------------------------------------------------------------------- primality certificates
SMALL_MR = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)      # deterministic for N < 3.3 * 10^24

def prime_small(N):
    """deterministic Miller-Rabin, valid for N < 3.3e24 (we use it for N < 2^64 only)"""
    assert N < 2**64
    if N < 2: return False
    for p in SMALL_MR:
        if N % p == 0: return N == p
    d, r = N - 1, 0
    while d % 2 == 0: d //= 2; r += 1
    for a in SMALL_MR:
        x = pow(a, d, N)
        if x in (1, N - 1): continue
        for _ in range(r - 1):
            x = x * x % N
            if x == N - 1: break
        else:
            return False
    return True

class Fail(Exception): pass

def ec_add(P, Q, a, N):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % N == 0: return None
        if y1 != y2: raise Fail("x equal, y unrelated")
        num, den = 3 * x1 * x1 + a, 2 * y1
    else:
        num, den = y2 - y1, x2 - x1
    if gcd(den % N, N) != 1: raise Fail("non-invertible denominator")
    lam = num * pow(den, -1, N) % N
    x3 = (lam * lam - x1 - x2) % N
    return (x3, (lam * (x1 - x3) - y1) % N)

def ec_mul(k, P, a, N):
    R = None
    for bit in bin(k)[2:]:
        R = ec_add(R, R, a, N)
        if bit == "1": R = ec_add(R, P, a, N)
    return R

def check_ecpp(N, cert):
    """cert = [[N,t,s,a4,[x,y]], ...]  (PARI primecert format).  True iff the chain proves N prime."""
    if cert == 0:
        return N < 2**64 and prime_small(N)
    if isinstance(cert, dict):                       # compact format v2: steps [t,s,a4,x,y]; N_k are re-derived
        chain, cur = [], N
        for (t, s, a, x, y) in cert["s"]:
            m = cur + 1 - t
            if s <= 0 or m <= 0 or m % s: return False
            chain.append((cur, t, s, a, (x, y)))
            cur = m // s
        cert = chain
    cur = N
    for (n_, t, s, a, (x, y)) in cert:
        if n_ != cur or cur % 2 == 0 or cur % 3 == 0 or cur < 5: return False
        b = (y * y - x**3 - a * x) % cur
        if gcd((4 * a**3 + 27 * b * b) % cur, cur) != 1: return False      # E nonsingular mod N
        m = cur + 1 - t
        if m <= 0 or m % s: return False
        q = m // s
        if q <= (isqrt(isqrt(cur)) + 2) ** 2: return False                 # q > (N^(1/4)+1)^2 (conservative)
        try:
            Q = ec_mul(s, (x % cur, y % cur), a, cur)                       # Q = [s]P must be finite
            if Q is None: return False
            R = ec_mul(q - 1, Q, a, cur)                                    # [q-1]Q must equal -Q, i.e. [q]Q = O
            if R is None or R[0] != Q[0] or (R[1] + Q[1]) % cur != 0: return False
        except Fail:
            return False
        cur = q                                                             # now need: q prime
    return cur < 2**64 and prime_small(cur)

def check_row(args):
    """Check every first-occurrence candidate of row n.  By Lemma 1 only i in {n-1, n} can give n bits;
    we enumerate i in [n-3, n+1] (same order as the generators) and the bit-length filter does the rest."""
    n, rowcert = args
    new = "e" in rowcert
    prim, comp = rowcert.get("p", {}), rowcert.get("c", {})
    entries, idx = rowcert.get("e", []), 0
    seen, P, reps, errs = {}, [], {}, []
    for i in range(max(2, n - 3), n + 2):
        for j in range(2, i):
            for s in (1, -1):
                q = 2**i + s * 2**j + 1
                if q <= 2 or q.bit_length() != n: continue
                reps.setdefault(q, []).append((i, j, s))
                if q in seen: continue
                key = f"{i},{j},{s}"
                if new:
                    if idx >= len(entries): errs.append(f"too few entries n={n}"); seen[q] = None; continue
                    item = entries[idx]; idx += 1
                else:
                    item = prim[key] if key in prim else (comp[key] if key in comp else None)
                    if key in prim: item = ("P", item)
                    elif key in comp: item = ("C", item)
                    else: item = None
                if item is None:
                    errs.append(f"missing certificate n={n} {key}"); seen[q] = None
                    continue
                if new: item = ("P", item) if isinstance(item, (dict, list)) or item == 0 else ("C", item)
                kind, val = item
                if kind == "P":
                    ok = check_ecpp(q, val); seen[q] = True
                    if ok: P.append(q)
                    else: errs.append(f"bad prime certificate n={n} {key}")
                else:
                    seen[q] = False
                    if not (isinstance(val, int) and 1 < val < q and pow(val, q - 1, q) != 1):
                        errs.append(f"bad composite witness n={n} {key}")
    if new and idx != len(entries): errs.append(f"unused entries n={n}")
    return n, sorted(P), {q: reps[q] for q in P}, errs

# ----------------------------------------------------------------------------- helpers
def v2(x): return (x & -x).bit_length() - 1
def mult_order_mod_2m(p, m):
    """multiplicative order of p modulo 2^m (m>=1); it is a power of 2"""
    M, k, x = 1 << m, 0, p % (1 << m)
    while x != 1 % M:
        x = x * x % M; k += 1
    return 1 << k

def main():
    cert_path, bfile_path, entry_path = sys.argv[1:4]
    NMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 400
    certs = json.load(gzip.open(cert_path, "rt"))
    for extra in sys.argv[5:]:
        certs.update(json.load(gzip.open(extra, "rt"))["rows"])
    with Pool() as pool:
        res = pool.map(check_row, [(n, certs[str(n)]) for n in range(3, NMAX + 1)], chunksize=1)
    bad = [e for _, _, _, errs in res for e in errs]
    assert not bad, bad[:5]
    ncand = sum((len(r["e"]) if "e" in r else len(r["p"]) + len(r["c"])) for n_, r in certs.items() if int(n_) <= NMAX)
    nprime = sum(len(r[1]) for r in res)
    print(f"[1] certificates: {nprime} primes proved (ECPP), {ncand - nprime} composite candidates refuted (Fermat) ; rows 3..{NMAX}")

    Pn = {n: P for n, P, _, _ in res}
    Rp = {n: rp for n, _, rp, _ in res}

    # ---- [2] lemmas, brute force
    tri = {}
    for n in range(3, NMAX + 1):
        P = Pn[n]
        # completeness: a candidate with i >= n+2 never has n bits; only i in {n-1,n} do
        for i in range(2 if n <= 400 else n - 3, n + 8):
            for j in range(2, i):
                for s in (1, -1):
                    q = 2**i + s * 2**j + 1
                    if q > 2 and q.bit_length() == n: assert i in (n - 1, n), (n, i, j, s)
        for p in P:
            assert p > 2 and p.bit_length() == n
            for (i, j, s) in Rp[n][p]: assert v2(p - 1) == j and j >= 2                    # v_2(p-1) = j
            j = v2(p - 1)
            assert 2 <= j <= n - 1
            # Proth equivalence: k < 2^j  <=>  2j >= n  <=>  j >= ceil(n/2)
            k = (p - 1) >> j
            assert (k < 2**j) == (j >= -(-n // 2)) == (2 * j >= n)
            # mod 3 parity
            for (i, jj, s) in Rp[n][p]:
                if s == -1 and i == n and n % 2 == 0: assert jj % 2 == 0
                if s == +1 and i == n - 1 and n % 2 == 1: assert jj % 2 == 1
            # factorization degrees: degree of every root of x^(2^(m-1))+1 = ord of p mod 2^m = 2^max(0,m-j)
            for m in range(2, min(n + 2, 70)):
                assert mult_order_mod_2m(p, m) == 2 ** max(0, m - j), (p, m)
        row = [sum(1 for p in P if (p - 1) % 2**m == 0) for m in range(2, n)]
        tri[n] = row
        assert all(row[a] >= row[a + 1] for a in range(len(row) - 1))                       # weakly decreasing
        assert sum(1 for p in P if (p - 1) % 2**n == 0) == 0                                # T(n,n) = 0
        for m in range(2, n - 1):
            assert row[m - 2] <= 2 * (n - m - 1)                                            # bound
            assert row[m - 2] - (row[m - 1]) == sum(1 for p in P if v2(p - 1) == m)        # difference formula
        assert row[-1] <= 1
        assert sum(row) == sum(v2(p - 1) - 1 for p in P)                                    # row-sum formula
        assert row[0] == len(P)                                                             # T(n,2) = A401981(n)
        for m in range(2, n):                                                               # T(n,m) = #{j >= m}
            assert row[m - 2] == sum(1 for p in P if v2(p - 1) >= m)
        # Proth column
        c = -(-n // 2)
        assert row[c - 2] == sum(1 for p in P if ((p - 1) >> v2(p - 1)) < 2**v2(p - 1))
    print("[2] lemmas verified on all rows: completeness, v2(p-1)=j, Proth equivalence, mod-3 parity, "
          "factorization degrees, monotone rows, T(n,n)=0, bound, difference/row-sum formulas")

    # ---- [3] Fermat statement
    F = {5: 641, 6: 274177, 7: 59649589127497217, 8: 1238926361552897}
    for k, f in F.items():
        Fk = 2**(2**k) + 1
        assert Fk % f == 0 and 1 < f < Fk
    t1 = [n for n in range(3, NMAX + 1) if tri[n][-1] == 1]
    for n in range(3, NMAX + 1):
        is_prime_row = (2**(n - 1) + 1) in set(Pn[n])
        assert tri[n][-1] == (1 if is_prime_row else 0)
        e = n - 1
        if e & (e - 1):                                           # n-1 not a power of 2: explicit proper factor
            while e % 2 == 0: e //= 2
            d = e                                                 # odd part > 1
            f = 2**((n - 1) // d) + 1
            assert (2**(n - 1) + 1) % f == 0 and 1 < f < 2**(n - 1) + 1
    print(f"[3] T(n,n-1)=1 exactly for n in {t1} ; Fermat F5..F8 composite (explicit factors) ; other n: explicit factor 2^e+1")

    # ---- [4] DATA and b-file
    flat = [x for n in range(3, NMAX + 1) for x in tri[n]]
    msg4 = []
    if entry_path != "-":
        entry = open(entry_path).read()
        data = [int(x) for x in re.search(r"DATA\n(.*?)\n\n", entry, re.S).group(1).split(",")]
        assert flat[:len(data)] == data and len(data) == sum(n - 2 for n in range(3, 15))
        msg4.append(f"DATA ({len(data)} terms)")
    if bfile_path != "-":
        bf = [tuple(map(int, l.split())) for l in open(bfile_path) if l.strip()]
        assert [a for a, _ in bf] == list(range(3, 3 + len(bf))) and [b for _, b in bf] == flat[:len(bf)]
        msg4.append(f"b-file ({len(bf)} terms, indices 3..{2 + len(bf)})")
    print("[4] " + (" and ".join(msg4) + " agree with the proved triangle" if msg4 else "DATA / b-file comparison skipped (- given)"))

    # ---- [5] examples quoted in the entry
    S = lambda n: set(Pn[n])
    T = lambda n, m: sum(1 for p in Pn[n] if (p - 1) % 2**m == 0)
    assert [p for p in sorted(S(23)) if (p - 1) % 2**13 == 0] == [7340033, 8257537, 8380417]
    assert T(23, 13) == 3 and T(31, 27) == 1 and T(31, 28) == 0 and T(64, 32) == 3
    assert [p for p in sorted(S(31)) if (p - 1) % 2**24 == 0] == [2**30 + 2**25 + 1, 2**31 - 2**27 + 1, 2**31 - 2**25 + 1, 2**31 - 2**24 + 1]
    assert [p for p in sorted(S(64)) if (p - 1) % 2**32 == 0] == [2**64 - 2**40 + 1, 2**64 - 2**34 + 1, 2**64 - 2**32 + 1]
    assert sorted(S(5)) == [17, 29] and T(5, 3) == 1 and sorted(S(6)) == [37, 41, 61] and T(6, 3) == 1
    assert 37 == 2**5 + 2**2 + 1 and 41 == 2**5 + 2**3 + 1 and 61 == 2**6 - 2**2 + 1
    assert 2**31 - 2**27 + 1 in S(31) and 2**31 - 2**24 + 1 in S(31) and 2**64 - 2**32 + 1 in S(64) and 8380417 in S(23)
    print("[5] all examples in the entry (T(23,13), T(31,24), T(31,27), T(31,28), T(64,32), T(5,3), T(6,3), BabyBear, KoalaBear, Goldilocks) verified")
    # ---- [6] cross-check against the published A401981 (column m = 2)
    A = {n: tri[n][0] for n in tri}
    pub = [1,1,2,3,3,3,3,6,3,4,4,5,3,6,5,3,6,7,3,3,5,10,4,2,4,6,7,3,13,7,1,6,5,5,6,5,6,3,7,5,9,4,2,7,7,10,4,4,4,8,4,9,6,8,2,8,7,4,8,4,3,8,5,7,5,6,5,7,8,2,7,10,8,10,3,4,9,5,4,8,7,5,2,7,8,9]
    assert [A[n] for n in range(3, 3 + len(pub))] == pub
    msg = f"[6] column m=2 equals the published DATA of A401981 for n = 3..{2 + len(pub)}"
    if NMAX >= 400:
        r3 = [A[n] for n in range(3, 401) if n % 6 == 3]; ro = [A[n] for n in range(3, 401) if n % 6 != 3]
        assert (len(r3), len(ro)) == (67, 331) and round(sum(r3) / 67, 2) == 3.84 and round(sum(ro) / 331, 2) == 6.97
        msg += "; means 3.84 (n=3 mod 6) vs 6.97 (others) for n<=400 as stated in A401981"
    if NMAX >= 902:
        assert [n for n in range(3, 903) if A[n] == 0] == [609] and max(A[n] for n in range(3, 903)) == 22 and A[307] == 22
        msg += "; a(n) >= 1 for 3 <= n <= 902 except a(609) = 0, maximum a(307) = 22 (n <= 902) -- now with PROVED primality"
    print(msg)
    print("ALL CHECKS PASSED")

if __name__ == "__main__":
    main()
