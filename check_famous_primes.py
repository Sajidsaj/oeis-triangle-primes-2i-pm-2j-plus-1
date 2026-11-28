#!/usr/bin/env python3
"""
Famous / standardised primes and the triangle (standard library only; uses certificates.json.gz).

Proved here (see README, Section 9 and 10):
  * Prop. (characterisation): a prime p belongs to the family iff p-1 = 2^j * (2^a +- 1) with j >= 2, a >= 1,
    i.e. iff the odd part of p-1 has the form 2^a +- 1.  Applied to every number below.
  * Each listed prime is prime (ECPP certificate checked by verify_all.check_ecpp), lies in the stated cell, and
    for ML-DSA: 1753 is a primitive 512th root of unity mod q (as stated in FIPS 204, Sect. 2.5);
    for Falcon/FN-DSA: q-1 = 2^12 * 3, so primitive 2048th (and 4096th) roots of unity exist.
  * Non-members are shown not to be in the family (odd part of p-1 is not 2^a +- 1).
"""
import gzip, json
import verify_all as V
certs = json.load(gzip.open("certificates.json.gz", "rt"))

def odd_part_is_2a_pm_1(m):
    while m % 2 == 0: m //= 2
    return any(m == 2**a + e for a in range(1, m.bit_length() + 1) for e in (1, -1))

def cert_ok(p):
    for key, c in certs[str(p.bit_length())]["p"].items():
        i, j, s = map(int, key.split(","))
        if 2**i + s * 2**j + 1 == p: return V.check_ecpp(p, c), (i, j, s)
    return False, None

members = {
  "Fermat F1 = 5": 5, "Fermat F2 = 17": 17, "Fermat F3 = 257": 257, "Fermat F4 = 65537 (RSA public exponent)": 65537,
  "Adler-32 modulus 65521 (largest prime < 2^16)": 65521,
  "NIST P-224 (SP 800-186): p = 2^224 - 2^96 + 1": 2**224 - 2**96 + 1,
  "Falcon / FN-DSA, NewHope: q = 12289": 12289,
  "ML-DSA / Dilithium (FIPS 204): q = 8380417": 8380417,
  "NTT prime 786433 = 3*2^18+1": 786433, "NTT prime 7340033 = 7*2^20+1": 7340033,
  "NTT prime 167772161 = 5*2^25+1": 167772161, "NTT prime 469762049 = 7*2^26+1": 469762049,
  "NTT prime 2113929217 = 63*2^25+1": 2113929217, "NTT prime 2281701377 = 17*2^27+1": 2281701377,
  "NTT prime 3221225473 = 3*2^30+1": 3221225473,
  "BabyBear": 2**31 - 2**27 + 1, "KoalaBear": 2**31 - 2**24 + 1, "Goldilocks": 2**64 - 2**32 + 1}
nist_others = {"NIST P-192 (2^192 - 2^64 - 1)": 2**192 - 2**64 - 1,
               "NIST P-256 (2^256 - 2^224 + 2^192 + 2^96 - 1)": 2**256 - 2**224 + 2**192 + 2**96 - 1,
               "NIST P-384 (2^384 - 2^128 - 2^96 + 2^32 - 1)": 2**384 - 2**128 - 2**96 + 2**32 - 1,
               "NIST P-521 (2^521 - 1)": 2**521 - 1}
non_members = {"Kyber / ML-KEM q = 3329 (3328 = 2^8*13)": 3329, "998244353 (= 119*2^23+1)": 998244353,
               "1004535809 (= 479*2^21+1)": 1004535809, "1811939329 (= 27*2^26+1)": 1811939329,
               "Mersenne31 2^31-1": 2**31 - 1, "Curve25519 2^255-19": 2**255 - 19}
for name, p in members.items():
    ok, rep = cert_ok(p); assert ok and rep is not None
    assert odd_part_is_2a_pm_1(p - 1) and V.v2(p - 1) >= 2
    i, j, s = rep; n = p.bit_length(); assert j == V.v2(p - 1)
    print(f"IN   {name:46s} n={n:2d}  2^{i} {'-' if s < 0 else '+'} 2^{j} + 1   cell T({n},m), m <= {j}   (ECPP verified)")
def in_family(p):                       # Prop.: p-1 = 2^j (2^a +- 1), j >= 2, a >= 1
    return V.v2(p - 1) >= 2 and odd_part_is_2a_pm_1(p - 1)
for name, p in non_members.items():
    assert not in_family(p)
    why = "j = v2(p-1) = 1 < 2 (p = 3 mod 4; odd part 2^30-1 does have the shape 2^a-1)" if p == 2**31 - 1 else "odd part of p-1 is not 2^a +- 1"
    print(f"OUT  {name:46s} {why}")
for name, p in nist_others.items():
    assert in_family(p) is False and p % 4 == 3          # all the other NIST prime-field primes are 3 mod 4 (j = 1)
    print(f"OUT  {name:46s} p = 3 (mod 4), so j = v2(p-1) = 1 < 2")
# RSA: FIPS 186-5 requires an odd e with 2^16 < e < 2^256; the smallest such e is 2^16 + 1 = 65537 = F_4
e_min = next(e for e in range(2**16 + 1, 2**16 + 10) if e % 2)
assert e_min == 65537 == 2**16 + 1 and all(65537 % d for d in range(2, 257))
print("RSA: smallest odd e with 2^16 < e (FIPS 186-5) is", e_min, "= 2^16 + 1 = Fermat prime F_4 (OpenSSL default e = 65537)")
# the cell of P-224 in the b-file: T(224, 96) = 5
def flat_index(n, m): return 3 + sum(r - 2 for r in range(3, n)) + (m - 2)
import os
BF = os.environ.get("BFILE", "b_rows3to400.txt")     # optional: b-file from OEIS or from make_bfile.py
bf = {int(a): int(b) for a, b in (l.split() for l in open(BF) if l.strip())} if os.path.exists(BF) else None
p224 = 2**224 - 2**96 + 1
Tn = lambda n, m: sum(1 for q in P224_row if (q - 1) % 2**m == 0)
_, P224_row, _, errs = V.check_row((224, certs["224"])); assert not errs and p224 in P224_row
assert Tn(224, 96) == 5 and Tn(224, 97) == 4
if bf is not None: assert bf[flat_index(224, 96)] == 5 and bf[flat_index(224, 97)] == 4
print(f"NIST P-224: p = 2^224 - 2^96 + 1 lies in row 224 (a(224) = {len(P224_row)}); T(224,96) = {Tn(224,96)} "
      f"(b-file index {flat_index(224,96)}{'' if bf is not None else ', b-file not present: value computed from the certificates'}), T(224,97) = {Tn(224,97)}: P-224 is one of 5 primes of the family with 224 bits and j >= 96, and the only one with j = 96 exactly")
assert Tn(224, 96) - Tn(224, 97) == 1
# ML-DSA root of unity and Falcon
q = 8380417
assert pow(1753, 256, q) == q - 1 and pow(1753, 512, q) == 1
print("ML-DSA: zeta = 1753 has order exactly 512 mod q = 8380417 (FIPS 204, Sect. 2.5); v2(q-1) = 13, so roots of order up to 2^13 exist")
q = 12289; assert (q - 1) == 2**12 * 3
c = next(c for c in range(2, 100) if pow(c, (q - 1) // 2, q) == q - 1); w = pow(c, 3, q)
assert pow(w, 2**11, q) == q - 1 and pow(w, 2**12, q) == 1
print("Falcon/FN-DSA: q-1 = 2^12*3; primitive 4096th root of unity", w, "(so primitive 2048th roots, as used by the FN-DSA code, exist)")
print("OK")
