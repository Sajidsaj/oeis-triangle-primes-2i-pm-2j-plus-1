#!/usr/bin/env python3
"""
Mathematical content of the statements about BabyBear, KoalaBear and Goldilocks (standard library only).

Proved here:
  * each integer is prime (ECPP certificate from certificates.json.gz, checked by verify_all.check_ecpp),
    has the stated form 2^i -+ 2^j + 1, and lies in the stated cell of the triangle;
  * v_2(p-1) = 27 / 24 / 32  (two-adicity), so a primitive 2^m-th root of unity exists in F_p iff m <= that value;
  * explicit primitive 2^v-th roots of unity are constructed and verified;
  * the 33 'TWO_ADIC_GENERATORS' constants printed in the Plonky3 source file p3-goldilocks/src/goldilocks.rs
    (https://docs.rs/p3-goldilocks/0.5.0/src/p3_goldilocks/goldilocks.rs.html) are exactly primitive 2^k-th roots of
    unity of F_p for k = 0..32 (g[0]=1, g[k+1]^2 = g[k], g[32] has order exactly 2^32).
NOT proved (cannot be): that these fields are *used* in the named proof systems; that is documented in the README
with links to the source code of those systems.
"""
import gzip, json
import verify_all as V

certs = json.load(gzip.open("certificates.json.gz", "rt"))
def certified(p):
    n = p.bit_length(); row = certs[str(n)]
    for key, c in row["p"].items():
        i, j, s = map(int, key.split(","))
        if 2**i + s * 2**j + 1 == p: return V.check_ecpp(p, c), (i, j, s)
    return False, None

def primitive_root_2v(p):
    v = V.v2(p - 1)
    c = next(c for c in range(2, 1000) if pow(c, (p - 1) // 2, p) == p - 1)       # quadratic non-residue
    w = pow(c, (p - 1) >> v, p)
    assert pow(w, 2**(v - 1), p) == p - 1 and pow(w, 2**v, p) == 1                  # order exactly 2^v
    return v, w

fields = {"BabyBear": (2**31 - 2**27 + 1, 31, 27, 15 * 2**27 + 1),
          "KoalaBear": (2**31 - 2**24 + 1, 31, 24, 0x7f000001),
          "Goldilocks": (2**64 - 2**32 + 1, 64, 32, 0xFFFF_FFFF_0000_0001)}
for name, (p, n, j, source_constant) in fields.items():
    ok, rep = certified(p)
    assert ok and rep is not None and rep[1] == j and p.bit_length() == n and p == source_constant
    v, w = primitive_root_2v(p)
    assert v == j
    print(f"{name}: p = {p} is prime (ECPP verified), p = 2^{rep[0]} {'-' if rep[2] < 0 else '+'} 2^{rep[1]} + 1, "
          f"n = {n} bits, v2(p-1) = {v} -> cell T({n}, m) counts it for m <= {v}; primitive 2^{v}-th root of unity: {w}")
    assert p == source_constant          # equals the constant printed in the cited source code

# Plonky3 Goldilocks constants (copied from the source file cited above)
G = [0x0000000000000001, 0xffffffff00000000, 0x0001000000000000, 0xfffffffeff000001, 0xefffffff00000001,
     0x00003fffffffc000, 0x0000008000000000, 0xf80007ff08000001, 0xbf79143ce60ca966, 0x1905d02a5c411f4e,
     0x9d8f2ad78bfed972, 0x0653b4801da1c8cf, 0xf2c35199959dfcb6, 0x1544ef2335d17997, 0xe0ee099310bba1e2,
     0xf6b2cffe2306baac, 0x54df9630bf79450e, 0xabd0a6e8aa3d8a0e, 0x81281a7b05f9beac, 0xfbd41c6b8caa3302,
     0x30ba2ecd5e93e76d, 0xf502aef532322654, 0x4b2a18ade67246b5, 0xea9d5a1336fbc98b, 0x86cdcc31c307e171,
     0x4bbaf5976ecfefd8, 0xed41d05b78d6e286, 0x10d78dd8915a171d, 0x59049500004a4485, 0xdfa8c93ba46d2666,
     0x7e9bd009b86a0845, 0x400a7f755588e659, 0x185629dcda58878c]
p = 2**64 - 2**32 + 1
assert len(G) == 33 and G[0] == 1
for k in range(32): assert G[k + 1] * G[k + 1] % p == G[k]
assert pow(G[32], 2**31, p) == p - 1 and pow(G[32], 2**32, p) == 1
for k in range(33):                                   # g[k] has order exactly 2^k
    assert pow(G[k], 2**k, p) == 1 and (k == 0 or pow(G[k], 2**(k - 1), p) == p - 1)
print("Goldilocks: all 33 TWO_ADIC_GENERATORS constants of the Plonky3 source are primitive 2^k-th roots of unity "
      "(k = 0..32); no primitive 2^33-th root exists because v2(p-1) = 32.")
print("OK")
