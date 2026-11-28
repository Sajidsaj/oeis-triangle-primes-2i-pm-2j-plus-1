"""Machine check of Theorem 7 (README 9.3): v2(p-1) for the NIST Weierstrass prime-field curves.
Standard library only; primality by deterministic Miller-Rabin is NOT needed for the congruence claims,
but primality of each prime is confirmed by Miller-Rabin with 40 fixed bases (the ECPP proof for
P-224 is in check_famous_primes.py)."""
def v2(x):
    return (x & -x).bit_length() - 1
curves = {  # FIPS 186-4 D.2.1-D.2.5 / SP 800-186 formulas
 "P-192": (2**192 - 2**64 - 1, [(192,1),(64,-1)], -1),
 "P-224": (2**224 - 2**96 + 1, [(224,1),(96,-1)], +1),
 "P-256": (2**256 - 2**224 + 2**192 + 2**96 - 1, [(256,1),(224,-1),(192,1),(96,1)], -1),
 "P-384": (2**384 - 2**128 - 2**96 + 2**32 - 1, [(384,1),(128,-1),(96,-1),(32,1)], -1),
 "P-521": (2**521 - 1, [(521,1)], -1),
}
def mr(n):
    d, s = n-1, 0
    while d % 2 == 0: d//=2; s+=1
    for a in [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71]:
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
for name,(p,terms,c) in curves.items():
    assert mr(p) and sum(s*2**e for e,s in terms)+c == p
    # Lemma: every exponent in `terms` is >= 2, so p == c (mod 4)
    assert all(e >= 2 for e,_ in terms)
    assert p % 4 == (c % 4)
    if c == -1:
        assert p % 4 == 3 and v2(p-1) == 1
        print(name, "p = 3 mod 4, v2(p-1) = 1  -> no primitive 4th root of unity; not in family")
    else:
        e_min = min(e for e,_ in terms)
        assert v2(p-1) == e_min == 96 and len([e for e,_ in terms if e == e_min]) == 1
        # p-1 = 2^224 - 2^96 = 2^96 (2^128 - 1): odd cofactor
        assert (p-1) == 2**96 * (2**128 - 1) and (2**128-1) % 2 == 1
        print(name, "p = 1 mod 4, v2(p-1) = 96 = lowest exponent (unique), p-1 = 2^96(2^128-1): in family, i=224, j=96, n=224")
# the two other curves of SP 800-186, for the scope remark
p25519 = 2**255 - 19; p448 = 2**448 - 2**224 - 1
assert mr(p25519) and p25519 % 8 == 5 and v2(p25519-1) == 2
assert mr(p448) and p448 % 4 == 3
print("Curve25519: p = 5 mod 8, v2 = 2 (p-1 = 4*odd, odd cofactor not 2^a+-1);  Curve448: p = 3 mod 4")
print("ALL CHECKS PASSED")
