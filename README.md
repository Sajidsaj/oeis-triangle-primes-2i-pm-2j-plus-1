# Proofs and machine-checked verification for the OEIS triangle T(n,m)

[![DOI](https://zenodo.org/badge/github/1475633851.svg)](https://doi.org/10.5281/zenodo.24629954)

Triangle read by rows: **T(n,m)** is the number of n-bit primes p of the form 2^i ± 2^j + 1 with i > j ≥ 2 such that p ≡ 1 (mod 2^m), for n ≥ 3 and 2 ≤ m ≤ n−1.
Column m = 2 is [A401981](https://oeis.org/A401981).

This repository contains

1. **complete mathematical proofs** of every statement made in the OEIS entry (Sections 1–8), and
2. a **computer-checkable proof** that the table of values is correct for all rows 3 ≤ n ≤ 902 (the OEIS entry itself only claims n ≤ 400), using *no probable-prime assumption* (Section 8). It is checked by a ~100-line, standard-library-only Python program, `verify_all.py`, which does not depend on PARI/GP, sympy or any other software.

Everything in this repository was re-run before publication; the logs are included (`verify_output.txt`, `negative_tests_output.txt`, `factorization_check_output.txt`).

| Claim in the OEIS entry | Where it is proved | Machine-checked for n ≤ 400 |
|---|---|---|
| T(n,m) = #{n-bit primes 2^i ± 2^j+1 with i>j≥m}; j = v₂(p−1) depends only on p | Thm 1 | yes |
| T(n,2) = A401981(n); rows weakly decreasing; T(n,n)=0; T(n,m)−T(n,m+1) = #{p : v₂(p−1)=m}; Σ_m T(n,m) = Σ_p (v₂(p−1)−1) | Cor. 1 | yes |
| Factorization of x^(2^(m−1))+1 over F_p; F_p has a primitive 2^m-th root of unity iff m ≤ v₂(p−1) | Thm 2 | yes (order of p mod 2^m for all p, m<70); also by direct factorization in PARI for n ≤ 40, m ≤ 8 |
| T(n,⌈n/2⌉) counts the Proth primes | Thm 3 | yes |
| T(n,m) ≤ 2(n−m−1) for 2 ≤ m ≤ n−2 | Thm 4 | yes |
| T(n,n−1) = [2^(n−1)+1 prime]; equals 1 only for n=3,5,9,17 when n ≤ 400 (Fermat numbers F₁..F₄) | Thm 5 | yes |
| Parity of j (reduce mod 3) | Thm 6 | yes |
| All numerical examples (T(23,13), T(31,24), T(31,27), T(31,28), T(64,32), T(5,3), T(6,3)) | Section 8 | yes |
| BabyBear, KoalaBear, Goldilocks: primality, form, cell of the triangle, two-adicity, roots of unity; the 33 root-of-unity constants of the Plonky3 source | Section 9 | yes (`check_zk_fields.py`) |
| That these three fields are *used* in zero-knowledge proof systems | Section 9.2 (primary sources, not a theorem) | n/a |
| The family equals {primes k·2^j+1 : j ≥ 2, k = 2^a ± 1} | Cor. 2 | yes |
| ML-DSA (FIPS 204) q = 8380417, Falcon/FN-DSA q = 12289, the NIST P-224 prime, Adler-32 modulus 65521, Fermat primes and several NTT primes lie in the triangle; the other NIST primes (P-192/256/384/521), Kyber's 3329, 998244353, Mersenne31, Curve25519 do not | Section 9.1 | yes (`check_famous_primes.py`) |
| Second, independent primality proofs (Proth's theorem) for 3015 of the 6057 primes of rows 3..902 | Section 10 | yes (`check_proth_and_oeis.py`) |
| Rows 4..902 reproduce OEIS A002253 (3·2^k+1 prime) exactly | Section 10 | yes |
| Complete lists of the primes of the family with n = 16, 31, 32, 61, 62, 63, 64 bits | Section 11 | yes (`wordsize_table.py`) |
| DATA field (78 terms) and b-file (n = 3..79403) | Section 9 | yes |

Throughout, "n-bit" means 2^(n−1) ≤ p < 2^n, v₂(x) is the 2-adic valuation, and S_n denotes the set of n-bit primes of the form 2^i ± 2^j + 1 with i > j ≥ 2 (so A401981(n) = |S_n|).

---

## 1. Where the candidates live

**Lemma 1 (bit length).** Let i > j ≥ 2 and q = 2^i + 2^j + 1 or q = 2^i − 2^j + 1.
* If q = 2^i + 2^j + 1, then 2^i < q < 2^(i+1), so q has i+1 bits.
* If q = 2^i − 2^j + 1, then 2^(i−1) < q < 2^i, so q has i bits.

*Proof.* Plus: q > 2^i is clear, and q ≤ 2^i + 2^(i−1) + 1 < 2^(i+1) because 2^(i−1) + 1 < 2^i for i ≥ 2. Minus: j ≤ i−1 gives q ≥ 2^i − 2^(i−1) + 1 = 2^(i−1) + 1 > 2^(i−1), and j ≥ 2 gives q ≤ 2^i − 3 < 2^i. ∎

**Consequence.** An n-bit number of the form in question is exactly one of
* 2^(n−1) + 2^j + 1 with 2 ≤ j ≤ n−2 (plus type, i = n−1), or
* 2^n − 2^j + 1 with 2 ≤ j ≤ n−1 (minus type, i = n).

In particular the candidate list is finite and explicit; no i other than n−1 and n can occur. (The PARI program in the entry runs over all i ≤ n+1 and is therefore complete.)

---

## 2. The valuation j and the definition of the triangle

**Lemma 2.** If p = 2^i ± 2^j + 1 with i > j ≥ 1, then p − 1 = 2^j (2^(i−j) ± 1) and 2^(i−j) ± 1 is odd, hence **v₂(p−1) = j**. In particular j depends only on the number p, not on the chosen representation (a number may have two: see Thm 4).

*Proof.* i − j ≥ 1, so 2^(i−j) is even and 2^(i−j) ± 1 is odd (and ≥ 1). ∎

**Theorem 1.** For 2 ≤ m ≤ n−1, T(n,m) = #{p ∈ S_n : v₂(p−1) ≥ m} = #{n-bit primes of the form 2^i ± 2^j + 1 with i > j ≥ m}. Moreover 2 ≤ v₂(p−1) ≤ n−1 for every p ∈ S_n.

*Proof.* For p ∈ S_n (p > 2) we have p−1 > 0, so p ≡ 1 (mod 2^m) ⇔ 2^m | p−1 ⇔ m ≤ v₂(p−1) = j (Lemma 2), and j ≥ 2 by definition of S_n. Hence T(n,m) counts the p ∈ S_n with j ≥ m, which are exactly the n-bit primes with a representation having j ≥ m. Finally 2^j ≤ p−1 < 2^n gives j ≤ n−1. ∎

**Corollary 1.** For every n ≥ 3:
1. T(n,2) = |S_n| = A401981(n).
2. T(n,m) ≥ T(n,m+1) (rows are weakly decreasing), because the sets {j ≥ m+1} ⊂ {j ≥ m}.
3. Putting T(n,n) := 0 is consistent: no p ∈ S_n has v₂(p−1) ≥ n.
4. T(n,m) − T(n,m+1) = #{p ∈ S_n : v₂(p−1) = m}.
5. Σ_{m=2}^{n−1} T(n,m) = Σ_{p∈S_n} (v₂(p−1) − 1).

*Proof.* (1) m = 2: every p ∈ S_n has j ≥ 2. (2)–(4) are immediate from Thm 1. (5) By Thm 1 a prime p with j = v₂(p−1) ≤ n−1 is counted in exactly the columns m = 2, …, j, i.e. j − 1 times. ∎

**Corollary 2 (description without i and s).** A prime p has the form 2^i ± 2^j + 1 with i > j ≥ 2 if and only if p − 1 = 2^j·(2^a ± 1) with j ≥ 2 and a ≥ 1, i.e. iff v₂(p−1) ≥ 2 and the odd part of p−1 has the shape 2^a ± 1. Then j = v₂(p−1) and i = a + j.

*Proof.* (⇒) Lemma 2 with a = i − j ≥ 1. (⇐) p = 2^j(2^a ± 1) + 1 = 2^(a+j) ± 2^j + 1 with i = a + j > j ≥ 2. ∎

So the triangle counts the n-bit primes p = k·2^j + 1 whose cofactor k is a Mersenne- or Fermat-type number 2^a ± 1 — a natural family of "NTT-friendly" primes (2^j | p − 1).

---

## 3. Roots of unity, factorization, and NTT

Let p ∈ S_n and j = v₂(p−1) ≥ 2. Let m ≥ 2 and f(x) = x^(2^(m−1)) + 1 ∈ F_p[x].

**Lemma 3 (lifting the exponent for p ≡ 1 mod 4).** If x ≡ 1 (mod 4) then v₂(x² − 1) = v₂(x−1) + 1, and if k is odd then v₂(x^k − 1) = v₂(x−1). Consequently, for p ≡ 1 (mod 4) and every k ≥ 1: **v₂(p^k − 1) = v₂(p−1) + v₂(k).**

*Proof.* x² − 1 = (x−1)(x+1) and x + 1 ≡ 2 (mod 4), so v₂(x+1) = 1. For odd k, x^k − 1 = (x−1)(1 + x + … + x^(k−1)) and the second factor is a sum of k odd numbers, hence odd. Write k = 2^a·u with u odd. Squaring a times keeps the base ≡ 1 (mod 4), so v₂(p^(2^a) − 1) = v₂(p−1) + a, and then v₂((p^(2^a))^u − 1) = v₂(p^(2^a) − 1) by the odd case. ∎

**Theorem 2.** Let d = 2^max(0, m−j). Then f is separable over F_p and is the product of exactly 2^(m−1)/d distinct irreducible polynomials, **all of degree d**. In particular f splits completely into linear factors iff m ≤ j. Moreover F_p contains a primitive 2^m-th root of unity iff m ≤ j.

*Proof.*
* *Separable.* f′ = 2^(m−1) x^(2^(m−1)−1); p is odd, so the only root of f′ is 0, and f(0) = 1 ≠ 0.
* *Roots.* A root ζ in an algebraic closure satisfies ζ^(2^(m−1)) = −1 ≠ 1 (p odd), so ζ^(2^m) = 1 and the multiplicative order of ζ is exactly 2^m.
* *Degree of a root.* ζ ∈ F_(p^e) ⇔ ζ^(p^e − 1) = 1 ⇔ 2^m | p^e − 1. So the degree of ζ over F_p is the least e with 2^m | p^e − 1, i.e. the multiplicative order of p modulo 2^m. This number is the same for every root, so all irreducible factors have the same degree e.
* *Computing e.* By Lemma 3, v₂(p^e − 1) = j + v₂(e), so 2^m | p^e − 1 ⇔ v₂(e) ≥ m − j. The least such e is 1 if m ≤ j and 2^(m−j) if m > j. So e = d.
* *Number of factors.* deg f = 2^(m−1), hence 2^(m−1)/d factors.
* *Primitive root of unity.* F_p^* is cyclic of order p−1, so it contains an element of order 2^m iff 2^m | p−1 iff m ≤ j. ∎

Together with Thm 1: T(n,m) is the number of primes in S_n for which x^(2^(m−1)) + 1 splits completely over F_p, equivalently for which length-2^m number-theoretic transforms exist over F_p.

*Direct check.* `check_factorization_pari.py` factors x^(2^(m−1))+1 over F_p with PARI for every p ∈ S_n, n ≤ 40, 2 ≤ m ≤ 8 (1204 cases) and compares with the prediction; `verify_all.py` checks the multiplicative order of p modulo 2^m for every p ∈ S_n, n ≤ 400, m < 70.

---

## 4. Proth primes

A Proth prime is a prime p = k·2^j + 1 with k odd and k < 2^j.

**Theorem 3.** Let n ≥ 3 and p an n-bit prime, p − 1 = k·2^j with k odd. Then k < 2^j ⇔ 2j ≥ n ⇔ j ≥ ⌈n/2⌉. Hence T(n, ⌈n/2⌉) is the number of Proth primes in S_n (note 2 ≤ ⌈n/2⌉ ≤ n−1 for n ≥ 3).

*Proof.* p is odd and 2^(n−1) is even, so p ≥ 2^(n−1) + 1; hence 2^(n−1) ≤ p − 1 = k·2^j < 2^n.
(⇐) If 2j ≥ n, then k·2^j < 2^n ≤ 2^(2j), so k < 2^j.
(⇒) If k < 2^j, then 2^(n−1) ≤ k·2^j < 2^(2j), so n−1 < 2j, i.e. n ≤ 2j (integers), i.e. j ≥ ⌈n/2⌉.
By Thm 1, T(n,⌈n/2⌉) = #{p ∈ S_n : j ≥ ⌈n/2⌉}. ∎

---

## 5. The bound T(n,m) ≤ 2(n−m−1)

**Theorem 4.** For 2 ≤ m ≤ n−2: T(n,m) ≤ 2(n−m−1). For m = n−1: T(n,n−1) ≤ 1.

*Proof.* By Lemma 1 and Thm 1, T(n,m) counts primes among the integers
* 2^(n−1) + 2^j + 1, m ≤ j ≤ n−2 — that is n−1−m integers, and
* 2^n − 2^j + 1, m ≤ j ≤ n−1 — that is n−m integers.

The two lists overlap: for j = n−2 both give 3·2^(n−2) + 1 (since 2^n − 2^(n−2) = 3·2^(n−2) = 2^(n−1) + 2^(n−2)), and this j lies in both ranges because m ≤ n−2. So there are at most (n−1−m) + (n−m) − 1 = 2(n−m−1) distinct candidates. Equivalently: each j with m ≤ j ≤ n−3 contributes at most two integers, while j = n−2 (the integer 3·2^(n−2)+1) and j = n−1 (the integer 2^(n−1)+1) contribute at most one each. For m = n−1 the only candidate is j = n−1, i.e. 2^(n−1)+1. ∎

---

## 6. The last column and Fermat numbers

**Theorem 5.** For n ≥ 3, T(n,n−1) = [2^(n−1) + 1 is prime]. If 2^(n−1)+1 is prime then n−1 is a power of 2, and 2^(n−1)+1 = F_k := 2^(2^k) + 1 with n−1 = 2^k. For n ≤ 400 this happens exactly for n = 3, 5, 9, 17 (F₁ = 5, F₂ = 17, F₃ = 257, F₄ = 65537); for all other n with 3 ≤ n ≤ 400, T(n,n−1) = 0.

*Proof.*
* *Formula.* By Thm 1, T(n,n−1) counts p ∈ S_n with v₂(p−1) ≥ n−1. Since p − 1 < 2^n, this forces p − 1 = 2^(n−1) (the only multiple of 2^(n−1) in [1, 2^n)), i.e. p = 2^(n−1) + 1. Conversely 2^(n−1) + 1 = 2^n − 2^(n−1) + 1 has the required form (i = n, j = n−1 ≥ 2) and exactly n bits, so it lies in S_n iff it is prime.
* *Power of 2.* If n−1 = d·e with d > 1 odd, then 2^e + 1 divides 2^(de) + 1 (because x + 1 | x^d + 1 for odd d), and 1 < 2^e + 1 < 2^(n−1) + 1. So 2^(n−1) + 1 is composite. Hence n−1 = 2^k.
* *n ≤ 400.* Then n−1 ∈ {2, 4, 8, 16, 32, 64, 128, 256}, i.e. 2^(n−1)+1 = F_k, k = 1..8. F₁..F₄ are prime. F₅..F₈ are composite, with the explicit proper factors
  F₅: 641, F₆: 274177, F₇: 59649589127497217, F₈: 1238926361552897
  (divisibility is checked in `verify_all.py`). ∎

---

## 7. Parity of j (reduction modulo 3)

**Theorem 6.** Let p be a prime in S_n.
* If n is even and p = 2^n − 2^j + 1, then j is even.
* If n is odd and p = 2^(n−1) + 2^j + 1, then j is odd.

*Proof.* 2^k ≡ (−1)^k (mod 3), and p > 3 because p ≥ 2^(n−1) + 1 ≥ 5. If n is even and j odd: p ≡ 1 − (−1) + 1 = 3 ≡ 0 (mod 3), contradicting primality of p > 3. If n is odd, n−1 is even, and for j even: p ≡ 1 + 1 + 1 = 3 ≡ 0 (mod 3), again a contradiction. ∎

---

## 8. Rows 3 ≤ n ≤ 902: the counts are *proved*, not probable

A probable-prime test can only certify compositeness, not primality, so a count of primes needs certificates for the primes found. We produce them and check them with an independent program.

**What is certified.** For every n from 3 to 902 and every integer q = 2^i ± 2^j + 1 with i > j ≥ 2 and exactly n bits (the generators enumerate i ≤ n+1, the verifier i ∈ [n−3, n+1]; by Lemma 1 only i ∈ {n−1, n} can occur, and for n ≤ 400 the verifier also brute-forces all i ≤ n+7 to confirm it):

* if q is composite, a **Fermat witness**: a prime b with b^(q−1) ≢ 1 (mod q) — by Fermat's little theorem this proves q composite;
* if q is prime, an **ECPP certificate** (Goldwasser–Kilian / Atkin–Morain), generated by PARI/GP 2.15 (`primecert`) and checked by `verify_all.py` without PARI.

In total **6057 primes** (ECPP) and **803 044 composite candidates** (Fermat witnesses) were certified: 2564 primes for n ≤ 400 and 3493 for 401 ≤ n ≤ 902, i.e. 6057 = Σ_{n=3}^{902} A401981(n). Rows n ≤ 400 are in `certificates.json.gz` (format v1, keyed by (i,j,s)); rows 401..902 are in `certificates_401_500.json.gz` … `certificates_901_902.json.gz` (compact format v2: one entry per candidate in a fixed enumeration order, the intermediate primes N_k of each ECPP chain are not stored but re-derived from N_{k+1} = (N_k+1−t_k)/s_k).

**Why the ECPP check is a proof (Goldwasser–Kilian).** Let N be coprime to 6 and E: y² = x³ + ax + b over Z/N with gcd(4a³+27b², N) = 1. Let P ∈ E(Z/N), s ≥ 1, and q a prime with q > (N^(1/4) + 1)². Suppose the affine computations Q = [s]P and [q−1]Q = −Q (equivalently [q]Q = O) succeed without meeting a non-invertible denominator, and Q ≠ O. Then N is prime.
*Proof.* Let r be a prime divisor of N with r ≤ √N. Because every denominator is invertible mod N, the computation mod r is the true group law on E(F_r) and Q mod r ≠ O with [q]Q = O; so the order of Q mod r is exactly q (q is prime) and q divides |E(F_r)| ≤ r + 1 + 2√r = (√r + 1)². Since r ≤ √N we get q ≤ (N^(1/4) + 1)², a contradiction. So N has no prime factor ≤ √N. ∎
The verifier checks the chain N = N₀ → N₁ = q₀ → … until q < 2^64, where it uses a deterministic Miller–Rabin test (the first 12 prime bases are a proven deterministic test below 3.3·10^24).
At every step the verifier checks q > (⌊N^(1/4)⌋ + 2)², a slightly *stronger* condition than the theorem needs.

**What `verify_all.py` re-derives** (all rows 3 ≤ n ≤ 902):
1. every candidate has a valid certificate (above); the sets S_n are therefore proved (this is the part that takes ~31 minutes: 6057 elliptic-curve chains in pure Python);
2. Lemma 1 (no n-bit candidate with i ∉ {n−1, n}; tested for all i ≤ n+7 when n ≤ 400 and for n−3 ≤ i ≤ n+7 otherwise), Lemma 2 (v₂(p−1) = j for every representation), Thm 3 (k<2^j ⇔ 2j ≥ n ⇔ j ≥ ⌈n/2⌉), Thm 6, Thm 2 (multiplicative order of p mod 2^m = 2^max(0,m−j) for m < 70), Cor. 1 (all five items), Thm 4, Thm 5 (including the explicit factors of F₅..F₈ and an explicit proper factor 2^e+1 for every other n);
3. the triangle computed from the proved sets equals the DATA field of the entry (78 terms) and the b-file (79 401 terms, indices 3..79403);
4. every numerical example in the entry;
5. the column m = 2 equals the published data of [A401981](https://oeis.org/A401981) (n = 3..88), and the following facts about A401981, which this report proves for n ≤ 902: a(n) ≥ 1 for 3 ≤ n ≤ 902 except a(609) = 0, and the maximum for n ≤ 902 is a(307) = 22; it also reproduces the statement (made in the A401981 entry) that the mean of a(n) over n ≤ 400 is 3.84 for n ≡ 3 (mod 6) and 6.97 otherwise. For 401 ≤ n ≤ 902 the certificates here give ECPP proofs of every prime counted.

`test_verifier_rejects_tampering.py` shows that the verifier **rejects** corrupted input: altered trace, cofactor, curve or point; truncated chains; a certificate attached to a different number; the "small prime" shortcut used for a >64-bit number; a composite filed as prime; a prime filed as composite; wrong Fermat witnesses; missing certificates (37 negative tests for format v1 in `negative_tests_output.txt`, and 12 more for the compact format v2 used for rows 401..902 in `test_verifier_v2_rejects_tampering.py` / `negative_tests_v2_output.txt`; all pass).

---

## 9. Well-known primes in the triangle

### 9.1 Standards, NTT primes, and what is *not* in the family

`check_famous_primes.py` (output: `famous_primes_output.txt`) verifies, for each prime below, the ECPP certificate, the representation 2^i ± 2^j + 1 and its cell T(n,m) (the prime is counted by T(n,m) exactly for 2 ≤ m ≤ j = v₂(p−1)), and, by Cor. 2, membership.

| prime | known as | form | n | j | source for the *use* (not a theorem) |
|---|---|---|---|---|---|
| 8380417 | modulus of ML-DSA (Dilithium), NIST FIPS 204 | 2^23 − 2^13 + 1 | 23 | 13 | FIPS 204 (published August 13, 2024) §2.3 "q = 2^23 − 2^13 + 1 = 8380417", §2.5 "ζ = 1753 … a 512th root of unity" — <https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.204.pdf> |
| 12289 | modulus of Falcon / FN-DSA (and NewHope) | 2^13 + 2^12 + 1 | 14 | 12 | NewHope, §2.3: "R_q = Z_q[X]/(X^n + 1) with n = 1024 and q = 12289" — <https://cryptojedi.org/papers/newhope-20151101.pdf>; Falcon specification — <https://www.di.ens.fr/~prest/Publications/falcon.pdf>; Falcon spec §3.4.1 (binary case "q = 12289") and its NTT remark "q = 12289 = 1 + 12 · 2048"; Pornin, *New Efficient, Constant-Time Implementations of Falcon*, §2: "q = 12289 = 3×2^12+1", <https://eprint.iacr.org/2019/893.pdf>; FN-DSA code `const Q: u32 = 12289;` and the comment "g is a primitive 2048-th root of 1 modulo q" — <https://docs.rs/fn-dsa-comm/0.3.0/src/fn_dsa_comm/mq.rs.html> |
| 224-bit prime 2^224 − 2^96 + 1 | prime of the NIST curve P-224 | 2^224 − 2^96 + 1 | 224 | 96 | NIST SP 800-186 §3.2.1.2 (P-224): "p: 2^224 − 2^96 + 1" — <https://nvlpubs.nist.gov/nistpubs/SpecialPublications/NIST.SP.800-186.pdf>; FIPS 186-4 §D.2.2 — <https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-4.pdf>; SafeCurves table lists "NIST P-224: 2^224 - 2^96 + 1" — <https://safecurves.cr.yp.to/field.html> |
| 5, 17, 257, 65537 | Fermat primes F₁…F₄ | 2^n − 2^(n−1) + 1 | 3, 5, 9, 17 | n−1 | Thm 5. **65537 as RSA exponent:** FIPS 186-5 §5.4 item (e) and Appendix A.1.1 item 1(b) (primary source <https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-5.pdf>) require "The exponent e shall be an odd, positive integer such that 2^16 < e < 2^256" (also quoted in the Linux kernel patch <https://lore.kernel.org/lkml/4502349.tsrQG4AIub@tauon.chronox.de/t/>), so the smallest admissible e is 2^16 + 1 = 65537 = F₄; OpenSSL: "The default value is 65537 … may be any odd number greater than or equal to 65537" — <https://docs.openssl.org/4.0/man7/EVP_PKEY-RSA>. **Constructible polygons:** since 65537 is a Fermat prime the regular 65537-gon is constructible with compass and straightedge (MathWorld: "because 65537 is a Fermat prime, as proved by Gauss"; Hermes spent about ten years on an explicit construction) — <https://mathworld.wolfram.com/65537-gon.html> |
| 65521 | modulus of Adler-32 (largest prime below 2^16) | 2^16 − 2^4 + 1 | 16 | 4 | Go `hash/adler32` (go1.16), two consecutive source lines: the comment "mod is the largest prime that is less than 65536." followed by the constant `mod = 65521` (the package comment also says "done modulo 65521") — <https://go.googlesource.com/go/+/go1.16/src/hash/adler32/adler32.go> |
| 167772161 = 5·2^25+1, 2281701377 = 17·2^27+1 | NTT primes with primitive root 3 | 2^27 + 2^25 + 1, 2^31 + 2^27 + 1 | 28, 32 | 25, 27 | listed in the header of the NTT code <https://github.com/EndlessCheng/codeforces-go/blob/master/copypasta/math_ntt.go> |
| 786433, 7340033, 469762049, 2113929217, 3221225473 | NTT-friendly (2^j divides p−1, proved) | see `famous_primes_output.txt` | 20, 23, 29, 31, 32 | 18, 20, 26, 25, 30 | no usage claim is made for these |

Primes that are **not** in the family (so the right sentence is "several well-known NTT-friendly primes lie in the triangle", not "all"): Kyber/ML-KEM q = 3329 (3328 = 2^8·13), 998244353 = 119·2^23+1, 1004535809 = 479·2^21+1, 1811939329 = 27·2^26+1 (the cofactors 13, 119, 479, 27 are not of the form 2^a ± 1), Curve25519 2^255 − 19, and Mersenne31 = 2^31 − 1 (its p − 1 = 2·(2^30 − 1) has the right shape but j = 1 < 2). **Among the five NIST Weierstrass prime-field curves P-192/224/256/384/521 only P-224 is in the family** (Theorem 7 in 9.3): P-192 (2^192 − 2^64 − 1), P-256, P-384 and P-521 (2^521 − 1) are all ≡ 3 (mod 4), i.e. j = v₂(p−1) = 1. The formulas are quoted from FIPS 186-4 Appendix D.2.1–D.2.5 (<https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-4.pdf>; FIPS 186-4 is withdrawn and superseded by FIPS 186-5/SP 800-186: SP 800-186 §3.2.1.2–3.2.1.5 gives the same formulas for P-224/256/384/521, while for P-192 it only says "legacy-use only. See [FIPS_186-4]"). P-224 is the exception with v₂(p−1) = 96; in the table, T(224,96) = 5 (b-file index 24628) and P-224 is the only 224-bit prime of the family with j = 96 exactly.

Also checked: ζ = 1753 has order exactly 512 modulo 8380417, and 12289 − 1 = 2^12·3 so primitive 2048-th and 4096-th roots of unity exist modulo 12289.

### 9.2 BabyBear, KoalaBear, Goldilocks (zero-knowledge proof systems)

**What is a theorem and is machine-checked** (`check_zk_fields.py`, output in `zk_fields_output.txt`):

| field | p | form | n | v₂(p−1) | counted by T(n,m) for |
|---|---|---|---|---|---|
| BabyBear | 2013265921 = 15·2^27+1 | 2^31 − 2^27 + 1 | 31 | 27 | m ≤ 27 |
| KoalaBear | 2130706433 = 127·2^24+1 | 2^31 − 2^24 + 1 | 31 | 24 | m ≤ 24 |
| Goldilocks | 18446744069414584321 | 2^64 − 2^32 + 1 | 64 | 32 | m ≤ 32 |

* each p is prime (ECPP certificate, checked without PARI) and equals the constant printed in the cited source code (`15 * (1 << 27) + 1`, `0x7f000001`, `0xFFFF_FFFF_0000_0001`);
* by Thm 2, a primitive 2^m-th root of unity exists in F_p iff m ≤ v₂(p−1), so these fields support NTTs of length up to 2^27, 2^24, 2^32 respectively and no longer (explicit primitive 2^v-th roots are constructed and verified in the script);
* the **33 `TWO_ADIC_GENERATORS` constants** printed in the Plonky3 source for Goldilocks are verified to be exactly primitive 2^k-th roots of unity, k = 0, …, 32 (g₀ = 1, g_{k+1}² = g_k, g₃₂ of order exactly 2^32). So the numbers used in production code are precisely the objects described by column m of the triangle in row n = 64.

**What is not a theorem and cannot be proved**: that these fields are *used* in zero-knowledge proof systems. That is a statement about software and is documented by the source code of those systems (all pages were read for this report):

* BabyBear — RISC Zero: `pub const P: u32 = 15 * (1 << 27) + 1;` and `MAX_ROU_PO2 = 27`, <https://docs.rs/risc0-core/2.0.1/src/risc0_core/field/baby_bear.rs.html>; Plonky3 notes: p = 2^31 − 2^27 + 1, two-adicity 27, <https://hackmd.io/@Syxton/small_fields_in_plonky3>.
* KoalaBear — Plonky3 notes: p = 2^31 − 2^24 + 1 = 127·2^24 + 1, two-adicity 24 (same page as above); NVIDIA cuPQC NTT library lists `KoalaBear = 2130706433; // 2^31 - 2^24 + 1` and `BabyBear = 2013265921; // 2^31 - 2^27 + 1`, <https://docs.nvidia.com/cuda/cupqc/libraries/cupqc_ntt/api/prime_fields.html>; the SP1-GPU crate `sp1-gpu-sys` contains `kb31_t.cuh` with the comment "The prime modulus of the KoalaBear field." and `MOD = 0x7f000001`, <https://docs.rs/crate/sp1-gpu-sys/6.2.4/source/include/fields/kb31_t.cuh>; Plonky3 crate `p3-koala-bear` (described as "Plonky3 is a toolkit for implementing polynomial IOPs (PIOPs), such as PLONK and STARKs"), <https://rust-digger.code-maven.com/crates/p3-koala-bear>; the HackMD note lists `BabyBear`, `KoalaBear` and the 64-bit `Goldilocks` among the fields currently in Plonky3 — <https://hackmd.io/@Syxton/small_fields_in_plonky3>.
* Goldilocks — Plonky2: "Its order is 2^64 − 2^32 + 1", `TWO_ADICITY = 32`, <https://docs.rs/crate/plonky2_field/0.1.0/source/src/goldilocks_field.rs>; Plonky3: `P = 0xFFFF_FFFF_0000_0001`, `TWO_ADICITY = 32` and the 33 generators, <https://docs.rs/p3-goldilocks/0.5.0/src/p3_goldilocks/goldilocks.rs.html>; RISC Zero: `P = 2^64 − 2^32 + 1`, `MAX_ROU_PO2 = 32`, <https://docs.rs/risc0-core/0.16.1/src/risc0_core/field/goldilocks.rs.html>.

Wording used in the final OEIS entry: "are among the finite fields implemented in Plonky3, a toolkit for polynomial IOPs" (source: the Plonky3 note linked above).

### 9.3 Theorem 7 (NIST prime-field curves)

**Theorem 7.** Let p = 2^a + Σ_k ε_k 2^(e_k) + c with c ∈ {+1, −1}, ε_k = ±1, a > every e_k ≥ 2 (a "Solinas-type" prime with the low terms at exponents ≥ 2).
(a) p ≡ c (mod 4). In particular, if c = −1 then p ≡ 3 (mod 4), v₂(p−1) = 1, F_p has no primitive 4th root of unity, and p is not counted by any T(n,m) (all primes counted have j ≥ 2).
(b) If c = +1 and the smallest exponent e_min among the terms is attained exactly once, then v₂(p−1) = e_min.

*Proof.* (a) Every power 2^e with e ≥ 2 is divisible by 4, so p ≡ c (mod 4); c = −1 gives p ≡ 3 (mod 4), hence p−1 = 2·odd and v₂ = 1. By Lemma 2 every prime counted has v₂(p−1) = j ≥ 2, so p is not counted. (b) p−1 = Σ ± 2^e; dividing by 2^(e_min) leaves an odd number (one odd term plus even terms). ∎

*Application* (FIPS 186-4 D.2.1–D.2.5): P-192, P-256, P-384, P-521 have c = −1, so ≡ 3 (mod 4) and are not in the triangle. P-224 = 2^224 − 2^96 + 1 has c = +1 and p−1 = 2^96·(2^128 − 1), so v₂(p−1) = 96: it is the family member i = 224, j = 96, counted by T(224,m) for m ≤ 96, and F_p supports NTTs of length up to 2^96 only. Scope: of the other two curves in SP 800-186, Curve25519 has p ≡ 5 (mod 8), v₂(p−1) = 2 with cofactor (p−1)/4 not of the form 2^a ± 1 (checked), so it is not in the family, and Curve448 (2^448 − 2^224 − 1) is ≡ 3 (mod 4). Machine check: `check_nist_theorem.py` (output `nist_theorem_output.txt`).

---

## 10. Two independent cross-checks

`check_proth_and_oeis.py` (output: `proth_oeis_output.txt`).

**Proth's theorem as a second primality proof.** *Let N = k·2^j + 1 with k odd and k < 2^j. If a^((N−1)/2) ≡ −1 (mod N) for some integer a, then N is prime.*
*Proof.* Let r be a prime divisor of N. a^(N−1) ≡ 1 (mod r) while a^((N−1)/2) ≡ −1, so the order of a modulo r divides N − 1 = k·2^j but not (N−1)/2; hence 2^j divides that order, which divides r − 1. So r ≥ 2^j + 1. If N were composite we would have N ≥ r² > 2^(2j) > k·2^j + 1 = N (because k < 2^j), a contradiction. ∎
By Thm 3, a prime of S_n has k < 2^j iff 2j ≥ n. For each of the **3015** primes of rows 3..902 with 2j ≥ n the script finds a base a with a^((p−1)/2) ≡ −1 (mod p): a second proof of primality by a single modular exponentiation, with no elliptic curves. In every row the number of such primes equals T(n, ⌈n/2⌉) of the table (49.8 % of all primes are Proth primes).

**OEIS A002253.** The prime 3·2^(n−2) + 1 (j = n − 2) lies in S_n for n ≥ 4. The exponents k = n − 2 found in the certified rows 4..902 are 2, 5, 6, 8, 12, 18, 30, 36, 41, 66, 189, 201, 209, 276, 353, 408, 438, 534, which is exactly the list of [A002253](https://oeis.org/A002253) (numbers k such that 3·2^k + 1 is prime) in the range 2 ≤ k ≤ 900 (A002253 additionally has k = 1, because 7 = 2^3 − 2^1 + 1 has j = 1, and then continues with 2208). So the independently computed rows reproduce a published sequence with no missing and no extra term.

---

## 11. Complete lists of word-size primes of the family

By Lemma 1 and the certificates, the following lists are *complete* (the rows were re-verified by `wordsize_table.py`; output for all of n = 16, 31, 32, 61, 62, 63, 64 in `wordsize_table_output.txt`). Counts: a(16) = 6, a(31) = 13, a(32) = 7, a(61) = 8, a(62) = 4, a(63) = 3, a(64) = 8, as in A401981.

**n = 31 (13 primes)**

| p | form | k·2^j + 1 | j = v₂(p−1) |
|---|---|---|---|
| 2013265921 | 2^31 − 2^27 + 1 | 15·2^27 + 1 | 27 |
| 1107296257 | 2^30 + 2^25 + 1 | 33·2^25 + 1 | 25 |
| 2113929217 | 2^31 − 2^25 + 1 | 63·2^25 + 1 | 25 |
| 2130706433 | 2^31 − 2^24 + 1 | 127·2^24 + 1 | 24 |
| 1074266113 | 2^30 + 2^19 + 1 | 2049·2^19 + 1 | 19 |
| 2146959361 | 2^31 − 2^19 + 1 | 4095·2^19 + 1 | 19 |
| 1073872897 | 2^30 + 2^17 + 1 | 8193·2^17 + 1 | 17 |
| 2147352577 | 2^31 − 2^17 + 1 | 16383·2^17 + 1 | 17 |
| 1073750017 | 2^30 + 2^13 + 1 | 131073·2^13 + 1 | 13 |
| 2147483137 | 2^31 − 2^9 + 1 | 4194303·2^9 + 1 | 9 |
| 1073741953 | 2^30 + 2^7 + 1 | 8388609·2^7 + 1 | 7 |
| 1073741857 | 2^30 + 2^5 + 1 | 33554433·2^5 + 1 | 5 |
| 1073741833 | 2^30 + 2^3 + 1 | 134217729·2^3 + 1 | 3 |

**n = 32 (7 primes)**

| p | form | k·2^j + 1 | j = v₂(p−1) |
|---|---|---|---|
| 3221225473 | 2^31 + 2^30 + 1 | 3·2^30 + 1 | 30 |
| 2281701377 | 2^31 + 2^27 + 1 | 17·2^27 + 1 | 27 |
| 2151677953 | 2^31 + 2^22 + 1 | 513·2^22 + 1 | 22 |
| 4293918721 | 2^32 − 2^20 + 1 | 4095·2^20 + 1 | 20 |
| 2147484161 | 2^31 + 2^9 + 1 | 4194305·2^9 + 1 | 9 |
| 2147483777 | 2^31 + 2^7 + 1 | 16777217·2^7 + 1 | 7 |
| 2147483713 | 2^31 + 2^6 + 1 | 33554433·2^6 + 1 | 6 |

**n = 64 (8 primes)**

| p | form | k·2^j + 1 | j = v₂(p−1) |
|---|---|---|---|
| 18446742974197923841 | 2^64 − 2^40 + 1 | 16777215·2^40 + 1 | 40 |
| 18446744056529682433 | 2^64 − 2^34 + 1 | 1073741823·2^34 + 1 | 34 |
| 18446744069414584321 | 2^64 − 2^32 + 1 | 4294967295·2^32 + 1 | 32 |
| 18446744073692774401 | 2^64 − 2^24 + 1 | 1099511627775·2^24 + 1 | 24 |
| 9223372036863164417 | 2^63 + 2^23 + 1 | 1099511627777·2^23 + 1 | 23 |
| 9223372036855300097 | 2^63 + 2^19 + 1 | 17592186044417·2^19 + 1 | 19 |
| 18446744073709547521 | 2^64 − 2^12 + 1 | 4503599627370495·2^12 + 1 | 12 |
| 18446744073709550593 | 2^64 − 2^10 + 1 | 18014398509481983·2^10 + 1 | 10 |

Consequences: among 31-bit primes of this form exactly four have two-adicity ≥ 24 (T(31,24) = 4: two of them are BabyBear and KoalaBear); among 64-bit primes of this form exactly three have two-adicity ≥ 32 (T(64,32) = 3: Goldilocks and 2^64 − 2^40 + 1, 2^64 − 2^34 + 1); no 64-bit prime of this form has two-adicity above 40.

---

## 12. Reproduce

```
# rows 3..400 only (75 s on 2 cores)
python3 verify_all.py certificates.json.gz - - 400
# the same, and additionally compare with the b-file and the DATA line of the OEIS entry
# (download the b-file from the OEIS entry, and save the DATA line / entry text as entry.txt; either argument can stay "-"):
#   python3 verify_all.py certificates.json.gz b-file-from-OEIS.txt entry.txt 400
python3 make_bfile.py certificates.json.gz b_rows3to400.txt   # regenerate the b-file (n = 3..79403) and the DATA line from the proved triangle
# rows 3..902 (about 31 minutes wall-clock on 2 cores, 61 minutes CPU; standard library only)
python3 verify_all.py certificates.json.gz - - 902 \
    certificates_401_500.json.gz certificates_501_600.json.gz certificates_601_700.json.gz \
    certificates_701_800.json.gz certificates_801_900.json.gz certificates_901_902.json.gz
python3 test_verifier_rejects_tampering.py              # negative tests, format v1
python3 test_verifier_v2_rejects_tampering.py           # negative tests, format v2
python3 check_zk_fields.py                              # BabyBear / KoalaBear / Goldilocks
python3 check_famous_primes.py                          # ML-DSA, Falcon, Fermat, Adler-32, NTT primes (+ non-members)
python3 check_proth_and_oeis.py                         # Proth second proofs, A002253 cross-check
python3 wordsize_table.py                               # complete word-size lists
python3 generate_certificates.py 400                    # optional: regenerate rows 3..400 (needs cypari / PARI 2.15)
python3 generate_certificates_401_902.py 401 902        # optional: regenerate rows 401..902 (about 30 minutes)
python3 check_factorization_pari.py                     # optional: direct factorization check (needs cypari)
sha256sum -c SHA256SUMS
```

Expected last line of `verify_all.py`: `ALL CHECKS PASSED`. The log of the full run is `verify_output_902.txt`.

The OEIS entry and its b-file are **not** stored in this repository, because they are hosted (and may be updated) on OEIS; `make_bfile.py` regenerates the b-file byte for byte from the certificates (the file submitted to OEIS, 79401 lines, was checked to be identical to its output). Files: the certificate files (about 19 MB in total), `verify_all.py`, `make_bfile.py`, the two generators, the test and check scripts, the `*_output.txt` logs (`verify_output.txt`: rows 3..400; `verify_output_902.txt`: all rows 3..902; `verify_output_400_final.txt`: rows 3..400 re-run against the final entry text and b-file as submitted on 2026-11-27) and `SHA256SUMS`.

---

**License.** MIT (see `LICENSE`).

## 13. What is and is not claimed

* The entry claims counts only for rows n ≤ 400. This report proves them for all rows n ≤ 902. Nothing is claimed or certified for n > 902.
* The statements that BabyBear, KoalaBear and Goldilocks are used in zero-knowledge proof systems, that 8380417 is the ML-DSA modulus, that 12289 is the Falcon / FN-DSA modulus, that 2^224 − 2^96 + 1 is the P-224 prime, that 65537 is the default RSA public exponent (and the smallest one FIPS 186-5 admits), that 65521 is the Adler-32 modulus and that 167772161 and 2281701377 appear in NTT code are external facts documented in Section 9 with links to the sources; their mathematical content (primality, form, position in the triangle, two-adicity, roots of unity) is proved there. No usage claim is made for the other NTT primes of Section 9.1.
* No statistical or heuristic statement is made in the entry.


## 14. Source verification log

Each external statement used in Sections 9 and 13 was checked against the document itself (PDF or page text read in full for the cited passage), not from memory.

| source | statement checked | result |
|---|---|---|
| Falcon specification, §3.4.1 | binary case q = 12289; also "q = 12289 = 1 + 12 · 2048" | confirmed |
| `fn-dsa-comm` 0.3.0 `mq.rs` | `const Q: u32 = 12289;`; "g is a primitive 2048-th root of 1 modulo q" | confirmed |
| Pornin, ePrint 2019/893, §2 | "q = 12289 = 3×2^12+1" | confirmed |
| NewHope, ePrint 2015/1092 (cryptojedi PDF), §2.3 | n = 1024, q = 12289 | confirmed |
| `sp1-gpu-sys` 6.2.4 `kb31_t.cuh` | `MOD = 0x7f000001u`, comment "The prime modulus of the KoalaBear field." | confirmed (it says "KoalaBear"; the page does not say in words that SP1 as a whole uses it) |
| `p3-koala-bear` on rust-digger | crate exists; Plonky3 description | confirmed |
| Go `hash/adler32` (go1.16) | `mod = 65521`, comment "largest prime that is less than 65536." (two lines) | confirmed (earlier draft merged the two lines into one quotation; fixed) |
| Linux kernel patch quoting FIPS 186 | "e shall be an odd positive integer such that 2^16 < e < 2^256" | confirmed |
| FIPS 186-5 | §5.4(e) and A.1.1 item 1(b): odd positive e with 2^16 < e < 2^256 | confirmed |
| FIPS 186-4 | §D.2.1–D.2.5: moduli of P-192, P-224, P-256, P-384, P-521 | confirmed |
| NIST SP 800-186 | §3.2.1.2: "p: 2^224 − 2^96 + 1"; P-192 is "legacy-use only", defers to FIPS 186-4; Curve448 p = 2^448 − 2^224 − 1 | confirmed |
| SafeCurves "Fields" | row "NIST P-224: 2^224 - 2^96 + 1" | confirmed |
| FIPS 204 | §2.3 q = 2^23 − 2^13 + 1 = 8380417; §2.5 ζ = 1753 is a 512th root of unity | confirmed |
| OpenSSL EVP_PKEY-RSA | "The default value is 65537"; e may be any odd number ≥ 65537 | confirmed |
| MathWorld, 65537-gon | constructible because 65537 is a Fermat prime; Hermes ~10 years | confirmed |
| HackMD "Small fields in Plonky3" | BabyBear, KoalaBear, Goldilocks in Plonky3 | confirmed |
| NVIDIA cuPQC prime fields | KoalaBear 2130706433, BabyBear 2013265921 | confirmed |
| OEIS A002253 | exponents of 3·2^k+1 primes, complete to 3941000 per its comment | reproduced for k ≤ 900 (Section 10) |

## References

* S. Goldwasser, J. Kilian, *Almost all primes can be quickly certified*, STOC 1986.
* A. O. L. Atkin, F. Morain, *Elliptic curves and primality proving*, Math. Comp. 61 (1993), 29–68.
* J. A. Solinas, *Generalized Mersenne numbers*, CORR 99-39, University of Waterloo, 1999.
* OEIS [A401981](https://oeis.org/A401981), [A165255](https://oeis.org/A165255).
