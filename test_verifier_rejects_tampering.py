#!/usr/bin/env python3
"""Negative tests: the verifier must REJECT corrupted certificates / data."""
import gzip, json, copy, random
import verify_all as V

certs = json.load(gzip.open("certificates.json.gz", "rt"))
random.seed(1)
ok = True
def expect(name, cond):
    global ok; ok &= bool(cond); print(("PASS  " if cond else "FAIL  ") + name)

# pick some large primes with real ECPP chains
rows = [n for n in (80, 150, 250, 399)]
for n in rows:
    r = certs[str(n)]
    key = next(k for k, c in r["p"].items() if c != 0)
    i, j, s = map(int, key.split(",")); q = 2**i + s * 2**j + 1
    c = r["p"][key]
    expect(f"n={n}: genuine certificate accepted", V.check_ecpp(q, c))
    for field, name in ((1, "trace t"), (2, "cofactor s"), (3, "curve a4")):
        bad = copy.deepcopy(c); bad[0][field] += 2
        expect(f"n={n}: certificate with altered {name} rejected", not V.check_ecpp(q, bad))
    bad = copy.deepcopy(c); bad[0][4][0] += 1
    expect(f"n={n}: certificate with altered point rejected", not V.check_ecpp(q, bad))
    bad = copy.deepcopy(c); bad.pop()
    expect(f"n={n}: truncated chain rejected", not V.check_ecpp(q, bad))
    expect(f"n={n}: certificate used for a different number rejected", not V.check_ecpp(q + 2, c) and not V.check_ecpp(q - 2, c))
    expect(f"n={n}: '0' (small-prime shortcut) rejected for a >64-bit number", not V.check_ecpp(q, 0))
# a composite number must never be certified, even with a real chain of a neighbouring prime
n = 120; r = certs[str(n)]
key, c = next((k, c) for k, c in r["p"].items() if c != 0)
i, j, s = map(int, key.split(",")); q = 2**i + s * 2**j + 1
comp = q * 3
expect("composite 3q rejected with genuine chain of q", not V.check_ecpp(comp, c))
# composite witness tampering
bad = copy.deepcopy(certs); k = next(iter(bad["50"]["c"])); bad["50"]["c"][k] = 1
expect("composite witness b=1 rejected", V.check_row((50, bad["50"]))[3] != [])
# a prime wrongly filed as composite (witness must fail the Fermat test)
bad = copy.deepcopy(certs["50"]); k = next(iter(bad["p"])); bad["c"][k] = 2; bad["p"].pop(k)
expect("prime filed as composite (witness 2) rejected", V.check_row((50, bad))[3] != [])
# missing certificate
bad = copy.deepcopy(certs["60"]); bad["p"].pop(next(iter(bad["p"])))
expect("missing certificate detected", V.check_row((60, bad))[3] != [])
# row-level: a composite filed as prime with a certificate of another prime
bad = copy.deepcopy(certs["70"]); kc = next(iter(bad["c"])); kp = next(iter(bad["p"]))
bad["p"][kc] = bad["p"][kp]; bad["c"].pop(kc)
expect("composite filed as prime rejected", V.check_row((70, bad))[3] != [])
print("ALL NEGATIVE TESTS PASSED" if ok else "SOME NEGATIVE TESTS FAILED")
