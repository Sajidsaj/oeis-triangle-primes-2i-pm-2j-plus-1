#!/usr/bin/env python3
"""Negative tests for the compact (v2) certificate format used for rows 401..902: corrupted input must be rejected."""
import gzip, json, copy
import verify_all as V
rows = json.load(gzip.open("certificates_801_900.json.gz", "rt"))["rows"]
r = rows["850"]; ok = True
def exp(name, c):
    global ok; ok &= bool(c); print(("PASS  " if c else "FAIL  ") + name, flush=True)
bad = lambda b: V.check_row((850, b))[3] != []
base = V.check_row((850, r)); exp("genuine v2 row accepted", base[3] == [] and len(base[1]) > 0)
k = next(i for i, e in enumerate(r["e"]) if isinstance(e, dict))
j = next(i for i, e in enumerate(r["e"]) if not isinstance(e, dict))
for fld, name in ((0, "trace"), (1, "cofactor"), (2, "curve a4"), (3, "point x"), (4, "point y")):
    b = copy.deepcopy(r); b["e"][k]["s"][0][fld] += 2; exp(f"v2 chain with altered {name} rejected", bad(b))
b = copy.deepcopy(r); b["e"][k]["s"].pop(); exp("v2 truncated chain rejected", bad(b))
b = copy.deepcopy(r); b["e"][k] = 0; exp("v2 prime replaced by small-prime shortcut rejected", bad(b))
b = copy.deepcopy(r); b["e"][j] = 1; exp("v2 composite witness 1 rejected", bad(b))
b = copy.deepcopy(r); b["e"][k], b["e"][j] = b["e"][j], b["e"][k]; exp("v2 swapped prime/composite entries rejected", bad(b))
b = copy.deepcopy(r); b["e"].pop(); exp("v2 missing entry rejected", bad(b))
b = copy.deepcopy(r); b["e"].append(2); exp("v2 extra entry rejected", bad(b))
print("ALL V2 NEGATIVE TESTS PASSED" if ok else "SOME V2 NEGATIVE TESTS FAILED")
