#!/usr/bin/env python
"""Compare a SnapFISH-M run of the example data with the expected output.

Usage: python example/check_example.py <output prefix> <expected prefix>
"""
import sys

import pandas as pd

out, exp = sys.argv[1], sys.argv[2]
ok = True
for name in ("candidates", "summits"):
    new = pd.read_csv(f"{out}.{name}.txt", sep="\t")
    ref = pd.read_csv(f"{exp}.{name}.txt", sep="\t")
    same = set(zip(new.a, new.b, new.c)) == set(zip(ref.a, ref.b, ref.c))
    ok &= same
    print(f"{name}: {len(new)} (expected {len(ref)}) -> {'identical' if same else 'DIFFERENT'}")

# for information: the three-way contact at the HoxA locus reported by Hafner et al. 2023 (segments 23, 46 and 57)
cand = pd.read_csv(f"{out}.candidates.txt", sep="\t")
known = cand[(cand.a == 23) & (cand.b == 46) & (cand.c == 57)]
if len(known):
    r = known.iloc[0]
    summits = cand[cand.is_summit]
    d = (summits[["a", "b", "c"]] - [23, 46, 57]).abs().max(axis=1)
    s = summits.loc[d.idxmin()]
    print(f"known HoxA contact 23-46-57: candidate, FDR = {r.FDR:.2g}; nearest summit {s.a}-{s.b}-{s.c} ({d.min()} segment away)")
else:
    print("known HoxA contact 23-46-57: not a candidate")
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
