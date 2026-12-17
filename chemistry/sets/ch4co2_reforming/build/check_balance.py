"""Element and charge balance of every row of a mechanism CSV, with compositions read from species.csv.

Usage:  python3 check_balance.py [mechanism_core.csv mechanism_full.csv ...]
"""
import csv, os, sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
comp = {}
for r in csv.DictReader(open(os.path.join(HERE, "species.csv"))):
    el = Counter()
    for tok in r["composition"].split():
        e, n = tok.split(":")
        el[e] += int(n)
    comp[r["name"]] = (el, int(r["charge"]))

files = sys.argv[1:] or ["mechanism_core.csv", "mechanism_full.csv"]
total_bad = 0
for fn in files:
    bad, used, unknown = 0, set(), set()
    for r in csv.DictReader(open(os.path.join(HERE, fn))):
        sides = []
        for part in r["reaction"].split(" -> "):
            el, q = Counter(), 0
            for s in part.split(" + "):
                s = s.strip()
                if s == "M":
                    continue
                used.add(s)
                if s not in comp:
                    unknown.add(s)
                    continue
                el.update(comp[s][0])
                q += comp[s][1]
            sides.append((+el, q))
        if sides[0] != sides[1]:
            bad += 1
            print("UNBALANCED %s %s: %s vs %s" % (fn, r["id"], dict(sides[0][0]), dict(sides[1][0])), r["reaction"])
    total_bad += bad
    print("%s: bad %d, unknown species %s, %d species used: %s" % (fn, bad, sorted(unknown), len(used), " ".join(sorted(used))))
sys.exit(1 if total_bad else 0)
