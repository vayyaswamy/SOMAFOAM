"""Element and charge balance of every row of mechanism.csv, with composition read from species.csv.

Usage: python check_balance.py mechanism.csv species.csv
'M' (generic third body) is element-free and neutral. Also reports species used in reactions that are
missing from species.csv and species listed but never used.
"""
import csv, sys
from collections import Counter

comp = {}
for r in csv.DictReader(open(sys.argv[2])):
    el = Counter({k: int(v) for k, v in (x.split(":") for x in r["composition"].split())}) if r["composition"] else Counter()
    comp[r["name"]] = (el, int(r["charge"]))
comp["M"] = (Counter(), 0)


def tally(side):
    el = Counter(); q = 0
    for s in side.split(" + "):
        d, c = comp[s.strip()]
        el.update(d); q += c
    return +el, q


bad = 0; used = set(); missing = set(); n = 0
for r in csv.DictReader(open(sys.argv[1])):
    n += 1
    lhs, rhs = r["reaction"].split(" -> ")
    names = [s.strip() for s in (lhs + " + " + rhs).split(" + ")]
    used.update(names)
    miss = [s for s in names if s not in comp]
    if miss:
        missing.update(miss); bad += 1; print("UNKNOWN SPECIES", r["id"], r["reaction"], miss); continue
    a, b = tally(lhs), tally(rhs)
    if a != b:
        bad += 1; print("UNBALANCED", r["id"], r["reaction"], dict(a[0]), a[1], dict(b[0]), b[1])
print("rows checked:", n, " unbalanced or unknown:", bad)
print("species used (%d):" % len(used - {"M"}), " ".join(sorted(used - {"M"})))
print("listed but unused:", sorted(set(comp) - used - {"M"}))
