"""Element and charge balance for the ammonia-synthesis mechanism files.

usage: python check_balance.py species.csv mechanism_core.csv [mechanism_full.csv surface_mechanism.csv ...]
Composition and charge are read from species.csv, so the check also fails if a reaction uses a
species that species.csv does not define. 'M' is a generic third body and is ignored.
"""
import csv, sys

comp = {}
for r in csv.DictReader(open(sys.argv[1])):
    el = {}
    for tok in r["composition"].split():
        e, n = tok.split(":"); el[e] = int(n)
    comp[r["name"]] = (el, int(r["charge"]))
comp["M"] = ({}, 0)


def tally(side):
    el, q = {}, 0
    for s in side.split(" + "):
        s = s.strip()
        if s not in comp:
            raise KeyError(s)
        d, c = comp[s]; q += c
        for k, v in d.items():
            el[k] = el.get(k, 0) + v
    return el, q


total_bad = 0
used_by_file = {}
for fn in sys.argv[2:]:
    bad = 0; used = set(); n = 0
    for r in csv.DictReader(open(fn)):
        n += 1
        l, rr = r["reaction"].split(" -> ")
        for s in (l + " + " + rr).split(" + "):
            used.add(s.strip())
        try:
            a, b = tally(l), tally(rr)
        except KeyError as e:
            bad += 1; print("UNKNOWN SPECIES", fn, r["id"], e); continue
        if a != b:
            bad += 1; print("UNBALANCED", fn, r["id"], r["reaction"], a, b)
    used -= {"M"}
    used_by_file[fn] = used
    total_bad += bad
    print("%s: %d rows, %d unbalanced or unknown, %d species used" % (fn, n, bad, len(used)))
    print("   ", " ".join(sorted(used)))
print("TOTAL unbalanced/unknown rows:", total_bad)
files = list(used_by_file)
core = [f for f in files if "core" in f]; full = [f for f in files if "full" in f]
if core and full:
    extra = used_by_file[core[0]] - used_by_file[full[0]]
    print("core species missing from full set:", sorted(extra) if extra else "none")
    print("species only in full set:", " ".join(sorted(used_by_file[full[0]] - used_by_file[core[0]])))
defined = set(comp) - {"M"}
allused = set().union(*used_by_file.values())
print("species defined in species.csv but used in no file:", sorted(defined - allused) or "none")
