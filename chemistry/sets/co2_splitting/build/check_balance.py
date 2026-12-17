"""check_balance.py: element and charge balance of every row of mechanism_vib.csv and mechanism_novib.csv against species.csv."""
import csv, re, collections
sp = {r["name"]: r for r in csv.DictReader(open("species.csv"))}
def comp(s):
    c = collections.Counter({k: int(v) for k, v in (x.split(":") for x in sp[s]["composition"].split())})
    c["q"] = int(sp[s]["charge"]); return c
for f in ("mechanism_vib.csv", "mechanism_novib.csv"):
    bad, unk, used = [], set(), set()
    for r in csv.DictReader(open(f)):
        L, R = r["reaction"].split(" -> ")
        tot = collections.Counter()
        for side, sg in ((L, -1), (R, 1)):
            for t in side.split(" + "):
                t = t.strip()
                if t == "M": continue
                if t not in sp: unk.add(t); continue
                used.add(t)
                for k, v in comp(t).items(): tot[k] += sg*v
        if any(v != 0 for v in tot.values()): bad.append((r["id"], r["reaction"], dict(tot)))
    print("%s: bad %d %s, unknown %s, %d species used" % (f, len(bad), bad[:5], sorted(unk), len(used)))
