"""check_balance.py: C, O and charge balance of every row of mechanism.csv, unknown species, and table files present."""
import csv, os, re, collections
H = os.path.dirname(os.path.abspath(__file__))
SP = {r["name"]: r for r in csv.DictReader(open(H + "/species.csv"))}
def comp(s):
    d = collections.Counter({"q": int(SP[s]["charge"])})
    for t in SP[s]["composition"].split():
        e, n = t.split(":"); d[e] += int(n)
    return d
bad = 0; used = set(); missing_tab = 0
for r in csv.DictReader(open(H + "/mechanism.csv")):
    l, rr = r["reaction"].split(" -> ")
    L = [t.strip() for t in l.split(" + ")]; R = [t.strip() for t in rr.split(" + ")]
    unk = [t for t in L + R if t not in SP and t != "M"]
    if unk: print("UNKNOWN", r["id"], unk); bad += 1; continue
    used |= {t for t in L + R if t != "M"}
    a, b = collections.Counter(), collections.Counter()
    for t in L:
        if t != "M": a.update(comp(t))
    for t in R:
        if t != "M": b.update(comp(t))
    if any(a[k] != b[k] for k in set(a) | set(b)): print("UNBALANCED", r["id"], r["reaction"], dict(a), dict(b)); bad += 1
    if r["status"] != "M" and not (r["table"] or r["A_SI"]): print("NO RATE", r["id"]); bad += 1
    if r["table"] and not os.path.exists(H + "/" + r["table"]): print("NO FILE", r["id"], r["table"]); missing_tab += 1
print("rows with problems: %d; missing table files: %d; species used %d of %d in species.csv" % (bad, missing_tab, len(used), len(SP)))
print("species in species.csv not used:", sorted(set(SP) - used))
