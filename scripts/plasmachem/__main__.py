"""python3 -m plasmachem COMMAND ...   (run from SOMAFOAM/scripts, or with SOMAFOAM/scripts on PYTHONPATH)

  list                                     every set with its variants and status
  info SET [--variant V] [--options NH]    species, reactions by type, omitted rows, tables
  check [SET ...]                          charge and element balance, species, tables (all sets if none given)
  somafoam CASE SET [--variant V] [--p 1atm] [--Tg 300] [--gas N2=0.79,O2=0.21] [--init O3=1e18,...] [--fold-all]
                                           write the chemistry into a SOMAFOAM case
  of10 CASE SET [--variant V] [--p 1atm] [--Tg 300] [--gas ...] [--init ...] [--gas-heating]
                                           write the chemistry into an OpenFOAM-10 plasma (HB) case
  import-somafoam CASE NAME [--title T] [--gas Ar=1] [--p 100Torr] [--Tg 300] [--compositions "Arm=Ar:1;..."]
                                           make a set from the chemistry of an existing SOMAFOAM case
  tables SET --gas O2=0.9,N2=0.1 [--tag boltzmann/NAME] [--Tg 300] [--no-growth]
                                           Boltzmann tables from the set's LXCat files (two-term solver)
Pressures take units: Pa, kPa, Torr, mbar, bar, atm (default Pa).
"""
import argparse, sys
from collections import Counter

from . import check as chk, db, of10, somafoam

UNITS = {"pa": 1.0, "kpa": 1e3, "torr": 133.322368, "mbar": 100.0, "bar": 1e5, "atm": 101325.0}


def pressure(s):
    s = s.strip().lower()
    for u in sorted(UNITS, key=len, reverse=True):
        if s.endswith(u): return float(s[:-len(u)] or 1)*UNITS[u]
    return float(s)


def kv(s):
    return {k.strip(): float(v) for k, v in (x.split("=") for x in s.split(",") if x)} if s else {}


def main(argv=None):
    ap = argparse.ArgumentParser(prog="plasmachem", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list")
    i = sub.add_parser("info"); i.add_argument("set"); i.add_argument("--variant"); i.add_argument("--options", default="")
    c = sub.add_parser("check"); c.add_argument("sets", nargs="*")
    for name in ("somafoam", "of10"):
        w = sub.add_parser(name); w.add_argument("case"); w.add_argument("set"); w.add_argument("--variant")
        w.add_argument("--options", default=""); w.add_argument("--p", default="101325"); w.add_argument("--Tg", type=float)
        w.add_argument("--gas", default=""); w.add_argument("--init", default="")
        if name == "somafoam": w.add_argument("--fold-all", action="store_true")
        else: w.add_argument("--gas-heating", action="store_true")
    im = sub.add_parser("import-somafoam"); im.add_argument("case"); im.add_argument("name"); im.add_argument("--title", default="")
    im.add_argument("--description", default=""); im.add_argument("--gas", default=""); im.add_argument("--p", default="101325")
    im.add_argument("--Tg", type=float, default=300.0); im.add_argument("--compositions", default="", help="NAME=El:n El:n;NAME2=...")
    im.add_argument("--provenance", default="")
    t = sub.add_parser("tables"); t.add_argument("set"); t.add_argument("--gas", required=True); t.add_argument("--tag")
    t.add_argument("--Tg", type=float, default=300.0); t.add_argument("--no-growth", action="store_true")
    t.add_argument("--keep-default", action="store_true")
    a = ap.parse_args(argv)
    if a.cmd == "list":
        for n, title, status, var in db.list_sets():
            print("%-18s %-14s %s\n%-18s %s" % (n, ",".join(var), title, "", status))
    elif a.cmd == "info":
        cs = db.load(a.set, a.variant, [o for o in a.options.split(",") if o]); print(repr(cs))
        print("  " + cs.meta.get("description", ""))
        print("  species:", " ".join(s.name + ("(bg)" if s.name in cs.background else "") for s in cs.ordered()))
        print("  reactions by type:", dict(Counter(x.type for x in cs.reactions)))
        print("  Boltzmann tables:", cs.boltzmann or "none"); print("  status:", cs.meta.get("status", ""))
        for o in cs.omitted: print("  omitted %s: %s" % o)
    elif a.cmd == "check":
        bad = 0
        for n, _, _, var in db.list_sets():
            if a.sets and n not in a.sets: continue
            for v in var:
                p, _ = chk.check(n, v); bad += len(p)
        sys.exit(1 if bad else 0)
    elif a.cmd in ("somafoam", "of10"):
        cs = db.load(a.set, a.variant, [o for o in a.options.split(",") if o])
        kw = dict(p=pressure(a.p), Tg=a.Tg, fractions=kv(a.gas) or None, init=kv(a.init))
        if a.cmd == "somafoam":
            sp, R = somafoam.write(a.case, cs, fold_all=a.fold_all, **kw)
        else:
            sp, R = of10.write(a.case, cs, gas_heating=a.gas_heating, **kw)
        print("%s: %s/%s, %d species, %d reactions" % (a.case, cs.name, cs.variant, len(sp), len(R)))
    elif a.cmd == "import-somafoam":
        from . import importer
        comp = dict(x.split("=", 1) for x in a.compositions.split(";") if x)
        print(importer.from_somafoam(a.case, a.name, a.title, kv(a.gas) or None, comp, a.description, provenance=a.provenance,
                                     p_case=pressure(a.p), Tg_case=a.Tg))
    elif a.cmd == "tables":
        from . import tables
        tables.build(a.set, kv(a.gas), a.tag, a.Tg, not a.no_growth, keep_default=a.keep_default)


if __name__ == "__main__":
    main()
