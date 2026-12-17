"""Consistency checks of a chemistry set: charge and element balance of every reaction, species defined, tables present,
duplicate ids, and rate values at reference conditions that look out of range."""
import os
from collections import Counter

from .db import load


def balance(cs, x):
    """Charge and element differences (products - reactants) of a reaction; M and wall are left out."""
    def tot(side):
        q, el = 0, Counter()
        for s in side:
            if s in ("M", "wall"): continue
            sp = cs.species[s]; q += sp.charge
            for a, n in sp.composition.items(): el[a] += n
        return q, el
    q0, e0 = tot(x.reactants); q1, e1 = tot(x.products)
    de = {a: e1[a] - e0[a] for a in set(e0) | set(e1) if e1[a] != e0[a]}
    return q1 - q0, de


def check(name, variant=None, options=(), verbose=True):
    cs = load(name, variant, options); problems, warnings = [], []
    ids = Counter(x.id for x in cs.reactions)
    problems += ["duplicate id %s" % i for i, n in ids.items() if n > 1]
    for x in cs.reactions:
        miss = [s for s in x.reactants + x.products if s not in cs.species and s not in ("M", "wall")]
        if miss:
            problems.append("%s: species not in species.csv: %s" % (x.id, " ".join(miss))); continue
        if x.kind == "wall": continue
        dq, de = balance(cs, x)
        if dq or (de and not cs.meta.get("unbalanced_by_design")):
            problems.append("%s: %s  charge %+d elements %s" % (x.id, x.equation, dq, de))
        elif de:
            warnings.append("%s: elements %s (unbalanced by design: %s)" % (x.id, de, cs.meta["unbalanced_by_design"]))
        if x.kind in ("table", "loss", "elastic", "vib_table"):
            if not os.path.exists(cs.table_path(x)) if cs.boltzmann or x.kind == "vib_table" else True:
                warnings.append("%s: no table (%s)" % (x.id, cs.table_path(x) if cs.boltzmann or x.kind == "vib_table" else "no Boltzmann tables"))
        elif x.A <= 0 and x.kind not in ("wall", "native"):
            problems.append("%s: A_SI is %g" % (x.id, x.A))
        if "M" in x.reactants and "M" not in x.products:
            problems.append("%s: M only on the left" % x.id)
    if verbose:
        print("%r" % cs)
        print("  status: %s" % cs.meta.get("status", ""))
        for i, w in cs.omitted: print("  omitted %s: %s" % (i, w))
        for p in problems: print("  PROBLEM", p)
        nt = sum(1 for w in warnings if "no table" in w)
        if nt: print("  %d rows without a table, e.g. %s" % (nt, warnings[0]))
        nd = sum(1 for w in warnings if "by design" in w)
        if nd: print("  %d rows unbalanced in elements by design (%s)" % (nd, cs.meta["unbalanced_by_design"]))
        if not problems and not nd: print("  balance: every reaction conserves charge and elements")
    return problems, warnings
