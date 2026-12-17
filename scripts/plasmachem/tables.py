"""Boltzmann tables of a set from its LXCat cross sections with the two-term solver boltz2t.py (Hagelaar and Pitchford 2005).

    python3 -m plasmachem tables o2n2_ozone --gas O2=0.9,N2=0.1 [--tag O2_90] [--growth] [--Tg 300]

Reads set.json boltzmann.build: lxcat (files with the gases of the EEDF), trace (files of trace targets whose rates are
evaluated with the same EEDF but do not shape it) and targets (the gases).  For every electron_table row the process named
in lxcat_process is found by its PROCESS line (whitespace ignored) in those files; 'loss' rows of a background gas get the
sum of k dE over every excitation of that gas, and every partial ionization, that no other row uses (eV m3/s, energy loss
1 eV).  Writes boltzmann/<tag>/electrons.dat (E/N, mean energy, muN, DN) and boltzmann/<tag>/rates/<id>.dat
(E/N, mean energy, k), and sets boltzmann.default of set.json to the new tag unless --keep-default.
Rows whose process is in none of the files are listed and get no table.
"""
import argparse, json, os, re, sys

import numpy as np

from . import boltz2t as b
from .db import load


def norm(s):
    return re.sub(r"\s+", "", s)


def build(name, gas, tag=None, Tg=300.0, growth=True, EN=None, keep_default=False, variant=None):
    cs = load(name, variant); spec = cs.meta["boltzmann"]["build"]
    tag = tag or "boltzmann/" + "_".join("%s%g" % (g, round(100*x, 3)) for g, x in gas.items())
    out = os.path.join(cs.dir, tag); os.makedirs(out + "/rates", exist_ok=True)
    files = [os.path.join(cs.dir, f) for f in spec["lxcat"]]; trace = [os.path.join(cs.dir, f) for f in spec.get("trace", [])]
    miss = [f for f in files + trace if not os.path.exists(f)]
    if miss: raise SystemExit("missing cross-section files (see lxcat/NEEDED.md): " + " ".join(miss))
    procs = sum((b.read_lxcat(f, spec["targets"]) for f in files), [])
    tr = [p for f in trace for p in b.read_lxcat(f) if p["type"] not in ("ELASTIC", "EFFECTIVE")]
    allp = procs + tr
    EN = np.logspace(np.log10(0.3), np.log10(3000), 121) if EN is None else EN
    rows = [x for x in cs.reactions if x.kind in ("table", "loss") and x.row.get("_set") == name]
    use, explicit, missing = {}, set(), []
    for x in rows:
        if x.kind == "loss": continue
        m = [i for i, p in enumerate(allp) if norm(p["process"]) == norm(x.lxcat)]
        if len(m) != 1: missing.append((x.id, x.lxcat, len(m))); continue
        use[x.id] = m[0]; explicit.add(m[0])
    res = dict(mean=[], muN=[], DN=[]); K = {x.id: [] for x in rows}
    for e in EN:
        s = b.solve(procs, gas, e, Tg=Tg, growth=growth, share=True if growth else "loss", ncell=1000)
        for k_ in res: res[k_].append(s[k_])
        kp = {id(q["proc"]): q["k"] for q in s["rates"] if q.get("kind") != "sup"}
        u, F0 = s["u"], s["F0"]; du = u[1] - u[0]
        def k_of(i):
            p = allp[i]
            if id(p) in kp: return kp[id(p)]
            sig = np.interp(u, p["E"], p["s"], left=0, right=p["s"][-1]); return b.GAM*np.sum(u*sig*F0)*du
        for x in rows:
            if x.kind == "loss":
                g = x.reactants[1]
                js = [i for i, p in enumerate(procs) if p["target"] == g and i not in explicit and
                      (p["type"] in ("EXCITATION", "ROTATION") or (p["type"] == "IONIZATION" and any(
                          q["type"] == "IONIZATION" and q["target"] == g for j, q in enumerate(procs) if j in explicit)))]
                K[x.id].append(sum(k_of(i)*procs[i]["param"] for i in js))
            elif x.id in use:
                K[x.id].append(float(x.row.get("branching") or 1)*k_of(use[x.id]))
        print("E/N %8.3g Td  mean %7.4f eV" % (e, s["mean"]), flush=True)
    hdr = "E/N[Td] mean_energy[eV] %%s  (boltz2t two-term, %s, growth %s, Tg %g K; %s)" % (
        " ".join("%s %g" % kv for kv in gas.items()), growth, Tg, " ".join(os.path.basename(f) for f in files + trace))
    np.savetxt(out + "/electrons.dat", np.c_[EN, res["mean"], res["muN"], res["DN"]], fmt="%.10e", header=hdr % "muN[1/(V m s)] DN[1/(m s)]")
    for x in rows:
        if K[x.id]:
            np.savetxt(out + "/rates/%s.dat" % x.id, np.c_[EN, res["mean"], K[x.id]], fmt="%.10e",
                       header=hdr % ("k*dE[eV m3/s]" if x.kind == "loss" else "k[m3/s]"))
    json.dump(dict(gas=gas, Tg=Tg, growth=growth, lxcat=spec["lxcat"], trace=spec.get("trace", []), missing=missing),
              open(out + "/info.json", "w"), indent=1)
    if not keep_default:
        f = os.path.join(cs.dir, "set.json"); m = json.load(open(f)); m["boltzmann"]["default"] = tag
        json.dump(m, open(f, "w"), indent=2); open(f, "a").write("\n")
    for i, l, n in missing: print("NO TABLE %s: '%s' found %d times" % (i, l, n))
    print("wrote", out)
    return out
