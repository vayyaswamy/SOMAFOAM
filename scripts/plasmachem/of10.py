"""Write a chemistry set into an OpenFOAM-10 plasma case (plasmaFoam_HB_log and the other OpenFOAM-10 plasma solvers that
read constant/chemistryProperties and constant/physicalProperties).

    from plasmachem import load, of10
    of10.write("hbCase", load("co2_splitting", "novib"), p=101325, Tg=300)

The case must already have constant/physicalProperties with the n_e block and 0/ fields of n_e and of one positive and
one negative ion (n_<name>), which are the templates of the new ion fields.  Written:
  constant/chemistryProperties   background { <gas> { density N_g; } } and every reaction of the set
  constant/rates/<id>            electron tables (mean energy [eV], k), ion rates against E/N [Td] at Ti(E/N)
  constant/rates/electrons       electron transport (mean energy [eV], muN, DN) from boltzmann/electrons.dat
  constant/rates/ion_<name>      ion transport (E/N [Td], muN, DN) with constant muN and D from the Einstein relation at Ti
  constant/physicalProperties    P and the species blocks
  0/n_<name>                     fields of the new species (ions from the templates, neutrals with zeroGradient walls)
  constant/gasHeatingRates       (gas_heating=True) Tg laws of the rates and heat of every reaction [eV per event]

Field names: n_e for electrons, the bare name for a background gas, n_<name> otherwise.  Background gases stay in the
reactions as fixed densities; M is written as the background gas when there is one, and as one reaction per background
gas (same k) when there are several.  Rate forms:
  table, loss       lookupTable against the mean energy, energyLoss [eV]
  Te                arrhenius A n Ea with Te in eV (A = A_SI (TEV/300)^b, Ea = C/TEV), the Tg factor at Tg
  Tion              lookupTable against E/N at Ti = Tg + c (E/N)^2 (c from set.json ion_temperature)
  Tg, vib_table     constant k at Tg (T_max applied)
"""
import math, os, re

import numpy as np

from .db import AMU, ATM, KB, QE, TEV


def fld(cs, s):
    return "n_e" if s == "electron" else s if s in cs.background else "n_" + s


def _save(path, x, k):
    x = np.asarray(x, float); k = np.asarray(k, float); o = np.argsort(x, kind="stable"); x, k = x[o], k[o]
    keep = np.r_[True, np.diff(x) > 1e-12*np.maximum(abs(x[1:]), 1e-30)]
    np.savetxt(path, np.c_[x[keep], k[keep]], fmt="%.8e")


def _expand_M(cs, x, fr):
    """[(reactants, products, factor)] with M replaced by each background gas."""
    if "M" not in x.reactants:
        return [(x.reactants, x.products, 1.0)]
    gases = [g for g in cs.background if fr.get(g, 0) > 0]
    if len(gases) == 1:
        g = gases[0]; return [([g if s == "M" else s for s in x.reactants], [g if s == "M" else s for s in x.products], 1.0)]
    return [([g if s == "M" else s for s in x.reactants], [g if s == "M" else s for s in x.products], 1.0) for g in gases]


def _side(cs, terms):
    out = []
    for t in dict.fromkeys(terms):
        m = terms.count(t); out.append(("%d" % m if m > 1 else "") + fld(cs, t))
    return " + ".join(out)


def write(case, cs, p=ATM, Tg=None, fractions=None, init=None, n0=1e10, ion0=1e10, gas_heating=False, EN_max=3000.0, nEN=1201):
    Tg = Tg or cs.meta.get("Tg", 300.0)
    c = lambda *a: os.path.join(case, *a)
    N = p/(KB*Tg); fr = cs.fractions(fractions)
    init = dict({k_: v*N for k_, v in cs.meta.get("initial_fractions", {}).items()}, **(init or {})); os.makedirs(c("constant", "rates"), exist_ok=True)
    td = np.linspace(0, EN_max, nEN); Ti = cs.ion_temperature(td, Tg)
    R, ghl, heat, notes, used = [], [], [], [], set()
    for x in cs.reactions:
        if x.kind == "wall":
            notes.append("%s skipped: wall reaction" % x.id); continue
        if x.kind in ("native", "elastic"):
            notes.append("WARNING %s skipped: %s has no OpenFOAM-10 form (%s)" % (x.id, x.type, x.equation)); continue
        for j, (rr, pp, f) in enumerate(_expand_M(cs, x, fr)):
            rid = x.id if j == 0 else "%s_%d" % (x.id, j)
            used.update(rr + pp)
            head = '%s { reaction "%s -> %s"; ' % (rid, _side(cs, rr), _side(cs, pp))
            el = x.energy_loss
            scale = f
            if x.third_body == "M" and "M" not in x.reactants and len(x.reactants) >= 2 and x.kind != "table":
                scale *= N                        # rate given per unit M without M in the equation
            if x.third_body.startswith("M folded in") and abs(p - ATM) > 1e-6*ATM:
                scale *= p/ATM
            if x.kind in ("table", "loss"):
                d = cs.rate_table(x); _save(c("constant", "rates", rid), d[:, 1], d[:, 2]*scale)
                R.append(head + 'rate lookupTable; file "rates/%s";%s }' % (rid, " energyLoss %.6g;" % el if el != 0 else ""))
            elif x.kind == "Te":
                A = x.A*scale*(TEV/300.0)**x.b*(Tg/300.0)**x.b_Tg*math.exp(-x.C_Tg/Tg)
                R.append(head + "rate arrhenius; A %.6e; n %g; Ea %.6g;%s }" % (A, x.b, x.C/TEV, " energyLoss %.6g;" % el if el else ""))
                if gas_heating and (x.b_Tg or x.C_Tg): ghl.append("    %s { type gas; b %g; C %g; }" % (rid, x.b_Tg, x.C_Tg))
            elif x.kind == "Tion":
                T_ = np.minimum(Ti, x.T_max) if x.T_max else Ti
                _save(c("constant", "rates", rid), td, x.A*scale*(T_/300.0)**x.b*np.exp(-x.C/T_))
                R.append(head + 'rate lookupTable; file "rates/%s"; variable reducedField; }' % rid)
                if gas_heating and (x.b or x.C): ghl.append("    %s { type ion; b %g; C %g; }" % (rid, x.b, x.C))
            elif x.kind == "vib_table":
                d = cs.rate_table(x); k = math.exp(np.interp(Tg, d[:, 0], np.log(np.maximum(d[:, 1], 1e-300))))
                R.append(head + "rate constant; k %.6e; }" % (k*scale))
                if gas_heating:
                    ghl.append("    %s { type table; T (%s); k (%s); }" % (rid, " ".join("%g" % v for v in d[:, 0]), " ".join("%.4e" % v for v in d[:, 1])))
            else:
                T_ = min(Tg, x.T_max) if x.T_max else Tg
                R.append(head + "rate constant; k %.6e; }" % (x.A*scale*(T_/300.0)**x.b*math.exp(-x.C/T_)))
                if gas_heating and (x.b or x.C): ghl.append("    %s { type gas; b %g; C %g; }" % (rid, x.b, x.C))
            if x.heat: heat.append("    %s %.6g;" % (rid, x.heat))
    used.discard("M")
    species = [s.name for s in cs.ordered() if s.name in used and s.name not in cs.background]
    bgs = [g for g in cs.background if fr.get(g, 0) > 0 or g in used]
    omitted = "".join("// omitted %s: %s\n" % o for o in cs.omitted) + "".join("// %s\n" % n_ for n_ in notes)
    open(c("constant", "chemistryProperties"), "w").write(
        "FoamFile { format ascii; class dictionary; object chemistryProperties; }\n"
        "// plasmachem: set %s, variant %s, p %g Pa, Tg %g K, gas %s\n%s"
        "background { %s }\nreactions\n{\n%s\n}\n" % (
            cs.name, cs.variant, p, Tg, " ".join("%s %.4g" % kv for kv in fr.items()), omitted,
            " ".join("%s { density %.6e; }" % (g, fr.get(g, 0)*N) for g in bgs), "\n".join(R)))
    # ---- transport
    if cs.boltzmann:
        e = cs.electrons(); np.savetxt(c("constant", "rates", "electrons"), np.c_[e[:, 1], e[:, 2], e[:, 3]], fmt="%.8e")
    pp_ = c("constant", "physicalProperties"); q = open(pp_).read()
    q = re.sub(r"P P \[1 -1 -2 0 0 0 0\] [0-9.eE+-]+;", "P P [1 -1 -2 0 0 0 0] %g;" % p, q)
    ele = re.search(r"\n(n_e \{[^\n]*\})", q).group(1); sb = [ele]
    mud, Dd = cs.mu_density(), cs.meta.get("D_density", ATM/(KB*300.0))
    for s in species:
        if s == "electron": continue
        sp = cs.species[s]; m = sp.mass*AMU
        if sp.charge:
            mg = cs.meta.get("ion_temperature", {}).get("gas_mass_amu")
            if sp.mobility_table:
                t = np.loadtxt(os.path.join(cs.dir, sp.mobility_table)); muN = np.interp(td, t[:, 0], t[:, 1])
            else:
                muN = sp.mu*mud + 0*td
            Tis = Tg + mg*AMU*(muN*td*1e-21)**2/(3*KB) if mg else Ti     # Wannier with the ion's own mobility
            np.savetxt(c("constant", "rates", "ion_" + s), np.c_[td, muN, muN*KB*Tis/QE], fmt="%.8e")
            sb.append('%s { chargeNumber %d; transportTable "rates/ion_%s"; transportVariable reducedField; thermalVelocity temperature; T T_gas; mass %.6e; }'
                      % (fld(cs, s), sp.charge, s, m))
        else:
            sb.append("%s { chargeNumber 0; diffusivity %.4g; thermalVelocity temperature; T T_gas; mass %.6e; }" % (fld(cs, s), sp.D*Dd/N, m))
    q = re.sub(r"\nspecies\s*\{.*?\n\}", "\nspecies\n{\n" + "\n".join(sb) + "\n}", q, count=1, flags=re.S)
    open(pp_, "w").write(q)
    # ---- 0/ fields
    z = c("0"); tp = tn = None
    for f in sorted(os.listdir(z)):          # templates: ion fields named by the convention <name>p / <name>m
        if not f.startswith("n_") or f in ("n_e", "n_ee"): continue
        sp = cs.species.get(f[2:]); ch = sp.charge if sp else (1 if f.endswith("p") else -1 if f.endswith("m") else 0)
        if ch > 0 and tp is None: tp = open(os.path.join(z, f)).read()
        if ch < 0 and tn is None: tn = open(os.path.join(z, f)).read()
    made = []
    for s in species:
        if s == "electron": continue
        f = os.path.join(z, fld(cs, s)); ch = cs.species[s].charge
        if os.path.exists(f) and s not in init: continue
        if ch:
            t = tp if ch > 0 else tn
            if t is None: raise ValueError("no template ion field in 0/ for %s" % s)
            t = re.sub(r"object\s+n_\w+;", "object %s;" % fld(cs, s), t)
            t = re.sub(r"internalField.*?\n(?=boundaryField)", "internalField uniform %g;\n" % init.get(s, ion0), t, flags=re.S)
        else:
            bf = re.search(r"boundaryField\s*\{(.*)\}", tp or open(os.path.join(z, "n_e")).read(), re.S).group(1)
            pats = re.findall(r"(\w+)\s*\{\s*type\s+(\w+)", bf)
            t = ("FoamFile { format ascii; class volScalarField; object %s; }\ndimensions [0 -3 0 0 0 0 0];\ninternalField uniform %g;\n"
                 "boundaryField { %s }\n" % (fld(cs, s), init.get(s, n0), " ".join("%s { type %s; }" % (pa, "empty" if ty == "empty" else "zeroGradient") for pa, ty in pats)))
        open(f, "w").write(t); made.append(fld(cs, s))
    # fields of species that are no longer in the chemistry, and the secondary-emission ion lists of n_e and n_ee
    for f in sorted(os.listdir(z)):
        if f.startswith("n_") and f not in ("n_e", "n_ee") and f[2:] not in species and f not in cs.background:
            os.remove(os.path.join(z, f)); notes.append("removed 0/%s" % f)
    pos = [fld(cs, s) for s in species if cs.species[s].charge > 0]
    for f in ("n_e", "n_ee"):
        p_ = os.path.join(z, f)
        if not os.path.exists(p_): continue
        def _ions(mm):
            old_ = dict(re.findall(r"(\w+)\s+([0-9.eE+-]+);", mm.group(1)))
            c0 = next(iter(old_.values()), "0")
            return "ions { %s }" % " ".join("%s %s;" % (x, old_.get(x, c0)) for x in pos)
        t = re.sub(r"ions\s*\{([^{}]*)\}", _ions, open(p_).read()); open(p_, "w").write(t)
    if gas_heating:
        c_ = cs.meta.get("ion_temperature", {}).get("coeff_K_per_Td2", 0.0)
        open(c("constant", "gasHeatingRates"), "w").write(
            "FoamFile { format ascii; class dictionary; object gasHeatingRates; }\n// plasmachem %s/%s: %d Tg laws, heat of %d reactions [eV per event]\n"
            "Tref 300;\nionTemperatureCoeff %.6g;\nrates\n{\n%s\n}\nheat\n{\n%s\n}\n" % (cs.name, cs.variant, len(ghl), len(heat), c_, "\n".join(ghl), "\n".join(heat)))
    for n_ in notes:
        if n_.startswith("WARNING"): print(n_)
    msg = "plasmachem %s/%s (OpenFOAM-10): %d species, %d reactions, p %g Pa, Tg %g K; new fields %s" % (
        cs.name, cs.variant, len(species), len(R), p, Tg, " ".join(made))
    open(c("CASE_INFO"), "a").write(msg + "\n")
    return species, R


def lifetimes(cs, p=ATM, Tg=None, fractions=None):
    """Lifetime [s] of each neutral against the background gases alone at Tg (an upper bound; used to choose the
    mean-only species of the harmonic-balance neutral stage)."""
    Tg = Tg or cs.meta.get("Tg", 300.0); N = p/(KB*Tg); fr = cs.fractions(fractions); loss = {}
    for x in cs.reactions:
        if x.kind not in ("Tg", "vib_table") or x.use: continue
        lt = x.reactants; tr = [s for s in lt if s not in cs.background and s != "M"]
        if len(tr) != 1 or cs.species[tr[0]].charge: continue
        if x.products.count(tr[0]) >= lt.count(tr[0]): continue
        if x.kind == "vib_table":
            d = cs.rate_table(x); k = math.exp(np.interp(Tg, d[:, 0], np.log(np.maximum(d[:, 1], 1e-300))))
        else:
            k = x.A*(Tg/300.0)**x.b*math.exp(-x.C/Tg)
        dens = 1.0
        for s in lt:
            if s == "M": dens *= N
            elif s in cs.background: dens *= fr.get(s, 0)*N
        loss[tr[0]] = loss.get(tr[0], 0) + k*dens
    return {s.name: (1/loss[s.name] if loss.get(s.name, 0) > 0 else float("inf"))
            for s in cs.ordered(solved_only=True) if s.charge == 0}
