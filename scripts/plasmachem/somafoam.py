"""Write a chemistry set into a SOMAFOAM case (somaFoam).

    from plasmachem import load, somafoam
    somafoam.write("case", load("air_ozone_nox"), p=101325, Tg=300)

The case must already have constant/plasmaProperties (with the electron block, energyModel and the rest of the solver
settings), constant/thermoProperties and the 0/ fields of the electron and of at least one ion and one neutral, which are
the templates of the new fields.  Written:
  constant/reactions          species list and every reaction of the set (SOMAFOAM syntax)
  constant/rate_<id>          electron-impact tables (Te [K], ln(k K^(n-1))) from boltzmann/rates/<id>.dat
  constant/mu_electron, D_electron   electron transport (Te [K], mu N or D N) from boltzmann/electrons.dat
  constant/thermoProperties   one entry per species
  constant/plasmaProperties   species blocks (ions: constant mobility, Einstein D; neutrals: constant D; background
                              gases: speciesSolution false), activeSpecies
  0/<species>                 new fields from the templates; background gases at x_g p/(kB Tg)

Unit conversion (SOMAFOAM / OpenFOAM: k = A T^b exp(-C/T), kmol units):  A = A_SI K^(n-1) 300^(-b).
Background gases are fixed: the third body M is folded in with the total density, a background third body that appears
on both sides with its own density, and background reactants are folded while more than two reactants remain (so that
every reaction is at most two-body); each folded density carries (Tg/300)^-1 at constant pressure.  The Tg factor of Te
rows (b_Tg, C_Tg) is evaluated at Tg.  vib_table rows are written as constants at Tg.  T_max cannot be imposed in
SOMAFOAM and is noted in the comment of the row.  wall rows are skipped.
"""
import datetime, math, os, re, subprocess

import numpy as np

from .db import K, KB, QE, TEV, ATM

HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
| SOMAFOAM chemistry written by scripts/plasmachem                            |
\\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    location    "constant";
    object      %s;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
"""
THERMO = "    20.79 1.188e+06\n    2.09e-05 0.7\n"


def _git(d):
    try:
        return subprocess.run(["git", "-C", d, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    except Exception:
        return ""


def _fmt(r, p):
    return " + ".join(r) + " = " + " + ".join(p)


def _blocks(txt):
    """Top-level 'name { ... }' blocks of an OpenFOAM dictionary: list of (name, start, end)."""
    out, i, n = [], 0, len(txt)
    pat = re.compile(r"(?m)^[ \t]*([A-Za-z_][\w]*)\s*\{")
    while True:
        m = pat.search(txt, i)
        if not m: break
        depth, j = 0, m.end() - 1
        while j < n:
            if txt[j] == "{": depth += 1
            elif txt[j] == "}":
                depth -= 1
                if depth == 0: break
            j += 1
        out.append((m.group(1), m.start(), j + 1)); i = j + 1
    return out


def _species_of(reactions_file):
    if not os.path.exists(reactions_file): return []
    t = open(reactions_file).read(); m = re.search(r"species\s*\((.*?)\)\s*;", t, re.S)
    return m.group(1).split() if m else []


def rate_terms(cs, x, N, Nbg, Tg, p, fold_all=False):
    """SOMAFOAM form of an Arrhenius row: (kind, reactants, products, A, b, C, notes)."""
    r, pr = list(x.reactants), list(x.products); A, b, C = x.A, x.b, x.C; tb = x.third_body; folded = []; nf = 0
    bgs = cs.background
    if x.kind == "vib_table":
        d = cs.rate_table(x); A = math.exp(np.interp(Tg, d[:, 0], np.log(np.maximum(d[:, 1], 1e-300)))); b = C = 0.0
        folded.append("k(Tg) of the table at %g K" % Tg)
    if x.kind == "Te" and (x.b_Tg or x.C_Tg):
        A *= (Tg/300.0)**x.b_Tg*math.exp(-x.C_Tg/Tg); folded.append("Tg factor at %g K" % Tg)
    if "M" in r:
        r.remove("M"); pr.remove("M"); A *= N; folded.append("M"); nf += 1
    elif tb == "M" and len(r) >= 2:
        A *= N; folded.append("M (third_body column)"); nf += 1
    if tb.startswith("M folded in"):
        nf += 1
        if abs(p - ATM) > 1e-6*ATM: A *= p/ATM; folded.append("fall-off rate scaled by p/1 atm (approximate)")
    for g in bgs:
        if tb == g and g in r and g in pr:
            r.remove(g); pr.remove(g); A *= Nbg[g]; folded.append(g); nf += 1
    while len(r) > 2:
        g = next((s for s in r if s in bgs), None)
        if g is None:
            folded.append("%d reactants kept (no background gas to fold)" % len(r)); break
        r.remove(g); A *= Nbg[g]; folded.append(g + " (reactant)"); nf += 1
        if g in pr and tb == g: pr.remove(g)
    if fold_all and x.kind != "Te":
        while len(r) > 1 and any(s in bgs for s in r):
            g = next(s for s in r if s in bgs); r.remove(g); A *= Nbg[g]; folded.append(g + " (reactant)"); nf += 1
        pr = [s for s in pr if s not in bgs] or pr[:1]
    if x.kind != "Te" and nf:
        b -= nf; folded.append("density factor (Tg/300)^-%d" % nf)
    if x.T_max: folded.append("T_max %g K not imposed" % x.T_max)
    kind = {"Te": "electronImpactInelasticArrheniusReaction", "Tion": "ionIrreversibleArrheniusReaction"}.get(x.kind, "irreversibleArrheniusReaction")
    return kind, r, pr, A, b, C, folded


def write(case, cs, p=ATM, Tg=None, fractions=None, init=None, init_default=1e4, fold_all=False, per_step=True,
          electron_transport=True, remove_old=True):
    Tg = Tg or cs.meta.get("Tg", 300.0)
    c = lambda *a: os.path.join(case, *a)
    N = p/(KB*Tg); fr = cs.fractions(fractions); Nbg = {g: fr.get(g, 0.0)*N for g in cs.background}
    init = dict({k_: v*N for k_, v in cs.meta.get("initial_fractions", {}).items()}, **(init or {}))
    old = _species_of(c("constant", "reactions"))
    out, notes, used = [], [], set()
    # ---- electron tables
    for x in cs.reactions:
        if x.kind == "wall":
            notes.append("%s skipped: wall reaction" % x.id); continue
        if x.kind == "native":
            out.append("    // %s %s\n%s\n" % (x.id, x.source[:60], "\n".join("    " + l for l in x.row["native"].splitlines())))
            used.update(x.reactants + x.products); continue
        if x.kind in ("table", "loss", "elastic"):
            d = cs.rate_table(x); te = d[:, 1]*2.0/3.0*TEV; o = np.argsort(te, kind="stable"); keep = []
            for i in o:
                if not keep or te[i] > te[keep[-1]]*(1 + 1e-9): keep.append(i)
            n = len(x.reactants); Kn = K**(n - 1)
            with open(c("constant", "rate_" + x.id), "w") as fh:
                fh.write("(\n" + "".join("(%.9g %.8g)\n" % (te[i], math.log(max(d[i, 2]*Kn, 1e-50*Kn))) for i in keep) + ")\n")
            what = "energy loss only, table k dE per 1 eV" if x.kind == "loss" else x.source[:60]
            if x.kind == "elastic":
                out.append("    // %s %s\n    electronImpactElasticTabularReaction\n    %s\n    (\"$FOAM_CASE/constant/rate_%s\")\n"
                           % (x.id, what, _fmt(x.reactants, x.products), x.id))
            else:
                out.append("    // %s %s\n    electronImpactInelasticTabularReaction\n    %s\n    (\"$FOAM_CASE/constant/rate_%s\")\n    (%.8g)\n"
                           % (x.id, what, _fmt(x.reactants, x.products), x.id, x.energy_loss*QE))
            used.update(x.reactants + x.products); continue
        kind, r, pr, A, b, C, folded = rate_terms(cs, x, N, Nbg, Tg, p, fold_all)
        n = len(r); Af = A*K**(n - 1)*300.0**(-b)
        extra = "\n    (%.8g)" % (x.energy_loss*QE) if kind == "electronImpactInelasticArrheniusReaction" else ""
        out.append("    // %s %s%s\n    %s\n    %s\n    (%.10g %.6g %.6g)%s\n" % (
            x.id, x.source[:60], ("; folded " + ", ".join(folded)) if folded else "", kind, _fmt(r, pr), Af, b, C, extra))
        used.update(r + pr)
    used.discard("M")
    species = [s.name for s in cs.ordered() if s.name in used or s.name in cs.background]
    charged = [s for s in species if cs.species[s].charge != 0]
    # ---- reactions
    Rf = c("constant", "reactions")
    head = open(Rf).read() if os.path.exists(Rf) else HEADER % "reactions"
    head = head[:head.index("species")] if "species" in head else head
    head = re.sub(r"(?s)// plasmachem:.*?// end plasmachem\n", "", head)
    info = ("// plasmachem: set %s, variant %s%s, SOMAFOAM chemistry dir %s (commit %s), %s\n"
            "// p %g Pa, Tg %g K, gas %s; %d species, %d reactions\n%s// end plasmachem\n"
            % (cs.name, cs.variant, (", options " + " ".join(sorted(cs.options))) if cs.options else "", cs.root, _git(cs.dir),
               datetime.date.today().isoformat(), p, Tg, " ".join("%s %.4g" % kv for kv in fr.items()), len(species), len(out),
               "".join("// %s\n" % n for n in [("omitted %s: %s" % o) for o in cs.omitted] + notes)))
    open(Rf, "w").write(head + info + "species\n(\n" + "".join("    %s\n" % s for s in species) + ");\n\nreactions\n(\n" + "\n".join(out) + ");\n")
    # ---- electron transport
    if electron_transport and cs.boltzmann:
        e = cs.electrons(); te = e[:, 1]*2.0/3.0*TEV; o = np.argsort(te, kind="stable"); keep = []
        for i in o:
            if not keep or te[i] > te[keep[-1]]*(1 + 1e-9): keep.append(i)
        for name, col in (("mu_electron", 2), ("D_electron", 3)):
            if not np.all(np.isfinite(e[keep, col])):
                notes.append("WARNING %s not written: the set has no complete table (electron diffusion from the Einstein relation)" % name)
                if os.path.exists(c("constant", name)): os.remove(c("constant", name))
                continue
            open(c("constant", name), "w").write("(\n" + "".join("%.9g %.8g\n" % (te[i], e[i, col]) for i in keep) + ")\n")
    # ---- thermoProperties
    T = c("constant", "thermoProperties")
    # a bare list: the solver reads it without a FoamFile header
    t = open(T).read() if os.path.exists(T) else "// SOMAFOAM species thermo data written by scripts/plasmachem\n(\n)\n"
    m = re.search(r"\n\s*\w+ \w+ 1 [\d.eE+-]+\n((?:[ \t]+[^\n]*\n){2})", t); coef = m.group(1) if m else THERMO
    i0 = t.index("(") + 1; i1 = t.rindex(")")
    t = t[:i0] + "\n" + "".join("%s %s 1 %g\n%s" % (s, s, cs.species[s].mass, coef) for s in species) + t[i1:]
    open(T, "w").write(t)
    # ---- plasmaProperties
    P = c("constant", "plasmaProperties"); q = open(P).read()
    old_charge, old_bg = {}, set()
    for name, a, b_ in _blocks(q):
        blk = q[a:b_]
        if "speciesSolution" not in blk: continue
        m_ = re.search(r"\bcharge\s+(-?\d+)", blk); old_charge[name] = int(m_.group(1)) if m_ else 0
        if re.search(r"speciesSolution\s+false", blk): old_bg.add(name)
    drop = (set(old) | set(species)) - {"electron"}
    for name, a, b_ in reversed(_blocks(q)):
        if name in drop:
            e_ = b_
            while e_ < len(q) and q[e_] in " \t": e_ += 1
            if e_ < len(q) and q[e_] == "\n": e_ += 1
            q = q[:a] + q[e_:]
    q = re.sub(r"activeSpecies\s+\d+;", "activeSpecies   %d;" % len(charged), q)
    mud, Dd = cs.mu_density(), cs.meta.get("D_density", ATM/(KB*300.0))
    blocks = ""
    for s in species:
        sp = cs.species[s]
        if s == "electron": continue
        if s in cs.background:
            blocks += "%s  { speciesSolution false; }\n" % s
        elif sp.charge and sp.mobility_table:
            t = np.loadtxt(os.path.join(cs.dir, sp.mobility_table))
            open(c("constant", "mu_" + s), "w").write("(\n" + "".join("%.10g\t%.10g\n" % (a_, b2) for a_, b2 in t) + ")\n")
            dm = "constant; D %.10g" % (sp.D*Dd/N) if sp.D else "einsteinRelation"
            blocks += ("%s { diffusionModel %s; mobilityModel EON; charge %2d; speciesSolution true; "
                       "transportModel driftDiffusion; }\n" % (s, dm, sp.charge))
        elif sp.charge:
            if not sp.mu: notes.append("WARNING %s: no mobility in species.csv, mu 0 written (0D use only)" % s)
            blocks += ("%s { diffusionModel einsteinRelation; mobilityModel constant; mu %.6g; charge %2d; speciesSolution true; "
                       "transportModel driftDiffusion; }\n" % (s, sp.mu*mud/N, sp.charge))
        else:
            if not sp.D: notes.append("WARNING %s: no diffusion coefficient in species.csv, D 0 written (0D use only)" % s)
            blocks += "%s { diffusionModel constant; D %.6g; speciesSolution true; }\n" % (s, sp.D*Dd/N)
    bl = "".join(l for l in blocks.splitlines(True) if "speciesSolution false" not in l) + \
        "".join(l for l in blocks.splitlines(True) if "speciesSolution false" in l)
    k = q.index("energyModel"); q = q[:k] + bl + "\n" + q[k:]
    q = re.sub(r"(?m)^(backgroundGas\s+)\w+;", r"\g<1>%s;" % cs.background[0], q)
    em = re.search(r"ionSpecie\s+(\w+);", q)
    if em and em.group(1) not in species:
        notes.append("WARNING energyModel ionSpecie %s is not a species of the set" % em.group(1))
    if per_step and "speciesChemistry" not in q:
        q, nn = re.subn(r"(innerIterations\s*\{)", r"\1\n    speciesChemistry    perStep;", q, count=1)
    open(P, "w").write(q)
    # ---- 0/ fields
    z = c("0"); tmpl = {}
    for s in old + species:
        f = os.path.join(z, s)
        if s == "electron" or s in cs.background or s in old_bg or not os.path.exists(f): continue
        q_ = cs.species[s].charge if s in cs.species else old_charge.get(s)
        if q_ is None: continue
        key = "pos" if q_ > 0 else "neg" if q_ < 0 else "neu"
        tmpl.setdefault(key, open(f).read())
    if "neu" not in tmpl:
        for s in cs.background + old:
            if os.path.exists(os.path.join(z, s)): tmpl["neu"] = open(os.path.join(z, s)).read(); break
    for s in species:
        if s == "electron": continue
        f = os.path.join(z, s)
        if s in cs.background:
            g = open(f).read() if os.path.exists(f) else tmpl["neu"]
            g = re.sub(r"object\s+\w+;", "object      %s;" % s, g)
            open(f, "w").write(re.sub(r"internalField\s+[^;]+;", "internalField   uniform %.6g;" % Nbg[s], g)); continue
        if os.path.exists(f) and s not in init: continue
        ch = cs.species[s].charge; key = "pos" if ch > 0 else "neg" if ch < 0 else "neu"
        if key not in tmpl: raise ValueError("no template field in 0/ for a %s species (%s)" % (key, s))
        g = re.sub(r"object\s+\w+;", "object      %s;" % s, tmpl[key])
        g = re.sub(r"internalField\s+[^;]+;", "internalField   uniform %g;" % float(init.get(s, init_default)), g)
        open(f, "w").write(g)
    if remove_old:
        for s in set(old) - set(species):
            if os.path.exists(os.path.join(z, s)): os.remove(os.path.join(z, s))
    msg = "plasmachem %s/%s: %d species, %d reactions, p %g Pa, Tg %g K" % (cs.name, cs.variant, len(species), len(out), p, Tg)
    open(c("CASE_INFO"), "a").write(msg + "\n")
    for n_ in notes:
        if n_.startswith("WARNING"): print(n_)
    return species, out
