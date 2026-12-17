"""Import the chemistry of an existing SOMAFOAM case into a set of the database (chemistry/sets/<name>).

    python3 -m plasmachem import-somafoam CASE NAME --title "..." [--gas Ar=1] [--compositions Arm=Ar:1,...]

Reads constant/reactions, the rate tables it names, constant/mu_electron and D_electron, constant/plasmaProperties
(charge, mobility, diffusion of each species), constant/thermoProperties (masses) and writes set.json, species.csv,
mechanism.csv, boltzmann/electrons.dat, boltzmann/rates/<id>.dat and tables/mu_<species>.dat.  Reaction forms:
  electronImpactInelasticTabularReaction  -> electron_table (energy loss from the J value)
  electronImpactElasticTabularReaction    -> electron_elastic_table
  electronImpactInelasticArrheniusReaction-> electron_arrhenius_Te (A_SI = A 300^b / K^(n-1); a negative energy is a gain)
  ionIrreversibleArrheniusReaction        -> ion_field (Tion)
  irreversibleArrheniusReaction           -> neutral (Tg)
  any other form                          -> somafoam_native: the block is kept verbatim (column native) and written
                                             unchanged by the SOMAFOAM writer; the OpenFOAM-10 writer cannot use it
Rows whose comment carries 'scale: N' hold a background density at 1 atm and get third_body 'M folded in', so that the
writers rescale them with the pressure.  The tables have no E/N (column nan): they are tabulated in Te, written back as
mean energy 3/2 kB Te.
"""
import csv, json, math, os, re

import numpy as np

from .db import K, QE, TEV, ATM, KB, ROOT

COLS = ["id", "type", "reaction", "A_SI", "b", "C_K", "temperature_variable", "third_body", "energy_loss_eV", "lxcat_process",
        "branching", "source", "status", "notes", "use", "b_Tg", "C_Tg", "T_max", "table", "heat_eV", "bTe", "native"]
ELEM = re.compile(r"([A-Z][a-z]?)(\d*)")


def _blocks(body):
    """(comment, kind, equation, [parameter lines]) of a SOMAFOAM reactions list."""
    out, com, lines = [], [], body.splitlines(); i = 0
    while i < len(lines):
        s = lines[i].strip(); i += 1
        if not s or s in ("(", ");", "reactions"): continue
        if s.startswith("//"):
            com.append(s[2:].strip()); continue
        if re.fullmatch(r"\w+Reaction", s):
            eq = lines[i].strip(); i += 1; par = []
            while i < len(lines) and lines[i].strip().startswith("("):
                if lines[i].strip() == ");" : break
                par.append(lines[i].strip()); i += 1
            out.append((" ".join(com), s, eq, par)); com = []
    return out


def _table(path):
    t = np.array(re.sub(r"[()]", " ", open(path).read()).split(), float); return t.reshape(-1, 2)


def _composition(name, charge, over):
    if name in over: return over[name]
    if name == "electron": return ""
    s = re.sub(r"(p\d*|n\d*)$", "", name) if charge else name
    if charge < 0 and s == name: s = re.sub(r"m$", "", s)
    s = re.sub(r"(m|a|b|\*)$", "", s) if charge == 0 and not re.fullmatch(r"([A-Z][a-z]?\d*)+", s) else s
    s = re.sub(r"(?<=\d)m$|(?<=[a-z])m$|(?<=[A-Z])m$", "", s)
    el = {}
    for a, n in ELEM.findall(s):
        el[a] = el.get(a, 0) + int(n or 1)
    return " ".join("%s:%d" % kv for kv in el.items())


def from_somafoam(case, name, title="", gas=None, compositions=None, description="", status="runnable", root=ROOT,
                  provenance="", p_case=ATM, Tg_case=300.0):
    c = lambda *a: os.path.join(case, "constant", *a)
    out = os.path.join(root, name); os.makedirs(out + "/boltzmann/rates", exist_ok=True); os.makedirs(out + "/tables", exist_ok=True)
    txt = open(c("reactions")).read()
    sp = re.search(r"species\s*\((.*?)\)\s*;", txt, re.S).group(1).split()
    body = txt[txt.index("reactions", txt.index("species")) + len("reactions"):]
    blocks = _blocks(body)
    # species properties
    pp = open(c("plasmaProperties")).read(); thermo = open(c("thermoProperties")).read()
    mass = dict((m.group(1), float(m.group(2))) for m in re.finditer(r"(?m)^\s*(\w+)\s+\1\s+1\s+([\d.eE+-]+)", thermo))
    props = {}
    for s in sp:
        m = re.search(r"(?ms)^\s*%s\s*\{(.*?)\}" % re.escape(s), pp)
        props[s] = m.group(1) if m else ""
    get = lambda s, k: (re.search(r"(?m)^[^/\n]*\b%s\s+([^;]+);" % k, props[s]) or [None, ""])[1].strip()
    bg = [s for s in sp if get(s, "speciesSolution") == "false"]
    rows, used_ids = [], set()
    for j, (com, kind, eq, par) in enumerate(blocks):
        m = re.match(r"(R\w+|[A-Za-z]\w*\d\w*)\b", com)
        rid = m.group(1) if m and m.group(1) not in used_ids else "R%03d" % (j + 1)
        used_ids.add(rid)
        L, R_ = [x.strip() for x in eq.split("=")]
        lt = [x.strip() for x in L.split(" + ")]; n = len(lt)
        row = dict.fromkeys(COLS, ""); row.update(id=rid, reaction=" + ".join(lt) + " -> " + " + ".join(x.strip() for x in R_.split(" + ")),
                                                  branching="1", status="V", source=com[:200])
        if "scale: N" in com: row["third_body"] = "M folded in"
        if kind in ("electronImpactInelasticTabularReaction", "electronImpactElasticTabularReaction"):
            f = re.search(r'constant/([^"]+)"', par[0]).group(1); t = _table(c(f))
            mean = 1.5*t[:, 0]/TEV; k = np.exp(t[:, 1])/K**(n - 1)
            np.savetxt(out + "/boltzmann/rates/%s.dat" % rid, np.c_[np.full(len(t), np.nan), mean, k], fmt="%.10e",
                       header="E/N[Td] mean_energy[eV] k[m3/s]  (imported from %s, tabulated in Te)" % f)
            row.update(type="electron_table" if "Inelastic" in kind else "electron_elastic_table", temperature_variable="Te")
            if "Inelastic" in kind: row["energy_loss_eV"] = "%.10g" % (float(par[1].strip("()"))/QE)
        elif kind == "electronImpactInelasticArrheniusReaction":
            A, b, C_ = (float(v) for v in par[0].strip("()").split())
            row.update(type="electron_arrhenius_Te", temperature_variable="Te", A_SI="%.10e" % (A*300.0**b/K**(n - 1)), b="%g" % b,
                       C_K="%g" % C_, energy_loss_eV="%.10g" % (float(par[1].strip("()"))/QE))
        elif kind in ("irreversibleArrheniusReaction", "ionIrreversibleArrheniusReaction"):
            A, b, C_ = (float(v) for v in par[0].strip("()").split())
            row.update(type="ion_field" if kind.startswith("ion") else "neutral", temperature_variable="Tion" if kind.startswith("ion") else "Tg",
                       A_SI="%.10e" % (A*300.0**b/K**(n - 1)), b="%g" % b, C_K="%g" % C_)
        else:
            row.update(type="somafoam_native", native=kind + "\n" + eq + "\n" + "\n".join(par),
                       notes="SOMAFOAM form %s kept verbatim; not usable by the OpenFOAM-10 writer" % kind)
        rows.append(row)
    w = csv.DictWriter(open(out + "/mechanism.csv", "w", newline=""), fieldnames=COLS, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    # electron transport
    if os.path.exists(c("mu_electron")):
        mu = _table(c("mu_electron")); D = _table(c("D_electron")) if os.path.exists(c("D_electron")) else None
        Dv = np.interp(mu[:, 0], D[:, 0], D[:, 1]) if D is not None else np.full(len(mu), np.nan)
        np.savetxt(out + "/boltzmann/electrons.dat", np.c_[np.full(len(mu), np.nan), 1.5*mu[:, 0]/TEV, mu[:, 1], Dv], fmt="%.10e",
                   header="E/N[Td] mean_energy[eV] muN[1/(V m s)] DN[1/(m s)]  (imported from mu_electron, D_electron)")
    # species
    N1 = p_case/(KB*Tg_case); comp = compositions or {}
    with open(out + "/species.csv", "w", newline="") as fh:
        ws = csv.writer(fh, lineterminator="\n")
        ws.writerow(["name", "charge", "mass_amu", "composition", "role", "D_m2s", "mu_m2Vs", "mobility_table", "source", "notes"])
        for s in sp:
            ch = int(float(get(s, "charge") or 0)) if s != "electron" else -1
            mob = get(s, "mobilityModel"); mt = ""
            if mob == "EON" and os.path.exists(c("mu_" + s)):
                t = _table(c("mu_" + s)); mt = "tables/mu_%s.dat" % s
                np.savetxt(out + "/" + mt, t, fmt="%.10e", header="E/N[Td] muN[1/(V m s)]  (imported from mu_%s)" % s)
            ws.writerow([s, ch, mass.get(s, ""), _composition(s, ch, comp), "background" if s in bg else "solved",
                         get(s, "D") if get(s, "diffusionModel") == "constant" else "", get(s, "mu") if mob == "constant" else "",
                         mt, "imported from %s" % os.path.abspath(case), ""])
    g = gas or {b_: 1.0/len(bg) for b_ in bg}
    meta = dict(title=title or name, description=description, gas=g, background=bg, variants={"default": "mechanism.csv"},
                boltzmann={"default": "boltzmann" if os.path.exists(out + "/boltzmann/electrons.dat") else None,
                           "source": "imported SOMAFOAM tables (Te)"},
                mu_density=N1, D_density=N1, Tg=Tg_case, ion_temperature={"coeff_K_per_Td2": 0.0},
                status=status, provenance=provenance or "imported from %s" % os.path.abspath(case),
                imported_reference={"note": "mu and D of species.csv are the case values; mu_density and D_density give the density they hold at"})
    json.dump(meta, open(out + "/set.json", "w"), indent=2); open(out + "/set.json", "a").write("\n")
    return out
