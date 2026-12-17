"""Reader of the plasma chemistry database in chemistry/sets.

A set is a folder with
  set.json         description, gases, variants (mechanism files), Boltzmann tables, ion temperature, status
  species.csv      name, charge, mass_amu, composition, role (background | solved | ...), D_m2s, mu_m2Vs, ...
  mechanism*.csv   one row per reaction (columns below)
  boltzmann/       electrons.dat (E/N, mean energy, muN, DN) and rates/<id>.dat (E/N, mean energy, k)
  tables/          k(Tg) tables of vib_table rows
  lxcat/           SHA256SUMS and NEEDED.md of the cross sections (the LXCat files themselves are not in git)

Mechanism columns: id, type, reaction, A_SI, b, C_K, temperature_variable, third_body, energy_loss_eV, lxcat_process,
branching, source, status, notes, use, b_Tg, C_Tg, T_max, table, heat_eV, bTe.  The rate of a row is
    k = A_SI (T/300)^b exp(-C_K/T) x (Tg/300)^b_Tg exp(-C_Tg/Tg)
with T the temperature named in temperature_variable (Te, Tion or Tg; the Tg factor is used only by Te rows), A_SI in
m^(3(n-1)) s^-1 for n reactant molecules (M counts as one).  Types:
  electron_table          k from the Boltzmann table of the row (boltzmann/rates/<id>.dat or the table column)
  electron_arrhenius_Te   Arrhenius in Te [K]
  electron_Te             k = A_SI Te[eV]^bTe (Tg/300)^b   (CO2 sets; converted on reading to the form above)
  ion_field               Arrhenius in Tion (ion temperature from E/N) when temperature_variable is Tion
  neutral, three_body, quench, radiative   Arrhenius in Tg
  vib_table               k(Tg) from the table column (two columns, Tg [K] and k)
  wall                    surface reaction, not part of the volume chemistry (skipped by the writers)
use: '' (use), 'omit: reason', 'loss' (energy-loss-only table, k in eV m3/s, energy loss 1 eV), 'option:NAME' (used
only when the option is asked for).  third_body 'M folded in': the rate already holds M at 1 atm and 300 K.
"""
import csv, json, math, os, re
from dataclasses import dataclass, field

import numpy as np

K = 6.02214076e26          # 1/kmol
KB = 1.380649e-23
QE = 1.602176634e-19
AMU = 1.66053906660e-27
TEV = QE/KB                # K per eV
ATM = 101325.0
N0R = 2.6867811e25         # Loschmidt number, 273.15 K and 1 atm [m-3]

ROOT = os.environ.get("PLASMACHEM_DB") or os.path.normpath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "chemistry", "sets"))


def _f(x, d=0.0):
    x = (x or "").strip()
    return float(x) if x else d


@dataclass
class Species:
    name: str
    charge: int
    mass: float                     # amu
    composition: dict
    role: str
    D: float = 0.0                  # m2/s at 1 atm, 300 K
    mu: float = 0.0                 # m2/(V s), at the density mu_density of set.json
    mobility_table: str = ""        # optional file (E/N [Td], muN) relative to the set folder
    row: dict = field(default_factory=dict)


@dataclass
class Reaction:
    id: str
    type: str
    kind: str                       # table | loss | elastic | Te | Tg | Tion | vib_table | wall | native
    reactants: list
    products: list
    A: float = 0.0
    b: float = 0.0
    C: float = 0.0
    b_Tg: float = 0.0
    C_Tg: float = 0.0
    T_max: float = 0.0
    third_body: str = ""
    energy_loss: float = 0.0        # eV
    heat: float = 0.0               # eV per event
    lxcat: str = ""
    table: str = ""
    use: str = ""
    source: str = ""
    row: dict = field(default_factory=dict)

    @property
    def order(self):
        return len(self.reactants)

    @property
    def equation(self):
        return " + ".join(self.reactants) + " -> " + " + ".join(self.products)

    def k_arrhenius(self, T, Tg=300.0):
        """SI rate at temperature T of its variable (and Tg for the Tg factor of Te rows)."""
        if self.T_max: T = min(T, self.T_max)
        k = self.A*(T/300.0)**self.b*math.exp(-self.C/T)
        if self.kind == "Te": k *= (Tg/300.0)**self.b_Tg*math.exp(-self.C_Tg/Tg)
        return k


def _side(s):
    return [t.strip() for t in s.split(" + ") if t.strip()]


def _reaction(r, setdir):
    L, R = [x.strip() for x in r["reaction"].split("->")]
    t = r["type"].strip(); tv = (r.get("temperature_variable") or "").strip(); use = (r.get("use") or "").strip()
    A, b, C = _f(r.get("A_SI")), _f(r.get("b")), _f(r.get("C_K"))
    bg, Cg = _f(r.get("b_Tg")), _f(r.get("C_Tg"))
    el = r.get("energy_loss_eV") or ""
    try:
        el = float(el)
    except ValueError:
        el = 0.0                    # ranges such as 0.02-2.35 (energy-loss-only rows): the table holds k dE
    if t == "electron_table":
        kind = "loss" if use == "loss" else "table"
        if kind == "loss": el = 1.0
    elif t == "electron_elastic_table":
        kind = "elastic"
    elif t == "somafoam_native":
        kind = "native"
    elif t == "electron_arrhenius_Te":
        kind = "Te"
    elif t == "electron_Te":       # k = A Te[eV]^bTe (Tg/300)^b  ->  A (300/TEV)^bTe (Te/300)^bTe x (Tg/300)^b
        kind = "Te"; bTe = _f(r.get("bTe")); A, bg, Cg, b, C = A*(300.0/TEV)**bTe, b, C, bTe, 0.0
    elif t == "vib_table":
        kind = "vib_table"
    elif t == "wall" or (r.get("third_body") or "").strip() == "wall":
        kind = "wall"
    elif tv == "Te":
        kind = "Te"
    elif tv == "Tion":
        kind = "Tion"
    else:
        kind = "Tg"
    return Reaction(id=r["id"].strip(), type=t, kind=kind, reactants=_side(L), products=_side(R), A=A, b=b, C=C,
                    b_Tg=bg, C_Tg=Cg, T_max=_f(r.get("T_max")), third_body=(r.get("third_body") or "").strip(),
                    energy_loss=el, heat=_f(r.get("heat_eV")), lxcat=(r.get("lxcat_process") or "").strip(),
                    table=(r.get("table") or "").strip(), use=use, source=(r.get("source") or "").strip(), row=r)


class ChemSet:
    """A chemistry set: species, reactions and tables.  load(name, variant, options) builds one."""

    def __init__(self, name, variant=None, options=(), root=ROOT):
        self.name = name; self.dir = os.path.join(root, name); self.root = root
        self.meta = json.load(open(os.path.join(self.dir, "set.json")))
        self.variant = variant or self.meta.get("default_variant") or next(iter(self.meta["variants"]))
        if self.variant not in self.meta["variants"]:
            raise KeyError("set %s has no variant %s (%s)" % (name, self.variant, ", ".join(self.meta["variants"])))
        self.options = set(options)
        self.base = None
        self.species = {}; self.reactions = []; self.omitted = []
        if self.meta.get("extends"):
            ext = self.meta["extends"]
            self.base = ChemSet(ext["set"], ext.get("variant"), options, root)
            self.species.update(self.base.species); self.reactions += self.base.reactions; self.omitted += self.base.omitted
        for r in csv.DictReader(open(os.path.join(self.dir, self.meta.get("species", "species.csv")))):
            s = Species(name=r["name"].strip(), charge=int(float(r["charge"])), mass=float(r["mass_amu"]),
                        composition=dict((a.split(":")[0], int(a.split(":")[1])) for a in (r.get("composition") or "").split()),
                        role=(r.get("role") or "solved").strip(), D=_f(r.get("D_m2s")), mu=_f(r.get("mu_m2Vs")),
                        mobility_table=(r.get("mobility_table") or "").strip(), row=r)
            if s.role.startswith("background"): s.role = "background"
            self.species[s.name] = s
        files = self.meta["variants"][self.variant]
        for f in ([files] if isinstance(files, str) else files):
            for r in csv.DictReader(open(os.path.join(self.dir, f))):
                x = _reaction(r, self.dir); x.row["_file"] = f; x.row["_set"] = name
                if x.use.startswith("omit"):
                    self.omitted.append((x.id, x.use)); continue
                if x.use.startswith("option:") and x.use[7:] not in self.options:
                    self.omitted.append((x.id, "option %s not selected" % x.use[7:])); continue
                self.reactions.append(x)
        replace = self.meta.get("variant_omit", {}).get(self.variant, {})
        if replace:
            self.reactions = [x for x in self.reactions if x.id not in replace]
            self.omitted += [(i, w) for i, w in replace.items()]
        self.background = [s for s in self.meta.get("background", [s.name for s in self.species.values() if s.role == "background"])]
        tag = self.meta.get("boltzmann", {}).get("default")
        self.boltzmann = os.path.join(self.dir, tag) if tag else None
        if self.base and not self.boltzmann: self.boltzmann = self.base.boltzmann

    # --- species
    def used(self):
        u = []
        for x in self.reactions:
            if x.kind == "wall": continue
            for s in x.reactants + x.products:
                if s != "M" and s not in u: u.append(s)
        return u

    def ordered(self, solved_only=False):
        """electron, positive ions, negative ions, neutrals, background gases (in species.csv order within each group)."""
        used = set(self.used()) | set(self.background)
        unknown = used - set(self.species)
        if unknown: raise KeyError("species not in species.csv of %s: %s" % (self.name, " ".join(sorted(unknown))))
        sp = [s for s in self.species.values() if s.name in used]
        grp = lambda s: (0 if s.name == "electron" else 4 if s.name in self.background else 1 if s.charge > 0 else 2 if s.charge < 0 else 3)
        out = sorted(sp, key=lambda s: (grp(s), list(self.species).index(s.name)))
        return [s for s in out if s.name not in self.background] if solved_only else out

    def fractions(self, fractions=None):
        f = dict(self.meta.get("gas", {})); f.update(fractions or {})
        tot = sum(f.values()); return {k: v/tot for k, v in f.items()}

    # --- tables
    def electrons(self):
        return np.loadtxt(os.path.join(self.boltzmann, "electrons.dat"))

    def table_path(self, x):
        d = self.boltzmann or os.path.join(self.dir, "boltzmann")
        if x.row.get("_set") != self.name:     # a row of the base set: its own tables
            s = self
            while s.name != x.row["_set"]: s = s.base
            d = s.boltzmann
        if x.kind in ("table", "loss", "elastic"):
            if x.table:
                p = x.table
                if p.startswith("boltzmann/rates/"): return os.path.join(d, "rates", os.path.basename(p))
                return os.path.join(self.dir, p)
            return os.path.join(d, "rates", x.id + ".dat")
        return os.path.join(self.dir, x.table)

    def rate_table(self, x):
        """electron_table row: array (E/N, mean energy [eV], k); vib_table row: array (Tg, k)."""
        if x.kind in ("table", "loss", "elastic") and not x.table and not self.boltzmann:
            raise FileNotFoundError("%s %s: the set has no Boltzmann tables yet (status: %s)" % (self.name, x.id, self.meta.get("status", "")))
        p = self.table_path(x)
        if not os.path.exists(p):
            raise FileNotFoundError("%s %s: no table %s (status: %s)" % (self.name, x.id, p, self.meta.get("status", "")))
        return np.loadtxt(p)

    def ion_temperature(self, EN, Tg=300.0):
        """Ti = Tg + c (E/N [Td])^2 with c of set.json (ion_temperature.coeff_K_per_Td2)."""
        c = self.meta.get("ion_temperature", {}).get("coeff_K_per_Td2", 0.0)
        return Tg + c*np.asarray(EN, float)**2

    def mu_density(self):
        return self.meta.get("mu_density", ATM/(KB*300.0))

    def __repr__(self):
        return "<ChemSet %s/%s: %d species, %d reactions, %d omitted>" % (
            self.name, self.variant, len(self.ordered()), len(self.reactions), len(self.omitted))


def load(name, variant=None, options=(), root=ROOT):
    return ChemSet(name, variant, options, root)


def list_sets(root=ROOT):
    out = []
    for d in sorted(os.listdir(root)):
        f = os.path.join(root, d, "set.json")
        if os.path.exists(f):
            m = json.load(open(f)); out.append((d, m.get("title", ""), m.get("status", ""), list(m.get("variants", {}))))
    return out
