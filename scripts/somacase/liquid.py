"""Well-stirred liquid layer under a 0D gas volume, inside the chemistry (case.yaml section liquid:).

    liquid:
      depth: 1mm              # water layer of the same area as the gas column (geometry: gap, area)
      areaFraction: 0.5       # f_l, the fraction of the plasma boundary that is liquid
      henry: sander           # sander (liquid_transfer.csv) | lietz2016 (Table 1 of Lietz and Kushner 2016)
      exclude: [N2]           # gases without transfer (default: the closure gas N2)

The gas-liquid transfer follows Lietz and Kushner (2016, J. Phys. D 49 425204, eqs. 2 and 4-6) in its linear form,
net = k_g (n_g - n_l/H) with k_g = f_l D/Lambda^2 and Lambda = gap/pi.  The dissolved densities are carried per unit
GAS volume, n' = n_l V_l/V_g, so that the transfer is a pair of first-order reactions that conserves molecules,
    X -> Xaq   k_g            Xaq -> X   k_g (V_g/V_l)/H,
and a liquid reaction with n dissolved reactants and m water reactants has k' = k [M^(1-n-m) s^-1] 55.5^m
(V_g/V_l)^(n-1) in M units.  Water products are dropped; a reaction without other products makes the inert H2Oliq,
and the water autoionisation (no dissolved reactant) runs on the inert catalyst Wliq, held fixed.  Dissolved ions
are carried as neutral species of the gas solver (the 0D solver has no transport), with their charge in the name.
The set must provide liquid_transfer.csv and liquid_reactions.csv (humid_air_nfix does).  Postprocessing: the
concentration in M is n' (V_g/V_l)/6.02214076e26.
"""
import csv, math, os, re

KMOL = 6.02214076e26           # molecules per kmol
C_H2O = 55.5                   # M
W_LIQ = 1e20                   # density of the inert catalyst Wliq [1/m3]


def _side(s):
    return [t.strip() for t in s.split(" + ") if t.strip()]


def _mass(sp):
    M = {"H": 1.008, "N": 14.007, "O": 15.999, "C": 12.011}
    core = sp[:-2] if sp.endswith("aq") else sp
    core = re.sub(r"[pm]$", "", core)
    if core in ("Wliq", "H2Oliq"):
        return 18.015
    return sum(M[el]*(int(n) if n else 1) for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", core))


def _composition(sp):
    core = re.sub(r"[pm]$", "", sp[:-2] if sp.endswith("aq") else sp)
    out = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", core):
        out[el] = out.get(el, 0) + (int(n) if n else 1)
    return out


def add(cs, liq, gap, depth_m, init, N, fractions):
    """Adds the dissolved species, the transfer and the liquid reactions to the chemistry set cs (in place) and the
    initial dissolved densities to init.  Returns (dissolved species, info lines)."""
    from plasmachem.db import Species, Reaction
    src = cs
    while src and not os.path.exists(os.path.join(src.dir, "liquid_transfer.csv")):
        src = src.base
    if not src:
        raise ValueError("liquid: chemistry set %s has no liquid_transfer.csv and liquid_reactions.csv" % cs.name)
    d = src.dir
    tr = list(csv.DictReader(open(os.path.join(d, "liquid_transfer.csv"))))
    lr = list(csv.DictReader(open(os.path.join(d, "liquid_reactions.csv"))))
    ratio = gap/depth_m                                    # V_g/V_l
    fl = float(liq.get("areaFraction", 0.5))
    hk = {"sander": "henry_dimensionless_300K", "lietz2016": "henry_lietz2016"}.get(liq.get("henry", "sander"))
    if not hk:
        raise ValueError("liquid: henry must be sander or lietz2016")
    exclude = set(liq.get("exclude", ["N2"]))
    lam2 = (gap/math.pi)**2
    sp, rx, info = [], [], []

    def species(name):
        if name not in cs.species:
            cs.species[name] = Species(name=name, charge=0, mass=_mass(name), composition=_composition(name),
                                       role="solved", D=1e-9, row={"notes": "dissolved (liquid0d)"})
        if name not in sp:
            sp.append(name)

    def reaction(rid, r, p, k, src):
        rx.append(Reaction(id=rid, type="neutral", kind="Tg", reactants=r, products=p, A=k, source=src,
                           row={"_file": "liquid", "_set": cs.name}))

    gas = set(cs.used()) | set(cs.background)
    kg = {}
    for t in tr:
        g = t["species"]
        if g in exclude or g not in gas:
            continue
        H = float(t[hk]); D = cs.species[g].D
        if not D:
            raise ValueError("liquid: %s has no diffusion coefficient in species.csv" % g)
        k = fl*D/lam2; kg[g] = k
        species(g + "aq")
        reaction("T_" + g, [g], [g + "aq"], k, "uptake f_l D/Lambda^2 (Lietz and Kushner 2016 eq. 2)")
        reaction("T_" + g + "aq", [g + "aq"], [g], k*ratio/H, "return k_g (V_g/V_l)/H, H %g (%s)" % (H, hk))
    for r in lr:
        lhs, rhs = [_side(s) for s in r["reaction"].split("->")]
        m = lhs.count("H2Oaq"); rl = [s for s in lhs if s != "H2Oaq"]; pl = [s for s in rhs if s != "H2Oaq"]
        n = len(rl); k = float(r["k_molar"])*C_H2O**m*ratio**(n - 1)          # M units
        if n == 0:
            rl, pl, k = ["Wliq"], ["Wliq"] + pl, k/(W_LIQ/KMOL)
        if not pl:
            pl = ["H2Oliq"]
        for s in rl + pl:
            species(s)
        reaction(r["id"], rl, pl, k/KMOL**(len(rl) - 1), "%s, %s M units, water folded %d" % (r["source"][:50], r["k_molar"], m))
    cs.reactions += rx
    # initial liquid: pure water at pH 7 with O2 at Henry saturation, per gas volume
    cw = math.sqrt(float(next(r for r in lr if r["reaction"].startswith("H2Oaq + H2Oaq"))["k_molar"])*C_H2O**2 /
                   float(next(r for r in lr if r["reaction"].startswith("H3Opaq + OHmaq"))["k_molar"]))
    init.setdefault("H3Opaq", cw*KMOL/ratio); init.setdefault("OHmaq", cw*KMOL/ratio)
    if "O2aq" in sp:
        hO2 = float(next(t for t in tr if t["species"] == "O2")[hk])
        init.setdefault("O2aq", hO2*fractions.get("O2", 0)*N/ratio)
    init["Wliq"] = W_LIQ
    info.append("liquid: %g m of water under %g m of gas (V_g/V_l %g), f_l %g, Henry %s; %d dissolved species, %d transfer "
                "and %d liquid reactions; pH %.2f at the start; k_g [1/s] %s" % (
                    depth_m, gap, ratio, fl, hk, len(sp), 2*len(kg), len(lr), -math.log10(cw),
                    ", ".join("%s %.3g" % kv for kv in kg.items())))
    return sp, info
