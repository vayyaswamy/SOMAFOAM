"""make_set.py: the argon_gec and ar_o2 sets from their OpenFOAM-10 sources (build/source of each set).

argon_gec  Lymberopoulos and Economou 1993 argon (e, Ar+, Ar*, Ar), the OpenFOAM-10 GEC tutorial chemistry of
           PlasmaChemistry/mechanisms/argon_gec: four electron tables against the mean energy (digitized Fig. 2) and
           four constant rates; transport N mu_e 9.66e23, N D_e 3.86e24, N mu_+ 4.65e21, N D_+ 2.07e20, N D_* 2.42e20.
ar_o2      argon_gec plus the Kim 2006 / Gudmundsson 2004 Ar/O2 set of PlasmaChemistry/mechanisms/ar_o2/mk_aro2.py
           (Arrhenius in Te [eV], k = A Te^n exp(-Ea/Te), and constant heavy-particle rates), transport by Blanc's law at
           x(O2) = 0.2 as mk_aro2.py.
"""
import csv, json, math, os, re, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); SETS = os.path.join(H, "../..")
TEV = 1.602176634e-19/1.380649e-23; N0 = 101325/(1.380649e-23*300)
COLS = ["id", "type", "reaction", "A_SI", "b", "C_K", "temperature_variable", "third_body", "energy_loss_eV", "lxcat_process",
        "branching", "source", "status", "notes", "use", "b_Tg", "C_Tg", "T_max", "table", "heat_eV", "bTe", "native"]
MAP = dict(n_e="electron", n_i="Arp", n_m="Arm", n_O2p="O2p", n_Op="Op", n_Om="Om", n_O="O", n_O2a="O2a", Ar="Ar", O2="O2")
def eq(s):
    out = []
    for side in s.split("->"):
        t = []
        for term in side.split("+"):
            m = re.match(r"\s*(\d*)\s*(\w+)\s*", term); t += [MAP[m.group(2)]]*int(m.group(1) or 1)
        out.append(" + ".join(t))
    return " -> ".join(out)
def row(**k):
    r = dict.fromkeys(COLS, ""); r.update(branching="1", status="V"); r.update(k); return r
def gec_rows(src, out):
    t = open(src + "/chemistryProperties").read(); rows = []
    for m in re.finditer(r"(?s)\n    (\w+)\s*//\s*([^\n]*)\n    \{(.*?)\n    \}", t[t.index("reactions"):]):
        name, com, body = m.groups(); g = lambda k: (re.search(r"\b%s\s+([^;]+);" % k, body) or [None, ""])[1].strip().strip('"')
        rid = re.match(r"(R\d+)", com).group(1); r = eq(g("reaction"))
        if g("rate") == "lookupTable":
            d = np.loadtxt(src + "/" + g("file")); os.makedirs(out + "/boltzmann/rates", exist_ok=True)
            np.savetxt(out + "/boltzmann/rates/%s.dat" % rid, np.c_[np.full(len(d), np.nan), d[:, 0], d[:, 1]], fmt="%.10e",
                       header="E/N[Td] mean_energy[eV] k[m3/s]  (%s, Lymberopoulos and Economou 1993 Fig. 2, digitized)" % g("file"))
            rows.append(row(id=rid, type="electron_table", reaction=r, temperature_variable="Te", energy_loss_eV=g("energyLoss"),
                            source="Lymberopoulos and Economou 1993 J. Appl. Phys. 73 3668, Table I and Fig. 2 (%s)" % name))
        else:
            rows.append(row(id=rid, type="neutral", reaction=r, A_SI=g("k"), b="0", C_K="0", temperature_variable="Tg",
                            source="Lymberopoulos and Economou 1993, Table I (%s)" % name, notes=com))
    return rows
def electrons(out, muN, DN):
    m = np.linspace(0.05, 50, 1000); os.makedirs(out + "/boltzmann", exist_ok=True)
    np.savetxt(out + "/boltzmann/electrons.dat", np.c_[np.full(len(m), np.nan), m, 0*m + muN, 0*m + DN], fmt="%.10e",
               header="E/N[Td] mean_energy[eV] muN[1/(V m s)] DN[1/(m s)]  (constant, Lymberopoulos and Economou 1993)")
def species(out, rows_):
    w = csv.writer(open(out + "/species.csv", "w", newline=""), lineterminator="\n")
    w.writerow(["name", "charge", "mass_amu", "composition", "role", "D_m2s", "mu_m2Vs", "mobility_table", "source", "notes"])
    for r in rows_: w.writerow(r)
def mech(out, rows):
    w = csv.DictWriter(open(out + "/mechanism.csv", "w", newline=""), fieldnames=COLS, lineterminator="\n"); w.writeheader(); w.writerows(rows)
def meta(out, **m):
    json.dump(m, open(out + "/set.json", "w"), indent=2); open(out + "/set.json", "a").write("\n")
# ---- argon_gec
A = os.path.join(SETS, "argon_gec"); src = A + "/build/source"; rows = gec_rows(src, A); mech(A, rows); electrons(A, 9.66e23, 3.86e24)
LE = "Lymberopoulos and Economou 1993, N mu and N D at 300 K"
species(A, [["electron", -1, 0.00054858, "", "solved", "", "", "", "constant N mu_e 9.66e23, N D_e 3.86e24 (%s)" % LE, ""],
            ["Arp", 1, 39.9474, "Ar:1", "solved", 2.07e20/N0, 4.65e21/N0, "", LE, ""],
            ["Arm", 0, 39.948, "Ar:1", "solved", 2.42e20/N0, "", "", LE, "lumped 4s metastable"],
            ["Ar", 0, 39.948, "Ar:1", "background", "", "", "", "", ""]])
meta(A, title="Argon GEC, Lymberopoulos and Economou 1993 (4 species, 8 reactions)",
     description="Argon with lumped Ar*, the OpenFOAM-10 GEC tutorial chemistry; electron tables against the mean energy, digitized from the paper's Fig. 2.",
     gas={"Ar": 1.0}, background=["Ar"], variants={"default": "mechanism.csv"}, boltzmann={"default": "boltzmann", "source": "digitized tables of Lymberopoulos and Economou 1993"},
     mu_density=N0, D_density=N0, Tg=300, ion_temperature={"coeff_K_per_Td2": 0.0}, status="runnable",
     validity="Low-pressure argon CCP (GEC cell, 0.1-1 Torr).", provenance="PlasmaChemistry/mechanisms/argon_gec (OpenFOAM-10 format), build/make_set.py")
# ---- ar_o2
B = os.path.join(SETS, "ar_o2"); rows2 = gec_rows(src, B)
code = open(B + "/build/source/mk_aro2.py").read(); rec = []
def arr(name, reac, A_, n, Ea, dE=None, note=""):
    rec.append(row(id=name, type="electron_arrhenius_Te", reaction=eq(reac), A_SI="%.10g" % (A_*(300.0/TEV)**n), b="%g" % n,
                   C_K="%.10g" % (Ea*TEV), temperature_variable="Te", energy_loss_eV="%g" % (dE or 0),
                   source="Kim 2006 thesis / Gudmundsson 2004 via mk_aro2.py (%s); k = %g Te^%g exp(-%g/Te), Te in eV" % (note or name, A_, n, Ea))); return ""
def const(name, reac, k, note=""):
    rec.append(row(id=name, type="neutral", reaction=eq(reac), A_SI="%g" % k, b="0", C_K="0", temperature_variable="Tg",
                   source="Kim 2006 / Lee and Lieberman 1994 via mk_aro2.py (%s)" % note)); return ""
blk = code[code.index('R = ""'):code.index("i = c.rindex")]
exec(blk, {"arr": arr, "const": const})
for r in rec:
    if r["reaction"] in ("electron + O2 -> electron + O2", "electron + O -> electron + O"): r["notes"] = "energy loss only"
mech(B, rows2 + rec)
xO2 = 0.2; xAr = 0.8; blanc = lambda a, b: 1.0/(xAr/a + xO2/b); fe = blanc(1.0, 1.40); fAr = blanc(4.65e21, 7.08e21)/4.65e21; kTg = 0.025852
electrons(B, 9.66e23*fe, 3.86e24*fe)
NmuO2p = blanc(6.04e21, 6.86e21); NmuOp = blanc(8.55e21, 9.13e21); NmuOm = NmuOp; NDm = blanc(2.42e20, 4.82e20)
src2 = "mk_aro2.py: Blanc's law at x(O2) 0.2, Langevin estimates, Einstein relation at Tg, LJ estimates for neutrals"
species(B, [["electron", -1, 0.00054858, "", "solved", "", "", "", src2, ""],
            ["Arp", 1, 39.9474, "Ar:1", "solved", 2.07e20*fAr/N0, 4.65e21*fAr/N0, "", src2, ""],
            ["O2p", 1, 31.9983, "O:2", "solved", NmuO2p*kTg/N0, NmuO2p/N0, "", src2, ""],
            ["Op", 1, 15.9989, "O:1", "solved", NmuOp*kTg/N0, NmuOp/N0, "", src2, ""],
            ["Om", -1, 15.9999, "O:1", "solved", NmuOm*kTg/N0, NmuOm/N0, "", src2, ""],
            ["Arm", 0, 39.948, "Ar:1", "solved", NDm/N0, "", "", src2, "lumped 4s metastable"],
            ["O", 0, 15.9994, "O:1", "solved", 7.78e20/N0, "", "", src2, "O(1D) lumped into O(3P)"],
            ["O2a", 0, 31.9988, "O:2", "solved", 4.87e20/N0, "", "", src2, ""],
            ["Ar", 0, 39.948, "Ar:1", "background", "", "", "", "", ""],
            ["O2", 0, 31.9988, "O:2", "background", "", "", "", "", ""]])
meta(B, title="Ar/O2 CCP, Kim 2006 / Gudmundsson 2004 (10 species, %d reactions)" % len(rows2 + rec),
     description="argon_gec plus the Ar/O2 global-model set of Kim (2006 thesis) and Gudmundsson (2004): O2, O2(a), O, O-, O2+ and O+ chemistry, energy-loss channels of O2 and O, heavy-particle reactions at 300 K.",
     gas={"Ar": 0.8, "O2": 0.2}, background=["Ar", "O2"], variants={"default": "mechanism.csv"},
     boltzmann={"default": "boltzmann", "source": "argon tables of argon_gec; O2 rates are Arrhenius fits in Te"},
     mu_density=N0, D_density=N0, Tg=300, ion_temperature={"coeff_K_per_Td2": 0.0}, status="runnable",
     validity="Ar/O2 CCP near x(O2) 0.2 and 0.1-1 Torr; the transport is for x(O2) = 0.2.",
     provenance="PlasmaChemistry/mechanisms/ar_o2/mk_aro2.py and argon_gec, build/make_set.py (in argon_gec/build)")
print(len(rows), len(rows2 + rec))
