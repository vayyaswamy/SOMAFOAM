"""make_mechanism.py: the CO2 mechanism of Wang, Bai, Zhang, Sun and Zhang 2022, Vacuum 203 111200
(doi:10.1016/j.vacuum.2022.111200), Tables 1 to 7, in the CSV format of mechanisms/co2_splitting.

Run tools/make_tables.py first (writes boltzmann/co2_T210.npz), then this script. notes.md gives every source and choice.

Writes
  species.csv               the 26 species of their Table 1 with the energies of their Table 2 and the transport data
  mechanism.csv             every reaction of their Tables 3 to 7, families expanded
  boltzmann/rates/<id>.dat  electron rate tables, columns E/N [Td], mean energy [eV], k [m3/s]
  boltzmann/electrons.dat   E/N, mean energy, muN, DN, elastic power Pel, nu/N
  tables/<id>.dat           k(Tg) tables of the Table 7 rates, Tg from 100 to 1500 K in 1 K steps, k [m3/s]

Columns as mechanism_vib.csv of co2_splitting. Rate forms: electron_table: table; electron_Te: k = A_SI Te[eV]^bTe
(Tg/300)^b; neutral / three_body: k = A_SI (Tg/300)^b exp(-C_K/Tg), three-body A in m6/s with the third body written
explicitly in the reaction; vib_table: k(Tg) from the table file.
Status: P = as printed in the paper; A = not printed, assumed from the cited literature (notes.md section 5);
M = not printed and the cited data could not be obtained, row kept without a rate.
"""
import csv, math, os, sys, numpy as np

H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H + "/tools")
import boltz2t as b

KB = 1.380649e-23; QE = 1.602176634e-19
CM3, CM6 = 1e-6, 1e-12
TGRID = np.arange(100.0, 1500.0 + 0.5, 1.0)
W = "Wang et al. 2022 Vacuum 203 111200 "
def src(tab, rid): return W + "Table %d, %s" % (tab, rid)

# ---------------------------------------------------------------- species (Table 1) and energies (Table 2)
SYM = ["va", "vb", "vc", "v1a"]; ASY = list(range(1, 9))
E2 = dict(CO2e1=7.0, CO2va=0.08, CO2vb=0.17, CO2vc=0.25, CO2v1a=0.33, CO2v1=0.29, CO2v2=0.58, CO2v3=0.86, CO2v4=1.14,
          CO2v5=1.43, CO2v6=1.70, CO2v7=1.97, CO2v8=2.24)
EV = {0: 0.0, **{i: E2["CO2v%d" % i] for i in ASY}}
def vs(i): return "CO2" if i == 0 else "CO2v%d" % i
SPEC = ["electron", "CO2p", "O2p", "Om", "O2m", "CO3m", "CO4m", "C", "O", "CO", "O2", "O3", "CO2", "CO2e1"] + \
       ["CO2" + s for s in SYM] + ["CO2v%d" % i for i in ASY]
MASS = dict(electron=5.48579909e-4, CO2=44.0095, CO=28.0101, O=15.9994, O2=31.9988, O3=47.9982, C=12.0107,
            CO2p=44.0090, O2p=31.9983, Om=15.9999, O2m=31.9993, CO3m=60.0094, CO4m=76.0088)
COMP = dict(electron="", CO2="C:1 O:2", CO="C:1 O:1", O="O:1", O2="O:2", O3="O:3", C="C:1", CO2p="C:1 O:2", O2p="O:2",
            Om="O:1", O2m="O:2", CO3m="C:1 O:3", CO4m="C:1 O:4")
CHG = dict(electron=-1, CO2p=1, O2p=1, Om=-1, O2m=-1, CO3m=-1, CO4m=-1)
for s in E2: MASS[s] = MASS["CO2"]; COMP[s] = COMP["CO2"]

# ---------------------------------------------------------------- electron rates from the stored EEDFs
NPZ = np.load(H + "/boltzmann/co2_T210.npz", allow_pickle=True)
LAB = list(NPZ["labels"]); KT = NPZ["k"]; ENG, MEAN = NPZ["EN"], NPZ["mean"]
os.makedirs(H + "/boltzmann/rates", exist_ok=True); os.makedirs(H + "/tables", exist_ok=True)
XS = {}
for f in ("IST-Lisbon_CO2.txt", "IST-Lisbon_CO.txt", "IST-Lisbon_O2.txt"):
    for p in b.read_lxcat(H + "/lxcat/" + f): XS[f.split("_")[1].split(".")[0] + "|" + p["process"]] = p
def P(key): return XS[key]
def k_lab(label): return KT[LAB.index(label)]


def k_xs(E, s, shift=0.0):
    """rate of sigma(eps + shift) on the stored EEDFs (shift > 0 lowers the threshold by shift)."""
    out = []
    for u, F in zip(NPZ["u"], NPZ["F0"]):
        u = np.asarray(u, float); F = np.asarray(F, float); du = u[1] - u[0]
        out.append(b.GAM*np.sum(u*np.interp(u + shift, E, s, left=0, right=s[-1])*F)*du)
    return np.array(out)


def write_rate(rid, k):
    np.savetxt(H + "/boltzmann/rates/%s.dat" % rid, np.c_[ENG, MEAN, np.maximum(k, 0)], fmt="%.6e",
               header="E/N[Td] mean_energy[eV] k[m3/s]  two-term EEDF of pure CO2 at Tg 210 K, boltzmann/co2_T210.npz")
    return "boltzmann/rates/%s.dat" % rid


ROWS = []
def add(rid, typ, eq, tab, A="", bb="", C="", tb="", el="", lx="", st="P", notes="", bTe="", table="", pid=None):
    ROWS.append(dict(id=rid, type=typ, reaction=eq, A_SI=A, b=bb, C_K=C, temperature_variable="Tg", third_body=tb,
                     energy_loss_eV=el, lxcat_process=lx, branching=1, source=src(tab, pid or rid), status=st, notes=notes,
                     bTe=bTe, table=table, heat_eV=0.0, printed=pid or rid, tab=tab))

IST = "IST-Lisbon CO2 (Grofulovic et al. 2016 [55]; file of LoKI-GM b93c971, LXCat header 2 Jul 2026)"
ISTCO = "IST-Lisbon CO (Ogloblina et al. 2019 [57])"
ISTO2 = "IST-Lisbon O2 (IST group successor of Gousset et al. 1991 [56])"
c = "CO2|"
L = dict(v010=c + "E + CO2 <-> E + CO2(v=010), Excitation", v020=c + "E + CO2 -> E + CO2(v=020), Excitation",
         v100=c + "E + CO2 -> E + CO2(v=100), Excitation", v030=c + "E + CO2 -> E + CO2(v=030+110), Excitation",
         v001=c + "E + CO2 -> E + CO2(v=001), Excitation", v040=c + "E + CO2 -> E + CO2(v=040+120+011), Excitation",
         e1=c + "E + CO2 -> E + CO2(e1), Excitation", d7=c + "E + CO2 -> E + CO(X) + O(1D), Excitation",
         d105=c + "E + CO2 -> E + CO(a3P) + O(3P), Excitation", ion=c + "E + CO2 -> E + E + CO2(+,X), Ionization",
         att=c + "E + CO2 -> CO(X) + O(-,X), Attachment", el=c + "E + CO2 -> E + CO2, Elastic")
def pr(lab): return P(lab.replace("CO2|", "CO2|", 1))

# --- Table 3 ---------------------------------------------------------------------------------------------------
# X01 elastic: momentum-transfer rate coefficient k_m = gamma int u sigma_m F0 du, the k_el of their eq (4)
pel = P(L["el"]); kel = k_xs(pel["E"], pel["s"])
add("X01", "electron_table", "electron + CO2 -> electron + CO2", 3, lx="E + CO2 -> E + CO2, Elastic", table=write_rate("X01", kel),
    notes="Elastic momentum-transfer rate k_el [m3/s]; enters eq (4) as 3 (me/mg) k_el kB (Te - Tg), not as a fixed energy loss. "
          "Note a: same cross section for CO2vi and CO2e1, i.e. all CO2 states count in the elastic loss.")
grp = dict(va=(["v010"], 0.08), vb=(["v020", "v100"], 0.17), vc=(["v030"], 0.25), v1a=(["v040"], 0.33))
for x, (ls, e) in grp.items():
    add("X02" + x, "electron_table", "electron + CO2 -> electron + CO2" + x, 3, el=e, lx="; ".join(P(L[l])["process"] for l in ls),
        table=write_rate("X02" + x, sum(k_lab(L[l]) for l in ls)), pid="X02x (x = %s)" % x,
        notes="Excitation only; no superelastic row because none is printed. Energy loss from Table 2.")
s01 = P(L["v001"]); E01 = EV[1]
def fridman(n, m):
    return math.exp(-0.5*(m - n - 1))*k_xs(s01["E"], s01["s"], shift=E01 - (EV[m] - EV[n]))
add("X03_1", "electron_table", "electron + CO2 -> electron + CO2v1", 3, el=EV[1], lx=s01["process"], table=write_rate("X03_1", k_lab(L["v001"])),
    pid="X03i (i = 1)", notes="IST-Lisbon (001) cross section.")
for i in range(2, 9):
    add("X03_%d" % i, "electron_table", "electron + CO2 -> electron + CO2v%d" % i, 3, el=EV[i], lx="(001) scaled by eq (11)",
        table=write_rate("X03_%d" % i, fridman(0, i)), pid="X03i (i = %d)" % i,
        notes="Eq (11), alpha 0.5, beta 0: exp(-0.5 (%d - 1)) sigma01(eps + %.2f - %.2f), Table 2 energies." % (i, E01, EV[i]))
for i in range(1, 8):
    add("X04_%d" % i, "electron_table", "electron + CO2v%d -> electron + CO2v%d" % (i, i + 1), 3, el=round(EV[i + 1] - EV[i], 4),
        lx="(001) scaled by eq (11)", table=write_rate("X04_%d" % i, fridman(i, i + 1)), pid="X04i (i = %d)" % i,
        notes="Eq (11) with m - n - 1 = 0: sigma01(eps + %.2f - %.2f)." % (E01, EV[i + 1] - EV[i]))
k7 = k_lab(L["e1"]) + k_lab(L["d7"])
add("X05", "electron_table", "electron + CO2 -> electron + CO2e1", 3, el=7.0, st="A", lx="E + CO2(e1) + E + CO(X) + O(1D), both 7 eV",
    table=write_rate("X05", k7), notes="ASSUMED: the whole 7 eV Phelps cross section, rebuilt as the sum of the 85 %% CO2(e1) and 15 %% "
    "CO+O(1D) channels of the 2025 IST-Lisbon file, i.e. the single 7 eV CO2(e1) process of the 2016-2022 IST-Lisbon set (notes 5.2).")
kion = k_lab(L["ion"])
add("X06", "electron_table", "electron + CO2 -> electron + electron + CO2p", 3, el=13.8, lx=P(L["ion"])["process"], table=write_rate("X06", kion),
    notes="Itikawa total ionization in the IST-Lisbon set, threshold 13.8 eV.")
VALL = ["CO2" + x for x in SYM] + ["CO2v%d" % i for i in ASY]
for v in VALL:
    fam = "X07" if v[3:] in SYM else "X08"; idx = v[3:] if fam == "X07" else v[4:]
    add(fam + "_" + v[3:], "electron_table", "electron + %s -> electron + electron + CO2p" % v, 3, el=13.8, table="boltzmann/rates/X06.dat",
        lx="as X06", pid="%s%s (%s = %s)" % (fam, "x" if fam == "X07" else "i", "x" if fam == "X07" else "i", idx),
        notes="Note c: same cross section as the ground state, so the X06 rate and its 13.8 eV loss.")
ELION = 13.777    # CO2 ionization potential, NIST Webbook
f10 = (ELION/7.0)**2
add("X09", "electron_table", "electron + CO2e1 -> electron + electron + CO2p", 3, el=round(13.8 - 7.0, 3), st="A", lx="X06 times eq (10) factor",
    table=write_rate("X09", kion*f10), notes="ASSUMED: eq (10) k = k(X06) (El/Ee)^2 with El = 13.777 eV ionization potential and "
    "Ee = 7.0 eV excitation energy, factor %.4f; energy loss lowered by 7.0 eV (note d) (notes 5.4)." % f10)
pd = P(L["d105"]); k105 = k_lab(L["d105"])
add("X10", "electron_table", "electron + CO2 -> electron + CO + O", 3, el=10.5, st="A", lx=pd["process"], table=write_rate("X10", k105),
    notes="ASSUMED: the 10.5 eV process of the IST-Lisbon set, labelled CO(a3P) + O(3P) in the 2025 file, products taken as ground "
          "states since CO(a) is not a species (notes 5.2).")
for v in VALL:
    fam = "X11" if v[3:] in SYM else "X12"; idx = v[3:] if fam == "X11" else v[4:]; e = E2[v]
    add(fam + "_" + v[3:], "electron_table", "electron + %s -> electron + CO + O" % v, 3, el=round(10.5 - e, 4), st="A",
        lx="X10 cross section shifted by -Ev", table=write_rate(fam + "_" + v[3:], k_xs(pd["E"], pd["s"], shift=e)),
        pid="%s%s (%s = %s)" % (fam, "x" if fam == "X11" else "i", "x" if fam == "X11" else "i", idx),
        notes="Note e: threshold lowered by Ev = %.2f eV (Table 2). Status A only because the X10 mapping is assumed." % e)
add("X13", "electron_table", "electron + CO2e1 -> electron + CO + O", 3, el=round(10.5 - 7.0, 3), st="A", lx="X10 times eq (10) factor",
    table=write_rate("X13", k105*f10), notes="ASSUMED: eq (10) k = k(X10) (13.777/7.0)^2; energy loss lowered by 7.0 eV (note d) (notes 5.4).")
pa = P(L["att"]); katt = k_lab(L["att"])
add("X14", "electron_table", "electron + CO2 -> CO + Om", 3, lx=pa["process"], table=write_rate("X14", katt))
for v in VALL:
    fam = "X15" if v[3:] in SYM else "X16"; idx = v[3:] if fam == "X15" else v[4:]; e = E2[v]
    add(fam + "_" + v[3:], "electron_table", "electron + %s -> CO + Om" % v, 3, lx="X14 cross section shifted by -Ev",
        table=write_rate(fam + "_" + v[3:], k_xs(pa["E"], pa["s"], shift=e)),
        pid="%s%s (%s = %s)" % (fam, "x" if fam == "X15" else "i", "x" if fam == "X15" else "i", idx),
        notes="Note e: threshold lowered by Ev = %.2f eV (Table 2)." % e)
add("X17", "electron_table", "electron + CO2e1 -> CO + Om", 3, st="A", lx="as X14", table="boltzmann/rates/X14.dat",
    notes="ASSUMED: note c (same cross section as the ground state) taken over the general eq (10) statement, so k = k(X14) (notes 5.4).")
# O2 and CO as trace targets with the CO2 EEDF
def tr(key): return k_lab(key)
o2a, o2b = "IST-Lisbon_O2.txt|E + O2 -> E + O(3P)+O(3P), Excitation", "IST-Lisbon_O2.txt|E + O2 -> E + O(3P)+O(1D), Excitation"
add("X18a", "electron_table", "electron + O2 -> electron + O + O", 3, el=6.0, st="A", lx=o2a.split("|")[1], table=write_rate("X18a", tr(o2a)),
    pid="X18", notes="ASSUMED: [56] Gousset 1991 taken as its IST-Lisbon O2 successor; X18 = both IST dissociation channels, 6.0 eV part (notes 5.3).")
add("X18b", "electron_table", "electron + O2 -> electron + O + O", 3, el=8.4, st="A", lx=o2b.split("|")[1], table=write_rate("X18b", tr(o2b)),
    pid="X18", notes="ASSUMED: 8.4 eV O(3P)+O(1D) channel of X18, O(1D) taken as O since it is not a species (notes 5.3).")
add("X19", "electron_table", "electron + O2 -> O + Om", 3, st="A", lx="E + O2 -> O- + O, Attachment",
    table=write_rate("X19", tr("IST-Lisbon_O2.txt|E + O2 -> O- + O, Attachment")), notes="ASSUMED: IST-Lisbon O2 for [56] (notes 5.3).")
add("X20", "electron_table", "electron + O2 -> electron + electron + O2p", 3, el=12.1, st="A", lx="E + O2 -> E + E + O2+, Ionization",
    table=write_rate("X20", tr("IST-Lisbon_O2.txt|E + O2 -> E + E + O2+, Ionization")), notes="ASSUMED: IST-Lisbon O2 for [56] (notes 5.3).")
add("X21", "electron_table", "electron + CO -> C + Om", 3, lx="E + CO -> C(X) + O(-,gnd), Attachment",
    table=write_rate("X21", tr("IST-Lisbon_CO.txt|E + CO -> C(X) + O(-,gnd), Attachment")), notes=ISTCO + ", the set cited as [57].")
add("X22", "electron_table", "electron + CO -> electron + C + O", 3, el=11.1, lx="E + CO -> E + C(X) + O(3P), Excitation",
    table=write_rate("X22", tr("IST-Lisbon_CO.txt|E + CO -> E + C(X) + O(3P), Excitation")), notes=ISTCO + ", the set cited as [57].")
# X23-X26: the cited cross sections [58] Matejcik 1997 and [59] Eliasson 1986 were not available; substitutes (notes 5.3)
K92 = "Kossyi et al. 1992 PSST 1 207 eq. (%d), as used in mechanisms/ozone_O2N2"
add("X23", "electron_Te", "electron + O3 -> O2 + Om", 3, A=1e-11*CM3, bTe=0, bb=0, st="A",
    notes="ASSUMED SUBSTITUTE, not the cited [58]: constant 1e-11 cm3/s of " + K92 % 51 + " (notes 5.3).")
add("X24", "electron_Te", "electron + O3 -> O2m + O", 3, A=1e-9*CM3, bTe=0, bb=0, st="A",
    notes="ASSUMED SUBSTITUTE, not the cited [58]: constant 1e-9 cm3/s of " + K92 % 50 + ", which that source treats as an upper estimate (notes 5.3).")
po3 = b.read_lxcat(H + "/lxcat/IST-Lisbon_O3_extra.txt")[0]
add("X25", "electron_table", "electron + O3 -> electron + O + O2", 3, el=po3["param"], st="A", lx=po3["process"],
    table=write_rate("X25", k_xs(po3["E"], po3["s"])),
    notes="ASSUMED SUBSTITUTE, not the cited [59]: Gousset et al. 1991 cross section of the IST-Lisbon O3 file (copied from mechanisms/ozone_O2N2/lxcat), "
          "on the CO2 EEDF. Printed as 'e + O3 -> O + O2 + O', which is unbalanced, written as dissociation (notes 5.3).")
add("X26", "electron_table", "electron + O3 -> electron + electron + O2p + O", 3, el=13.0, st="A", lx="none",
    table=write_rate("X26", 0*ENG),
    notes="ASSUMED: rate set to zero because no cross section of [59] or any substitute was available locally; the row is kept so that the "
          "count matches the paper, and its 13.0 eV energy loss is a placeholder with no effect at k = 0 (notes 5.3).")

# --- Table 4 ---------------------------------------------------------------------------------------------------
add("E01", "electron_Te", "electron + CO2p -> CO + O", 4, A=2.0e-5*CM3/300, bTe=-0.5, bb=-1,
    notes="Printed 2.0e-5 Te^-0.5 Tg^-1 cm3/s (Te in eV, Tg in K), kept as printed: A_SI = 2.0e-11/300 with (Tg/300)^-1.")
add("E02", "electron_Te", "electron + CO2p -> C + O2", 4, A=3.94e-7*CM3, bTe=-0.4, bb=0, notes="Printed 3.94e-7 Te^-0.4 cm3/s.")
add("E03", "electron_Te", "electron + O2p -> O + O", 4, A=6.0e-7*CM3*300**-0.5, bTe=-0.5, bb=-0.5, notes="Printed 6.0e-7 Te^-0.5 Tg^-0.5 cm3/s.")
add("E04", "three_body", "electron + O2p + CO2 -> O2 + CO2", 4, A=1.0e-26*CM6, bb=0, C=0, tb="CO2", notes="Printed 1.0e-26 cm6/s.")
for x in ("va", "vb"):
    add("E05" + x, "three_body", "electron + O2p + CO2%s -> O2 + CO2%s" % (x, x), 4, A=1.0e-26*CM6, bb=0, C=0, tb="CO2" + x,
        pid="E05x (x = %s)" % x, notes="Printed 1.0e-26 cm6/s.")
add("E06", "three_body", "electron + O2 + CO2 -> O2m + CO2", 4, A=2.2e-29*CM6, bb=-1.5, C=600, tb="CO2",
    notes="Printed 2.2e-29 (300/Tg)^1.5 exp(-600/Tg) cm6/s.")
add("E07", "three_body", "electron + O2 + CO2va -> O2m + CO2va", 4, A=2.2e-29*CM6, bb=-1.5, C=600, tb="CO2va",
    notes="Printed 2.2e-29 (300/Tg)^1.5 exp(-600/Tg) cm6/s.")

# --- Table 5 ---------------------------------------------------------------------------------------------------
def n2(rid, eq, k, bb=0, C=0, pid=None, note=""):
    add(rid, "neutral", eq, 5, A=k*CM3, bb=bb, C=C, pid=pid, notes=note or "Printed %.4g cm3/s%s." % (k, "" if not bb else " (300/Tg)^%g" % -bb))
def n3(rid, eq, k, tb, pid=None):
    add(rid, "three_body", eq, 5, A=k*CM6, bb=0, C=0, tb=tb, pid=pid, notes="Printed %.4g cm6/s." % k)
n2("I01", "Om + O2p -> O2 + O", 2.6e-8, bb=-0.44); n2("I02", "Om + O2p -> O + O + O", 4.2e-7, bb=-0.44)
n2("I03", "Om + CO2p -> O + CO2", 1.0e-7); n2("I04", "Om + O -> O2 + electron", 2.3e-10)
n2("I05", "Om + O2 -> electron + O + O2", 6.9e-10); n2("I06", "Om + O3 -> O2 + O2 + electron", 3.0e-10)
n2("I07", "Om + C -> CO + electron", 5.0e-10); n2("I08", "Om + CO -> CO2 + electron", 5.5e-10)
n2("I09", "Om + CO2 -> O + CO2 + electron", 4.0e-12)
for x in SYM: n2("I10" + x, "Om + CO2%s -> O + CO2%s + electron" % (x, x), 4.0e-12, pid="I10x (x = %s)" % x)
for i in range(1, 8): n2("I11_%d" % i, "Om + CO2v%d -> O + CO2v%d + electron" % (i, i), 4.0e-12, pid="I11i (i = %d)" % i)
n3("I12", "Om + CO2 + O2 -> CO3m + O2", 3.1e-28, "O2"); n3("I13", "Om + CO2 + CO -> CO3m + CO", 1.5e-28, "CO")
n3("I14", "Om + CO2 + CO2 -> CO3m + CO2", 9.0e-29, "CO2"); n3("I15", "Om + CO2e1 + CO2 -> CO3m + CO2", 9.0e-29, "CO2")
for x in SYM: n3("I16" + x, "Om + CO2%s + CO2 -> CO3m + CO2" % x, 9.0e-29, "CO2", pid="I16x (x = %s)" % x)
for i in ASY: n3("I17_%d" % i, "Om + CO2v%d + CO2 -> CO3m + CO2" % i, 9.0e-29, "CO2", pid="I17i (i = %d)" % i)
n3("I18", "Om + CO2e1 + CO2 -> CO3m + CO2e1", 9.0e-29, "CO2e1")
for x in SYM: n3("I19" + x, "Om + CO2%s + CO2 -> CO3m + CO2%s" % (x, x), 9.0e-29, "CO2" + x, pid="I19x (x = %s)" % x)
for i in ASY: n3("I20_%d" % i, "Om + CO2v%d + CO2 -> CO3m + CO2v%d" % (i, i), 9.0e-29, "CO2v%d" % i, pid="I20i (i = %d)" % i)
n2("I21", "O2m + CO2p -> CO + O2 + O", 6.0e-7); n2("I22", "O2m + O -> O2 + Om", 3.31e-10); n2("I23", "O2m + O -> O3 + electron", 3.3e-10)
n3("I24", "O2m + CO2 + O2 -> CO4m + O2", 4.7e-29, "O2"); n3("I25", "O2m + CO2 + CO2 -> CO4m + CO2", 1.0e-29, "CO2")
n3("I26", "O2m + CO2e1 + CO2 -> CO4m + CO2", 1.0e-29, "CO2")
for x in SYM: n3("I27" + x, "O2m + CO2%s + CO2 -> CO4m + CO2" % x, 1.0e-29, "CO2", pid="I27x (x = %s)" % x)
for i in range(1, 8): n3("I28_%d" % i, "O2m + CO2v%d + CO2 -> CO4m + CO2" % i, 1.0e-29, "CO2", pid="I28i (i = %d)" % i)
for x in SYM: n3("I29" + x, "O2m + CO2%s + CO2 -> CO4m + CO2%s" % (x, x), 1.0e-29, "CO2" + x, pid="I29x (x = %s)" % x)
for i in range(1, 8): n3("I30_%d" % i, "O2m + CO2v%d + CO2 -> CO4m + CO2v%d" % (i, i), 1.0e-29, "CO2v%d" % i, pid="I30i (i = %d)" % i)
n2("I31", "O2p + O2m -> O2 + O2", 2.01e-7, bb=-0.5); n2("I32", "O2p + O2m -> O2 + O + O", 4.2e-7)
n2("I33", "O2p + CO4m -> CO2 + O2 + O2", 3.0e-7); n2("I34", "CO2p + O -> O2p + CO", 1.638e-10)
n2("I35", "CO2p + O2 -> O2p + CO2", 6.4e-11); n2("I36", "CO3m + CO -> CO2 + CO2 + electron", 5.0e-13)
n2("I37", "CO3m + CO2p -> CO2 + CO2 + O", 5.0e-7); n2("I38", "CO3m + O -> CO2 + O2m", 8.0e-11)
n2("I39", "CO3m + O2p -> CO2 + O2 + O", 3.0e-7); n2("I40", "CO4m + CO2p -> CO2 + CO2 + O2", 5.0e-7)
n2("I41", "CO4m + O -> CO3m + O2", 1.1e-10); n2("I42", "CO4m + O -> CO2 + O2 + Om", 1.4e-11)

# --- Table 6 ---------------------------------------------------------------------------------------------------
def r2(rid, eq, k, pid=None): add(rid, "neutral", eq, 6, A=k*CM3, bb=0, C=0, pid=pid, notes="Printed %.3g cm3/s." % k)
r2("R01", "CO2 + C -> CO + CO", 1.0e-15); r2("R02", "CO2e1 + C -> CO + CO", 1.0e-15)
for x in SYM: r2("R03" + x, "CO2%s + C -> CO + CO" % x, 1.0e-15, pid="R03x (x = %s)" % x)
for i in ASY: r2("R04_%d" % i, "CO2v%d + C -> CO + CO" % i, 1.0e-15, pid="R04i (i = %d)" % i)
r2("R05", "O2 + C -> O + CO", 3.0e-11)
add("R06", "three_body", "O + O2 + CO2 -> O3 + CO2", 6, A=1.7e-30*CM6*300**-1.2, bb=-1.2, C=0, tb="CO2",
    notes="Printed 1.7e-30 Tg^-1.2 cm6/s = A_SI (Tg/300)^-1.2 with A_SI = 1.7e-42 x 300^-1.2.")
for x in ("va", "vb"):
    add("R07" + x, "three_body", "O + O2 + CO2%s -> O3 + CO2%s" % (x, x), 6, A=1.7e-30*CM6*300**-1.2, bb=-1.2, C=0, tb="CO2" + x,
        pid="R07x (x = %s)" % x, notes="Printed 1.7e-30 Tg^-1.2 cm6/s; reaction printed with CO2vi while the index is x = a, b.")
add("R08", "three_body", "O + O + CO2 -> O2 + CO2", 6, A=3.81e-30*CM6/300, bb=-1, C=170, tb="CO2",
    notes="Printed 3.81e-30 Tg^-1 exp(-170/Tg) cm6/s.")

# --- Table 7: vib tables on a 1 K grid -------------------------------------------------------------------------
def kz(A, B, C, T): return A*np.exp(-B*T**(-1/3) + C*T**(-2/3))*CM3     # printed form A exp(-B Tg^-1/3 + C Tg^-2/3), cm3/s
def vt(rid, eq, k, pid, note, st="P", tb=""):
    np.savetxt(H + "/tables/%s.dat" % rid, np.c_[TGRID, k], fmt="%.6e", header="Tg[K] k[m3/s]  %s" % eq)
    add(rid, "vib_table", eq, 7, table="tables/%s.dat" % rid, pid=pid, st=st, tb=tb,
        notes=note + " Written as a k(Tg) table on 100-1500 K in 1 K steps because the CSV forms cannot express it.")
FA = dict(CO2=1.0, CO=0.7, O2=0.7); FB = dict(CO2=1.0, CO=0.3, O2=0.4)
for rid, up, lo, (A, B_, C_), fac, nt in (("V01", "CO2va", "CO2", (7.14e-8, 177, 451), FA, "a"), ("V02", "CO2vb", "CO2va", (1.438e-7, 177, 451), FA, "a"),
                                         ("V03", "CO2vc", "CO2vb", (2.897e-7, 177, 451), FA, "a"), ("V04", "CO2v1a", "CO2v1", (7.14e-8, 177, 451), FA, "a"),
                                         ("V05", "CO2v1", "CO2vc", (1.43e-5, 252, 685), FB, "b")):
    for M in ("CO2", "CO", "O2"):
        vt("%s_%s" % (rid, M), "%s + %s -> %s + %s" % (up, M, lo, M), kz(A, B_, C_, TGRID)*fac[M], "%s (M = %s)" % (rid, M),
           "Printed %.4g exp(-%g Tg^-1/3 + %g Tg^-2/3) cm3/s times %.1f (note %s, M = %s)." % (A, B_, C_, fac[M], nt, M))
# V06: SSH scaling of Kozak and Bogaerts 2014 [25] from V2a and V2b (notes 5.1)
def Ffun(g): return 0.5*(3 - np.exp(-2*g/3))*np.exp(-2*g/3)
def gam(dE, mu, r0, T): return 0.32*dE*QE/KB/(17.5/r0)*np.sqrt(mu/T)
def Z(n, xe): return n*(1 - xe)/(1 - n*xe)
MU, R0 = 44.0095/2, 3.94
V2 = dict(a=(0.425, 407, 824, 3.7e-3), b=(0.857, 404, 1096, 1.0e-3))
# 2026-12-10: the former scaling put E_i - E_(i-1) into gamma and normalised by E_1, which was wrong; the per-level rate of
# the Koelman et al. 2017 deck (mechanisms/co2_splitting/kozak_deck), channels a and b only as V06 of Table 7 states
_DECK = {}
for _r in csv.DictReader(open(H + "/../co2_splitting/kozak_deck/kozak_perlevel_plasimo2016.csv")):
    _DECK.setdefault(_r["reaction"], []).append(_r)
def deck_k(reaction, terms):
    tot = 0*TGRID
    for r in _DECK[reaction]:
        if int(r["term"]) not in terms: continue
        base = eval(r["base_rate_cm3s"], {"__builtins__": {}}, {"exp": np.exp, "Tg_K": TGRID})
        g = lambda dE: 0.32*dE*11604.5/float(r["alpha_per_A"])*np.sqrt(float(r["mu_amu"])/TGRID)
        tot = tot + 1e-6*base*float(r["partner_factor"])*float(r["Z_n"])*Ffun(g(float(r["dE_n_eV"])))/Ffun(g(float(r["dE_1_eV"])))
    return tot
for i in range(2, 9):
    k = deck_k("CO2[v%02d] + CO2 -> CO2[v%02d] + CO2" % (i, i - 1), (1, 2))
    vt("V06_%d" % i, "CO2v%d + M -> CO2v%d + M" % (i, i - 1), k, "V06 (i = %d)" % i, st="A", tb="M",
       note="ASSUMED (notes 5.1, corrected 2026-12-10): channels V2a and V2b of the Koelman et al. 2017 deck of the Kozak and Bogaerts scheme [25], defect of each channel to its mixed product state; formerly "
            "V2a 0.425 exp(-407,824) and V2b 0.857 exp(-404,1096) cm3/s, SSH eq (8) gamma = 0.32 dE/alpha (mu/Tg)^0.5, alpha = 17.5/3.94, "
            "mu 22.0 amu, dE_i = %.2f eV, dE_1 = 0.29 eV (Table 2). M = total gas density with factor 1." % (EV[i] - EV[i - 1]))
vt("V07", "CO2vb + CO2 -> CO2 + CO2", kz(1.071e-9, 137, 0, TGRID), "V07i", "Printed 1.071e-9 exp(-137 Tg^-1/3) cm3/s; printed id 'V07i' has no index range.")
for rid, eq, (A, B_, C_) in (("V08", "CO2v1a + CO2 -> CO2vc + CO2", (8.57e-1, 404, 1096)), ("V09", "CO2v1 + CO2 -> CO2vb + CO2", (8.57e-1, 404, 1096)),
                             ("V10", "CO2vb + CO2 -> CO2va + CO2va", (2.157e-9, 88, 233)), ("V11", "CO2vc + CO2 -> CO2va + CO2vb", (5.305e-9, 88, 233)),
                             ("V12", "CO2vc + CO2 -> CO2vb + CO2vb", (5.305e-9, 88, 233)), ("V13", "CO2v1a + CO2 -> CO2v1 + CO2va", (1.071e-9, 87.7, 230)),
                             ("V14", "CO2v1a + CO2va -> CO2v1 + CO2vb", (2.157e-9, 88, 233)), ("V15", "CO2v1a + CO2vb -> CO2v1 + CO2vc", (4.344e-9, 88, 233)),
                             ("V16", "CO2v1 + CO2 -> CO2va + CO2vb", (1.06e-5, 242, 633)), ("V17", "CO2v2 + CO2 -> CO2v1a + CO2vb", (4.299e-5, 241, 637))):
    vt(rid, eq, kz(A, B_, C_, TGRID), rid, "Printed %.4g exp(-%g Tg^-1/3 + %g Tg^-2/3) cm3/s." % (A, B_, C_))
for fam, part in (("V18", "va"), ("V19", "vb")):
    for i in range(2, 9):
        vt("%s_%d" % (fam, i), "CO2v%d + CO2 -> CO2v%d + CO2%s" % (i, i - 1, part), kz(2.03e-5, 242, 633, TGRID), "%si (i = %d)" % (fam, i),
           "Printed 2.03e-5 exp(-242 Tg^-1/3 + 633 Tg^-2/3) cm3/s, the same for every i.")
for i in range(1, 7):
    for j in range(3, 9):
        if j < i + 2: continue
        vt("V20_%d_%d" % (i, j), "CO2v%d + CO2v%d -> CO2v%d + CO2v%d" % (i, j, i + 1, j - 1), kz(1.453e-11, -22.1, -40.3, TGRID),
           "V20ij (i = %d, j = %d)" % (i, j), "Printed 1.453e-11 exp(22.1 Tg^-1/3 - 40.3 Tg^-2/3) cm3/s, the same for every i, j.")
VV = {0: (1.453e-11, 22.1, 40.3), 1: (2.927e-11, 21.4, 53), 2: (4.825e-11, 20.1, 65), 3: (7.199e-11, 18.4, 76)}
n = 21; vlist = []
for i in range(1, 8):
    for j in range(i, 8):
        if i == 1 and j > 4: continue
        if j - i > 3: continue
        vlist.append((i, j))
assert len(vlist) == 22
for (i, j) in vlist:
    A, Bp, Cp = VV[j - i]
    vt("V%02d" % n, "%s + %s -> %s + %s" % (vs(i), vs(j), vs(i - 1), vs(j + 1)), kz(A, -Bp, -Cp, TGRID), "V%02d" % n,
       "Printed %.4g exp(%g Tg^-1/3 - %g Tg^-2/3) cm3/s." % (A, Bp, Cp)); n += 1

# Reverse of every Table 7 row by detailed balance (status A). Table 7 prints one-way arrows and does not mention reverse
# processes; the vibrational scheme is that of Kozak and Bogaerts 2014 [25], where every V-T and V-V reverse rate follows
# from detailed balance, k_r = k_f (prod_reactants g / prod_products g) exp(-dE/(kB Tg)), dE = E(reactants) - E(products)
# with the level energies of Table 2. Lumped degeneracies as mechanisms/co2_splitting (Koelman et al. 2017): va 1, vb 3,
# vc 3, v1a 6, asymmetric levels 1. Where the reverse direction is itself printed as a row, both printed rows are kept
# and no reverse is added.
GDEG = dict(CO2va=1, CO2vb=3, CO2vc=3, CO2v1a=6)
def _side(s): return sorted(t.strip() for t in s.split(" + "))
def _dE(R):
    L_, R_ = R["reaction"].split(" -> ")
    return sum(E2.get(s, 0.0) for s in _side(L_)) - sum(E2.get(s, 0.0) for s in _side(R_))
_t7 = [R for R in ROWS if R["tab"] == 7]
_key = lambda R: (tuple(_side(R["reaction"].split(" -> ")[0])), tuple(_side(R["reaction"].split(" -> ")[1])))
_bykey = {_key(R): R for R in _t7}
# Pairs printed in both directions (18 V20 rows against rows V25 to V42): their printed ratios departed from detailed
# balance by up to a factor of three at 210 K (check/vib_bench.py, Treanor test), so the exothermic row is kept as printed
# and the endothermic one is replaced by its detailed-balance reverse; for dE = 0 the V21-V42 row is kept.
DROP = set()
for R in _t7:
    k_ = _key(R); rk = (k_[1], k_[0])
    if rk in _bykey and id(R) not in DROP and id(_bykey[rk]) not in DROP:
        S_ = _bykey[rk]; d = _dE(R)
        if abs(d) < 1e-12: DROP.add(id(R) if R["id"].startswith("V20") else id(S_))
        else: DROP.add(id(R) if d < 0 else id(S_))
DROPPED = [R["id"] for R in ROWS if id(R) in DROP]
ROWS[:] = [R for R in ROWS if id(R) not in DROP]
_t7 = [R for R in ROWS if R["tab"] == 7]
NREV = 0; NSKIP = len(DROPPED)
for R in _t7:
    L_, R_ = R["reaction"].split(" -> ")
    lt, rt = _side(L_), _side(R_)
    dE = sum(E2.get(s, 0.0) for s in lt) - sum(E2.get(s, 0.0) for s in rt)
    gl = np.prod([GDEG.get(s, 1) for s in lt]); gr = np.prod([GDEG.get(s, 1) for s in rt])
    kf = np.loadtxt(H + "/" + R["table"])[:, 1]
    kr = kf*(gl/gr)*np.exp(-dE*QE/(KB*TGRID))
    rid = R["id"] + "r"
    np.savetxt(H + "/tables/%s.dat" % rid, np.c_[TGRID, kr], fmt="%.6e", header="Tg[K] k[m3/s]  %s -> %s, detailed balance of %s" % (R_, L_, R["id"]))
    add(rid, "vib_table", "%s -> %s" % (R_, L_), 7, table="tables/%s.dat" % rid, pid=R["printed"], st="A", tb=R["third_body"],
        notes="ASSUMED reverse by detailed balance as Kozak and Bogaerts 2014 [25]: k_r = k_f (%g/%g) exp(-%.3f eV/kB Tg); "
              "Table 7 prints one-way arrows only." % (gl, gr, dE))
    ROWS[-1]["source"] = "detailed balance of " + R["id"] + " (Kozak and Bogaerts 2014 [25])"
    NREV += 1
print("Table 7 reverse rows added: %d; printed endothermic rows replaced by detailed balance: %d (%s)" % (NREV, NSKIP, " ".join(DROPPED)))

# ---------------------------------------------------------------- electrons.dat
np.savetxt(H + "/boltzmann/electrons.dat", np.c_[ENG, MEAN, NPZ["muN"], NPZ["DN"], NPZ["Pel"], NPZ["nuN"]], fmt="%.6e",
           header="E/N[Td] mean[eV] muN[1/(V m s)] DN[1/(m s)] Pel[eV m3/s] nu/N[m3/s]  pure CO2, IST-Lisbon, two-term, Tg 210 K")

# ---------------------------------------------------------------- species.csv with transport (notes section 6)
N0 = 101325/(KB*273.15)
P_CASE, T_CASE = 600.0, 210.0
ND = dict(CO2=(3.07e20, "Ponduri et al. 2016 [18] p. 093301-5, N D_CO2 = 3.07e20 m-1 s-1 (from Ember et al. [84])"),
          CO=(9.86e18, "Ponduri et al. 2016 [18] p. 093301-6, N D_CO = 9.86e18 m-1 s-1 as printed (from Marrero and Mason [85])"),
          O2=(7.3e20, "Ponduri et al. 2016 [18] p. 093301-6, N D_O2 = 7.3e20 m-1 s-1 (from Marrero and Mason [85])"),
          O=(6.5e18, "Ponduri et al. 2016 [18] p. 093301-6, N D_O = 6.5e18 m-1 s-1 as printed (from Cenian et al. [86])"))
ND["O3"] = (ND["O2"][0], "Ponduri et al. 2016 [18] p. 093301-6: D of O3 assumed equal to that of O2")
NU = dict(CO=(1.803, "Marrero and Mason 1972 [85] Table 13, CO-CO2 s = 1.803"),
          O2=(1.661, "Marrero and Mason 1972 [85] Table 13, O2-CO2 s = 1.661 (S = 61.3 K dropped, eq (14) is a power law)"),
          O3=(1.661, "as O2"), O=(1.774, "Marrero and Mason 1972 [85] Table 13, O-N2 and O-O2 s = 1.774 (no O-CO2 entry)"),
          CO2=(1.75, "midpoint of the 1.5-2 range of [87]; no CO2-CO2 entry in [85] Table 13"))
# C: Chapman-Enskog binary D with CO2, LJ parameters of co2_splitting/make_mechanism.py (LoKI-GM Databases, GRI-Mech)
LJ = dict(CO2=(3.763, 244.0), C=(3.298, 71.4))
def omega11(Ts): return 1.06036/Ts**0.15610 + 0.19300/math.exp(0.47635*Ts) + 1.03587/math.exp(1.52996*Ts) + 1.76474/math.exp(3.89411*Ts)
def Dce(a, T, p=101325.0):
    s1, e1 = LJ[a]; s2, e2 = LJ["CO2"]; sg = 0.5*(s1 + s2); ee = math.sqrt(e1*e2); mu = MASS[a]*MASS["CO2"]/(MASS[a] + MASS["CO2"])
    return 0.0018583*math.sqrt(T**3/mu)/((p/101325.0)*sg**2*omega11(T/ee))*1e-4
D0C = Dce("C", 273.15); NUC = math.log(Dce("C", T_CASE)/D0C)/math.log(T_CASE/273.15)
# ions: Langevin polarisation limit K0 = 13.876/sqrt(alpha mu) cm2/(V s) at N0 (273.15 K, 1 atm), alpha(CO2) = 2.507 A^3 (NIST CCCBDB),
# the formula of co2_splitting; CO4- = CO3- per [18]; converted with eq (13), D by Einstein at Tg (notes 5.6)
def K0(ion):
    mu = MASS[ion]*MASS["CO2"]/(MASS[ion] + MASS["CO2"]); return 13.876/math.sqrt(2.507*mu)*1e-4
with open(H + "/species.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["name", "charge", "mass_amu", "composition", "role", "D_m2s", "mu_m2Vs", "Hf_eV", "Ev_eV", "source", "notes", "D0_m2s", "nu",
                "mu0_m2Vs", "transport_status"])
    for s in SPEC:
        z = CHG.get(s, 0); D = mu = D0 = nu = mu0 = ""; note = ""; st = ""
        role = "background" if s == "CO2" else "solved"
        if s == "electron":
            srcs = "boltzmann/electrons.dat"; st = "A"
        elif z:
            ref = {"Om": "Ellis et al. 1976 [82]", "CO3m": "Ellis et al. 1976 [82]", "CO4m": "[18] (as CO3m)", "O2p": "Viehland and Mason 1995 [83]",
                   "O2m": "Viehland and Mason 1995 [83]", "CO2p": "Viehland and Mason 1995 [83]"}[s]
            # Ellis et al. 1976 ADNDT 17 177, 'Ions in Carbon Dioxide', p. 208: low-field K0 [cm2/(V s)] at 300 K,
            # O- 1.92 (E/N 25-100 Td, +-7 %), CO3- 1.29 (E/N 5-25 Td, +-5 %). O2- = O- and CO4- = CO3- as Ponduri et al. [18].
            ELLIS = {"Om": 1.92e-4, "CO3m": 1.29e-4, "O2m": 1.92e-4, "CO4m": 1.29e-4}
            m0 = ELLIS.get(s, K0(s))
            muc = m0*(T_CASE/273.15)*(101325/P_CASE)
            mu0, mu, D = "%.4e" % m0, "%.4e" % muc, "%.4e" % (muc*KB*T_CASE/QE)
            if s in ("Om", "CO3m"):
                st = "P"; srcs = "Ellis et al. 1976 [82] p. 208, low-field K0; eq (13) to 600 Pa and 210 K, D = mu kB Tg/e"; note = ""
            elif s in ("O2m", "CO4m"):
                st = "A"; srcs = "Ellis et al. 1976 [82] p. 208 value of %s; eq (13), Einstein D" % ("O-" if s == "O2m" else "CO3-")
                note = "ASSUMED as Ponduri et al. [18] p. 093301-5: %s" % ("O2- = O-" if s == "O2m" else "CO4- = CO3-")
            else:
                st = "A"
                srcs = ("Langevin K0 = 13.876/sqrt(alpha mu) at 273.15 K and 1 atm, alpha(CO2) 2.507 A3, eq (13) to 600 Pa and 210 K, "
                        "D = mu kB Tg/e")
                note = ("ASSUMED: the paper cites %s, not obtainable; Ellis et al. 1976 has no %s in CO2" % (ref, s))
        else:
            base = "CO2" if (s == "CO2" or s in E2) else s
            if base in ND:
                D0 = ND[base][0]/N0; nu = NU[base][0]
                srcs = ND[base][1] + "; nu: " + NU[base][1]; st = "A"
                if base != s: note = "excited CO2 state, D of CO2 as Ponduri et al. [18] p. 093301-6"
                if base in ("CO", "O"): note = "SUSPECT: printed N D about 40-50 times low (notes 5.7), candidate sensitivity"
            else:
                D0, nu = D0C, NUC; st = "A"
                srcs = "Chapman-Enskog D(C-CO2), LJ C 3.298 A 71.4 K and CO2 3.763 A 244.0 K as co2_splitting, Neufeld Omega(1,1); nu fitted between 210 and 273.15 K"
                note = "ASSUMED: [18] gives no value and Cenian et al. [86] was not obtained"
            D = D0*(101325/P_CASE)*(T_CASE/273.15)**nu
            D, D0, nu = "%.4e" % D, "%.4e" % D0, "%.4f" % nu
        w.writerow([s, z, MASS[s], COMP[s], role, D, mu, "", "%.2f" % E2.get(s, 0.0), srcs, note, D0, nu, mu0, st])

# ---------------------------------------------------------------- write mechanism.csv
cols = ["id", "type", "reaction", "A_SI", "b", "C_K", "temperature_variable", "third_body", "energy_loss_eV", "lxcat_process",
        "branching", "source", "status", "notes", "bTe", "table", "heat_eV"]
for R in ROWS:
    for k_ in ("A_SI",):
        if R[k_] != "": R[k_] = "%.6e" % R[k_]
with open(H + "/mechanism.csv", "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore"); wr.writeheader(); [wr.writerow(R) for R in ROWS]

# summary: rows and printed reactions per table
import collections
rows = collections.Counter(R["tab"] for R in ROWS)
printed, base = collections.Counter(), collections.Counter()
seen, seenb = set(), set()
for R in ROWS:
    if R["printed"] not in seen: seen.add(R["printed"]); printed[R["tab"]] += 1
    kb = R["printed"].split(" (M =")[0]
    if kb not in seenb: seenb.add(kb); base[R["tab"]] += 1
print("table  csv-rows  printed reactions with V01-V05 per partner  without partner split")
for t in sorted(rows): print("  %d   %5d   %5d   %5d" % (t, rows[t], printed[t], base[t]))
print("total  %5d   %5d   %5d   (paper states 278)" % (len(ROWS), sum(printed.values()), sum(base.values())))
print("status:", dict(collections.Counter(R["status"] for R in ROWS)))
