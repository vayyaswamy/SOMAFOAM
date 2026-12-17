"""make_mechanism.py [nlev=21]: the CO2-splitting plasma chemistry for SOMAFOAM / HB (notes.md has every source).

Writes
  species.csv                 species, charge, mass, composition, formation enthalpy, diffusion and mobility
  mechanism_vib.csv           with the CO2 vibrational kinetics (4 lumped symmetric levels va-vd, asymmetric v1..v<nlev>)
  mechanism_novib.csv         the same chemistry with CO2 vibration as an energy loss only (heat) and ground-state CO2
  boltzmann/rates/<id>.dat    electron rate tables: E/N [Td], mean energy [eV], k [m3/s] (two-term EEDFs of
                              boltzmann/co2_T300.npz, pure CO2, tools/make_tables.py)
  tables/<id>.dat             k(Tg) tables of the SSH-scaled V-T and V-V rates, Tg [K], k [m3/s]
  boltzmann/electrons.dat     E/N, mean energy, muN, DN, elastic power coefficient Pel [eV m3/s] (energy loss 1 eV)

CSV columns are those of the other sets plus bTe (exponent of Te in eV), heat_eV (heat released to the gas per event,
from the formation enthalpies, see notes.md section 6) and table (file of k(Tg) or of the electron rate).
Rate forms: electron_table: table; electron_Te: k = A_SI Te[eV]^bTe (Tg/300)^b; neutral / three_body (M = total
density, A in m6/s): k = A_SI (T/300)^b exp(-C_K/T) with T = Tg or Tion (temperature_variable); vib_table: table k(Tg).
"""
import csv, math, os, sys, numpy as np

H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H + "/tools")
import boltz2t as b

NLEV = int(sys.argv[1]) if len(sys.argv) > 1 else 21
KB = 1.380649e-23; QE = 1.602176634e-19; AMU = 1.66053906660e-27; HBAR = 1.054571817e-34; CM = 1.239841984e-4  # eV per cm^-1
TG = np.r_[np.arange(250, 1000, 25), np.arange(1000, 4001, 100)].astype(float)   # Tg grid of the vib tables

# ---------------------------------------------------------------- CO2 levels (Kozak and Bogaerts 2014, Table 2 constants of
# Suzuki 1968: omega3 2396.32, x33 -12.47, x23 -12.31, x13 -19.82 cm^-1, anharmonic oscillator; E(00n) - E(000)
# = n (w3 + x33 + x13/2 + x23) + x33 n^2, which gives 0.2912 eV for n = 1 and 5.467 eV for n = 21 (their Table 3: 0.29, 5.47)
w3, x33, x23, x13 = 2396.32, -12.47, -12.31, -19.82
EV = {0: 0.0}
for n in range(1, 22): EV[n] = (n*(w3 + x33 + x13/2 + x23) + x33*n*n)*CM
ESYM = dict(va=0.083, vb=0.167, vc=0.252, vd=0.339)        # Kozak 2014 lumped symmetric levels [eV]
GSYM = dict(va=1, vb=3, vc=3, vd=6)                          # degeneracies as Koelman et al. 2017 (va 1 as there)
VIB = ["CO2" + k for k in ESYM] + ["CO2v%d" % n for n in range(1, NLEV + 1)]
EVIB = dict({"CO2" + k: v for k, v in ESYM.items()}, **{"CO2v%d" % n: EV[n] for n in range(1, NLEV + 1)})

# ---------------------------------------------------------------- species
# formation enthalpies at 298 K [eV/particle]: NIST-JANAF (Chase 1998) CO2 -393.52, CO -110.53, O 249.18, O3 142.67,
# C 716.68 kJ/mol; O(1D) 1.9674 eV (NIST ASD); CO(a3Pi) 6.006 eV (threshold of the IST-Lisbon CO set); ions add the
# ionization energy (NIST Webbook: CO2 13.777, CO 14.014, O2 12.0697, O 13.6181 eV), anions subtract the electron affinity
# (O 1.4611, O2 0.448, O3 2.1028 eV). Cluster ions: unknown (None) -> heat 0 for their reactions.
KJ = 1/96.4853
HF = dict(CO2=-393.52*KJ, CO=-110.53*KJ, O=249.18*KJ, O2=0.0, O3=142.67*KJ, C=716.68*KJ)
HF.update(O1D=HF["O"] + 1.9674, COa=HF["CO"] + 6.006)
HF.update(CO2p=HF["CO2"] + 13.777, COp=HF["CO"] + 14.014, O2p=12.0697, Op=HF["O"] + 13.6181,
          Om=HF["O"] - 1.4611, O2m=-0.448, O3m=HF["O3"] - 2.1028, electron=0.0,
          C2O4p=None, CO4p=None, CO3m=None, CO4m=None)
for v in VIB: HF[v] = HF["CO2"] + EVIB[v]
MASS = dict(electron=5.48579909e-4, CO2=44.0095, CO=28.0101, O=15.9994, O2=31.9988, O3=47.9982, C=12.0107, O1D=15.9994,
            COa=28.0101, CO2p=44.0090, COp=28.0096, O2p=31.9983, Op=15.9989, C2O4p=88.0185, CO4p=76.0078,
            Om=15.9999, O2m=31.9993, O3m=47.9987, CO3m=60.0094, CO4m=76.0088)
COMP = dict(electron="", CO2="C:1 O:2", CO="C:1 O:1", O="O:1", O2="O:2", O3="O:3", C="C:1", O1D="O:1", COa="C:1 O:1",
            CO2p="C:1 O:2", COp="C:1 O:1", O2p="O:2", Op="O:1", C2O4p="C:2 O:4", CO4p="C:1 O:4", Om="O:1", O2m="O:2",
            O3m="O:3", CO3m="C:1 O:3", CO4m="C:1 O:4")
CHG = dict(electron=-1, CO2p=1, COp=1, O2p=1, Op=1, C2O4p=1, CO4p=1, Om=-1, O2m=-1, O3m=-1, CO3m=-1, CO4m=-1)
for v in VIB: MASS[v] = MASS["CO2"]; COMP[v] = COMP["CO2"]

# Lennard-Jones (LoKI-GM Databases, GRI-Mech values; O1D, COa as O, CO) and Chapman-Enskog binary D with CO2 at 1 atm
LJ = dict(CO2=(3.763, 244.0), CO=(3.650, 98.1), O=(2.750, 80.0), O2=(3.458, 107.4), O3=(4.100, 180.0), C=(3.298, 71.4))
LJ.update(O1D=LJ["O"], COa=LJ["CO"], **{v: LJ["CO2"] for v in VIB})


def omega11(Ts):   # Neufeld et al. 1972
    return 1.06036/Ts**0.15610 + 0.19300/math.exp(0.47635*Ts) + 1.03587/math.exp(1.52996*Ts) + 1.76474/math.exp(3.89411*Ts)


def Dbin(a, T=300.0, p=101325.0):
    s1, e1 = LJ[a]; s2, e2 = LJ["CO2"]; s = 0.5*(s1 + s2); e = math.sqrt(e1*e2)
    mu = MASS[a]*MASS["CO2"]/(MASS[a] + MASS["CO2"])
    return 0.0018583*math.sqrt(T**3/mu)/((p/101325.0)*s**2*omega11(T/e))*1e-4   # Hirschfelder, cm2/s -> m2/s


# ion mobilities: Langevin polarisation limit K0 = 13.876/sqrt(alpha mu) cm2/(V s), alpha(CO2) = 2.507 A^3 (NIST CCCBDB),
# as the methane_reforming set; N0 = 2.6868e25 m^-3
def K0(ion):
    mu = MASS[ion]*MASS["CO2"]/(MASS[ion] + MASS["CO2"]); return 13.876/math.sqrt(2.507*mu)*1e-4


# ---------------------------------------------------------------- electron rate tables from the stored EEDFs
NPZ = np.load(H + "/boltzmann/co2_T300.npz", allow_pickle=True)
LAB = list(NPZ["labels"]); KT = NPZ["k"]; ENG, MEAN = NPZ["EN"], NPZ["mean"]
os.makedirs(H + "/boltzmann/rates", exist_ok=True); os.makedirs(H + "/tables", exist_ok=True)
XS = {}
for f in ("IST-Lisbon_CO2.txt", "IST-Lisbon_CO.txt", "IST-Lisbon_O2.txt", "IST-Lisbon_O.txt"):
    for p in b.read_lxcat(H + "/lxcat/" + f): XS[f + "|" + p["process"]] = p
for p in b.read_lxcat(H + "/../ozone_O2N2/lxcat/IST-Lisbon_O3_extra.txt"): XS["IST-Lisbon_O3_extra.txt|" + p["process"]] = p


def k_lab(label):
    return KT[LAB.index(label)]


def k_xs(E, s, shift=0.0, sup=None):
    """rates of an arbitrary cross section on the stored EEDFs; shift: sigma(eps) -> sigma(eps + shift);
    sup = (dE, gratio_lower_over_upper): superelastic of the excitation (E,s) with energy dE."""
    out = []
    for u, F in zip(NPZ["u"], NPZ["F0"]):
        u = np.asarray(u, float); F = np.asarray(F, float); du = u[1] - u[0]
        if sup is None:
            sig = np.interp(u + shift, E, s, left=0, right=s[-1]); out.append(b.GAM*np.sum(u*sig*F)*du)
        else:
            dE, g = sup; sig = np.interp(u + dE, E, s, left=0, right=s[-1]); out.append(b.GAM*g*np.sum((u + dE)*sig*F)*du)
    return np.array(out)


def write_rate(rid, k):
    np.savetxt(H + "/boltzmann/rates/%s.dat" % rid, np.c_[ENG, MEAN, np.maximum(k, 0)], fmt="%.6e",
               header="E/N[Td] mean_energy[eV] k[m3/s]  (two-term EEDF of pure CO2, boltzmann/co2_T300.npz)")
    return "boltzmann/rates/%s.dat" % rid


# ---------------------------------------------------------------- SSH scaling (Koelman et al. 2017 eqs 14-18)
def Ffun(g): return 0.5*(3 - np.exp(-2*g/3))*np.exp(-2*g/3)


def gam(dE_eV, mu_amu, r0, T):
    """Kozak and Bogaerts 2014 eq (8) as printed: gamma_n = 0.32 dE/alpha (mu/Tg)^(1/2), dE in K, alpha = 17.5/r0 in A^-1,
    mu in amu, Tg in K (read from the equation image psst496365eqn008.gif of the IOP HTML on 2026-12-07).  The earlier
    ordinary-frequency variant (prefactor 0.0508) is kept only as a sensitivity in zerod/notes.md section 7."""
    a = 17.5/r0
    return GAM_PREF*abs(dE_eV)*QE/KB/a*np.sqrt(mu_amu/T)


GAM_PREF = float(os.environ.get("CO2_SSH_PREF", "0.32"))   # 0.32 as printed; 0.0508 = sensitivity


def Z(n, xe): return n*(1 - xe)/(1 - n*xe)


R0 = dict(CO2=3.94, CO=3.69, O2=3.47)
def kz(A, B, C, T): return A*np.exp(-B*T**(-1/3) + C*T**(-2/3))*1e-6     # Kozak Table A5 form, cm3/s -> m3/s

# ---------------------------------------------------------------- reactions
ROWS = []
def add(rid, typ, eq, A="", bb="", C="", tv="Tg", tb="", el="", lx="", src="", st="V", notes="", bTe="", table="", heat=None, variant="both"):
    ROWS.append(dict(id=rid, type=typ, reaction=eq, A_SI=A, b=bb, C_K=C, temperature_variable=tv, third_body=tb,
                     energy_loss_eV=el, lxcat_process=lx, branching=1, source=src, status=st, notes=notes, bTe=bTe,
                     table=table, heat_eV=heat, variant=variant))

IST2 = "IST-Lisbon database, LXCat, CO2 set retrieved 2 Jul 2026 (Grofulovic et al. 2016 J. Phys. D 49 395207; Liu et al. 2025 PSST 34 035003), copied from LoKI-GM b93c971"
ISTCO = "IST-Lisbon database, LXCat, CO set retrieved 23 Sep 2022 (Ogloblina et al. 2020 PSST 29 015002), copied from LoKI-GM b93c971"
ISTO2 = "IST-Lisbon database, LXCat, O2 set retrieved 26 Oct 2022, copied from LoKI-GM b93c971"
ISTO = "IST-Lisbon database, LXCat, O set, copied from LoKI-GM b93c971"
ISTO3 = "IST-Lisbon O3 extra (Gousset et al. 1991), LoKI-GM b93c971"
LOKI = "LoKI-GM b93c971 Input/CO2/CO2_novib.chem (Silva et al. 2020 PSST 29 125020)"
LOKIO = "LoKI-GM b93c971 Input/Oxygen/oxygen_novib.chem"
KOZ = "Kozak and Bogaerts 2014 PSST 23 045004, doi:10.1088/0963-0252/23/4/045004"
KOEL = "Koelman et al. 2017 Plasma Process. Polym. 14 1600155, doi:10.1002/ppap.201600155, as transcribed in research_notes/CO2 HB/literature.md"
AERTS = "Aerts, Martens and Bogaerts 2012 J. Phys. Chem. C 116 23257, doi:10.1021/jp307525t (via mechanisms/methane_reforming)"
UMIST = "UMIST RATE22 (Millar et al. 2024 A&A 682 A109) (via mechanisms/methane_reforming)"
IUPAC = "Atkinson et al. 2004 ACP 4 1461 (IUPAC Vol. I) (via mechanisms/methane_reforming)"

L2 = "CO2|E + CO2 -> "
# --- e + CO2, ground state
add("E01", "electron_table", "electron + CO2 -> electron + electron + CO2p", el=13.777, lx="E + CO2 -> E + E + CO2(+,X), Ionization", src=IST2,
    table=write_rate("E01", k_lab(L2 + "E + E + CO2(+,X), Ionization")), notes="Itikawa total ionization; no dissociative ionization in the set.")
add("E02", "electron_table", "electron + CO2 -> CO + Om", lx="E + CO2 -> CO(X) + O(-,X), Attachment", src=IST2,
    table=write_rate("E02", k_lab(L2 + "CO(X) + O(-,X), Attachment")))
add("E03", "electron_table", "electron + CO2 -> electron + CO + O1D", el=7.0, lx="E + CO2 -> E + CO(X) + O(1D), Excitation", src=IST2,
    table=write_rate("E03", k_lab(L2 + "E + CO(X) + O(1D), Excitation")), notes="Dissociative part of the 7 eV loss (Polak and Slovetsky split).")
add("E04", "electron_table", "electron + CO2 -> electron + COa + O", el=10.5, lx="E + CO2 -> E + CO(a3P) + O(3P), Excitation", src=IST2,
    table=write_rate("E04", k_lab(L2 + "E + CO(a3P) + O(3P), Excitation")))
add("E05", "electron_table", "electron + CO2 -> electron + CO2", el=7.0, lx="E + CO2 -> E + CO2(e1), Excitation", src=IST2,
    table=write_rate("E05", k_lab(L2 + "E + CO2(e1), Excitation")),
    notes="ENERGY LOSS ONLY; CO2(e1) is quenched to CO2 (LoKI-GM: 1e-11 cm3/s by the gas), the energy taken as heat.")
# vibration of CO2 by electrons: energy-loss table of the processes not resolved as species (all of them for novib)
vibproc = ["v=010", "v=020", "v=100", "v=030+110", "v=001", "v=040+120+011", "X,v=200", "X,v=050+210+130+021+101", "X,v=300",
           "X,v=060+220+140", "X,v=0n0+n00"]
def vlab(v): return L2 + "E + CO2(%s), Excitation" % v if v != "v=010" else "CO2|E + CO2 <-> E + CO2(v=010), Excitation"
def thr(v): return XS["IST-Lisbon_CO2.txt|" + vlab(v).split("|")[1]]["param"]
x010 = float(NPZ["x010"]); f000 = 1/(1 + x010)
net = sum(f000*k_lab(vlab(v))*thr(v) for v in vibproc) - x010*f000*k_lab("CO2|E + CO2 <-> E + CO2(v=010), Excitation|sup")*0.083
add("E06n", "electron_table", "electron + CO2 -> electron + CO2", el=1.0, lx="all CO2 vibrational processes (11) and the (010) superelastic",
    src=IST2, table=write_rate("E06n", net), variant="novib",
    notes="ENERGY LOSS ONLY, net vibrational power sum x000 k_j dE_j - x010 k_sup 0.083 eV per CO2 per 1 eV (x010 = %.4f at 300 K); "
          "vibration relaxes to heat (V-T at 1e-5..1e-4 s at 100 Torr) and is counted as heat in the novib variant." % x010)
unres = ["X,v=050+210+130+021+101", "X,v=300", "X,v=060+220+140", "X,v=0n0+n00"]
add("E06v", "electron_table", "electron + CO2 -> electron + CO2", el=1.0, lx="; ".join(unres), src=IST2, variant="vib",
    table=write_rate("E06v", sum(f000*k_lab(vlab(v))*thr(v) for v in unres)),
    notes="ENERGY LOSS ONLY, the vibrational processes not mapped to the Kozak levels; taken as heat.")
# --- trace targets with the pure-CO2 EEDF
def tr(rid, eq, f, proc, el, src, notes=""):
    lab = f + "|" + proc
    add(rid, "electron_table", eq, el=el, lx=proc, src=src, table=write_rate(rid, k_lab(lab)), notes=notes)
tr("E07", "electron + CO -> electron + electron + COp", "IST-Lisbon_CO.txt", "E + CO -> E + E + CO(+,X), Ionization", 14.014, ISTCO)
tr("E08", "electron + CO -> C + Om", "IST-Lisbon_CO.txt", "E + CO -> C(X) + O(-,gnd), Attachment", "", ISTCO)
tr("E09", "electron + CO -> electron + C + O", "IST-Lisbon_CO.txt", "E + CO -> E + C(X) + O(3P), Excitation", 11.1, ISTCO)
tr("E10", "electron + CO -> electron + COa", "IST-Lisbon_CO.txt", "E + CO -> E + CO(a3P), Excitation", 6.006, ISTCO)
coloss = sum(k_lab("IST-Lisbon_CO.txt|E + CO <-> E + CO (v=0-v=%d), Excitation" % v)*XS["IST-Lisbon_CO.txt|E + CO <-> E + CO (v=0-v=%d), Excitation" % v]["param"] for v in range(1, 11))
for s_ in ("a'3Su+", "A1P", "b3Su+", "B1Su+", "C1Su+", "E1P"):
    q = "E + CO -> E + CO(%s), Excitation" % s_; coloss = coloss + k_lab("IST-Lisbon_CO.txt|" + q)*XS["IST-Lisbon_CO.txt|" + q]["param"]
add("E11", "electron_table", "electron + CO -> electron + CO", el=1.0, lx="CO(v=1-10), a'3S, A1P, b3S, B1S, C1S, E1P", src=ISTCO,
    table=write_rate("E11", coloss), notes="ENERGY LOSS ONLY per 1 eV; CO vibration and the other electronic states are not species, taken as heat.")
tr("E12", "electron + O2 -> electron + electron + O2p", "IST-Lisbon_O2.txt", "E + O2 -> E + E + O2+, Ionization", 12.0697, ISTO2)
tr("E13", "electron + O2 -> Om + O", "IST-Lisbon_O2.txt", "E + O2 -> O- + O, Attachment", "", ISTO2)
tr("E14", "electron + O2 -> electron + O + O", "IST-Lisbon_O2.txt", "E + O2 -> E + O(3P)+O(3P), Excitation", 6.0, ISTO2)
tr("E15", "electron + O2 -> electron + O + O1D", "IST-Lisbon_O2.txt", "E + O2 -> E + O(3P)+O(1D), Excitation", 8.4, ISTO2)
o2l = 0
for q in ("E + O2 -> E + O2(v=0 - v=1), Excitation", "E + O2 -> E + O2(v=0 - v=2), Excitation", "E + O2 -> E + O2(v=0 - v=3), Excitation",
          "E + O2 -> E + O2(v=0 - v=4), Excitation", "E + O2 -> E + O2(a1Dg), Excitation", "E + O2 -> E + O2(b1Sg+), Excitation",
          "E + O2 -> E + O2(A3Su+,C3Du,c1Su-), Excitation", "E + O2 -> E + O2(9.97eV), Excitation", "E + O2 -> E + O2(14.7eV), Excitation"):
    o2l = o2l + k_lab("IST-Lisbon_O2.txt|" + q)*XS["IST-Lisbon_O2.txt|" + q]["param"]
add("E16", "electron_table", "electron + O2 -> electron + O2", el=1.0, lx="O2 vib v1-4, a, b, A+C+c, 9.97, 14.7 eV", src=ISTO2,
    table=write_rate("E16", o2l), notes="ENERGY LOSS ONLY per 1 eV; O2(a), O2(b) and vibration not tracked, taken as heat.")
tr("E17", "electron + O -> electron + electron + Op", "IST-Lisbon_O.txt", "E + Oxygen -> E + E + O+, Ionization", 13.6181, ISTO)
tr("E18", "electron + O -> electron + O1D", "IST-Lisbon_O.txt", "E + Oxygen <-> E + O(1D), Excitation", 1.9674, ISTO)
tr("E19", "electron + O3 -> electron + O2 + O", "IST-Lisbon_O3_extra.txt", "E + Oxygen -> E + O2 + O (O3(X) -> O2(X) + O(3P)), Excitation", 1.07, ISTO3,
   notes="Threshold of the Gousset cross section as listed in its LXCat block.")
# elastic power coefficient (all heat), written as a table k with energy loss 1 eV on CO2
np.savetxt(H + "/boltzmann/electrons.dat", np.c_[ENG, MEAN, NPZ["muN"], NPZ["DN"], NPZ["Pel"], NPZ["nuN"]], fmt="%.6e",
           header="E/N[Td] mean[eV] muN[1/(V m s)] DN[1/(m s)] Pel[eV m3/s] nu/N[m3/s]  pure CO2, IST-Lisbon, two-term, growth, x010 at 300 K")
add("Rel", "electron_table", "electron + CO2 -> electron + CO2", el=1.0, lx="elastic momentum transfer (energy loss)", src=IST2,
    table=write_rate("Rel", NPZ["Pel"]), notes="ENERGY LOSS ONLY; elastic power per electron per CO2 (2m/M), all heat.")

# --- vibrational kinetics (variant vib) --------------------------------------------------------------------
P = lambda v: XS["IST-Lisbon_CO2.txt|" + vlab(v).split("|")[1]]
symmap = dict(va=["v=010"], vb=["v=020", "v=100"], vc=["v=030+110"], vd=["v=040+120+011", "X,v=200"])
for k_, procs_ in symmap.items():
    sp_ = "CO2" + k_; kk = sum(f000*k_lab(vlab(v)) for v in procs_)
    add("EV_%s" % k_, "electron_table", "electron + CO2 -> electron + %s" % sp_, el=ESYM[k_], lx="; ".join(procs_), src=IST2 + "; lumping of " + KOZ,
        table=write_rate("EV_%s" % k_, kk), heat=0.0, variant="vib", notes="Energy loss %.3f eV (Kozak level energy)." % ESYM[k_])
    # superelastic by detailed balance, g(lower)/g(upper) = 1/g
    ksup = sum(k_xs(P(v)["E"], P(v)["s"], sup=(P(v)["param"], 1.0/GSYM[k_])) for v in procs_)/len(procs_)
    add("EVs_%s" % k_, "electron_table", "electron + %s -> electron + CO2" % sp_, el=-ESYM[k_], lx="superelastic of " + "; ".join(procs_),
        src=IST2 + "; detailed balance", table=write_rate("EVs_%s" % k_, ksup), heat=0.0, variant="vib",
        notes="Detailed balance sigma_s(e) = (1/g)(e+dE)/e sigma(e+dE), g = %d (Koelman 2017), averaged over the lumped processes." % GSYM[k_])
s01 = P("v=001"); E01 = s01["param"]
nEV = 0
for n in range(0, NLEV):
    for m in range(n + 1, NLEV + 1):
        dE = EV[m] - EV[n]; fac = math.exp(-0.5*(m - n - 1))
        # Fridman: sigma_nm(eps) = sigma_01(eps + E01 - dE) exp(-alpha (m-n-1)), alpha 0.5, beta 0 (Kozak 2014 eq 4, Koelman eq)
        kexc = fac*k_xs(s01["E"], s01["s"], shift=E01 - dE)
        if kexc.max() < 1e-22: continue
        lo = "CO2" if n == 0 else "CO2v%d" % n; hi = "CO2v%d" % m
        if n == 0: kexc = kexc*f000
        add("EV%d_%d" % (n, m), "electron_table", "electron + %s -> electron + %s" % (lo, hi), el=round(dE, 5), lx="E + CO2 -> E + CO2(v=001) scaled",
            src=IST2 + "; Fridman approximation as " + KOZ, table=write_rate("EV%d_%d" % (n, m), kexc), heat=0.0, variant="vib",
            notes="sigma_01(eps + %.4f) exp(-0.5 (m-n-1)), m-n = %d" % (E01 - dE, m - n))
        # superelastic: sigma_s(eps) = (eps+dE)/eps sigma_nm(eps+dE), g = 1
        Es = s01["E"] - (E01 - dE); ks = fac*k_xs(Es, s01["s"], sup=(dE, 1.0))
        add("EVs%d_%d" % (m, n), "electron_table", "electron + %s -> electron + %s" % (hi, lo), el=-round(dE, 5), lx="superelastic of EV%d_%d" % (n, m),
            src="detailed balance", table=write_rate("EVs%d_%d" % (m, n), ks), heat=0.0, variant="vib"); nEV += 1
# dissociation and attachment from excited levels with the threshold lowered by Ev (Kozak 2014 Table A1 note b);
# ionization from the ground-state cross section with the ground-state rate (note a), so CO2(v) + e ionization is E01 applied
# to each level
pd_ = XS["IST-Lisbon_CO2.txt|E + CO2 -> E + CO(X) + O(1D), Excitation"]; pa = XS["IST-Lisbon_CO2.txt|E + CO2 -> CO(X) + O(-,X), Attachment"]
pc = XS["IST-Lisbon_CO2.txt|E + CO2 -> E + CO(a3P) + O(3P), Excitation"]
for v in VIB:
    e = EVIB[v]
    add("ED_" + v, "electron_table", "electron + %s -> electron + CO + O1D" % v, el=round(7.0 - e, 5), lx="E + CO2 -> E + CO(X) + O(1D) shifted by -Ev",
        src=IST2 + "; threshold shift as " + KOZ, table=write_rate("ED_" + v, k_xs(pd_["E"], pd_["s"], shift=e)), variant="vib")
    add("EC_" + v, "electron_table", "electron + %s -> electron + COa + O" % v, el=round(10.5 - e, 5), lx="E + CO2 -> E + CO(a3P) + O(3P) shifted by -Ev",
        src=IST2 + "; threshold shift as " + KOZ, table=write_rate("EC_" + v, k_xs(pc["E"], pc["s"], shift=e)), variant="vib")
    add("EA_" + v, "electron_table", "electron + %s -> CO + Om" % v, lx="E + CO2 -> CO(X) + O(-,X) shifted by -Ev",
        src=IST2 + "; threshold shift as " + KOZ, table=write_rate("EA_" + v, k_xs(pa["E"], pa["s"], shift=e)), variant="vib")
    add("EI_" + v, "electron_table", "electron + %s -> electron + electron + CO2p" % v, el=round(13.777 - e, 5), lx="E + CO2 -> E + E + CO2(+,X)",
        src=IST2 + "; ground-state cross section as " + KOZ, table="boltzmann/rates/E01.dat", variant="vib")

# V-T: symmetric levels (V1 of Kozak Table A5, SSH-scaled to vb, vc, vd along va <- vb <- vc <- vd), partners M = CO2, CO, O2
EFF_A = dict(CO2=1.0, CO=0.7, O2=0.7); EFF_B = dict(CO2=1.0, CO=0.3, O2=0.4)
def red(a, m): return MASS[a]*MASS[m]/(MASS[a] + MASS[m])
def detbal(k, dE, glo, ghi): return k*(ghi/glo)*np.exp(-dE*QE/(KB*TG))


# Per-level terms of the Koelman et al. 2017 PLASIMO deck (kozak_deck/README.md): k = 1e-6 sum base p Z_n F(g_n)/F(g_1)
_DECK = {}
for _r in csv.DictReader(open(H + "/kozak_deck/kozak_perlevel_plasimo2016.csv")):
    _DECK.setdefault(_r["reaction"], []).append(_r)
def deck_k(reaction):
    """rate [m3/s] on TG of a deck reaction, summed over its channels (terms)"""
    if reaction not in _DECK: raise SystemExit("deck reaction not found: " + reaction)
    tot = 0*TG
    for r in _DECK[reaction]:
        base = eval(r["base_rate_cm3s"], {"__builtins__": {}}, {"exp": np.exp, "Tg_K": TG})
        g = lambda dE: 0.32*dE*11604.5/float(r["alpha_per_A"])*np.sqrt(float(r["mu_amu"])/TG)
        tot = tot + 1e-6*base*float(r["partner_factor"])*float(r["Z_n"])*float(r["Z_m"])*Ffun(g(float(r["dE_n_eV"])))/Ffun(g(float(r["dE_1_eV"])))
    return tot


def vt_row(rid, up, lo, M, k, dE, gup, glo, note, src):
    np.savetxt(H + "/tables/%s.dat" % rid, np.c_[TG, k], fmt="%.6e", header="Tg[K] k[m3/s]  %s + %s -> %s + %s" % (up, M, lo, M))
    add(rid, "vib_table", "%s + %s -> %s + %s" % (up, M, lo, M), table="tables/%s.dat" % rid, src=src, notes=note, variant="vib")
    kr = detbal(k, dE, glo, gup)    # endothermic reverse: lo + M -> up + M, k_r = k (g_up/g_lo) exp(-dE/kT) (argument order fixed 2026-12-07)
    np.savetxt(H + "/tables/%sr.dat" % rid, np.c_[TG, kr], fmt="%.6e", header="Tg[K] k[m3/s]  reverse by detailed balance")
    add(rid + "r", "vib_table", "%s + %s -> %s + %s" % (lo, M, up, M), table="tables/%sr.dat" % rid, src="detailed balance of " + rid, variant="vib")


syms = ["va", "vb", "vc", "vd"]
for M in ("CO2", "CO", "O2"):
    k1 = kz(7.14e-8, 177, 451, TG)*EFF_A[M]
    for i, s_ in enumerate(syms):
        lo = "CO2" if i == 0 else "CO2" + syms[i - 1]; dE = ESYM[s_] - (0 if i == 0 else ESYM[syms[i - 1]])
        mu = red("CO2", M); r0 = 0.5*(R0["CO2"] + R0[M])
        k = k1*(i + 1)*Ffun(gam(dE, mu, r0, TG))/Ffun(gam(0.083, mu, r0, TG))   # Z_n with xe = 0 (Kozak V1, xe 0.0)
        if i > 0:   # 2026-12-10: vb, vc, vd from the Koelman et al. 2017 deck (2, 5 and 6.67 x the va rate), status A
            k = deck_k("CO2[%s] + %s -> CO2[%s] + %s" % (s_, M, syms[i - 1], M))
        vt_row("VT_%s_%s" % (s_, M), "CO2" + s_, lo, M, k, dE, GSYM[s_], 1 if i == 0 else GSYM[syms[i - 1]],
               "Kozak V1 x %.1f (note a), SSH from va to %s" % (EFF_A[M], s_), KOZ + "; " + KOEL)
# V-T of the asymmetric levels: CO2vn + M -> CO2v(n-1) + M via the three channels V2a-c (xe 3.7, 1.0, -15.6 x1e-3); for n = 1
# the products are va, vb, vc; for n > 1 CO2v(n-1), the symmetric quantum given to heat (literature.md 5.2; see notes.md 5)
V2 = dict(a=(0.425, 407, 824, 3.7e-3, "va"), b=(0.857, 404, 1096, 1.0e-3, "vb"), c=(1.43e-5, 252, 685, -15.6e-3, "vc"))
for M in ("CO2", "CO", "O2"):
    mu = red("CO2", M); r0 = 0.5*(R0["CO2"] + R0[M])
    for n in range(1, NLEV + 1):
        ktot = 0*TG
        for ch, (A_, B_, C_, xe, prod) in V2.items():
            dE1 = EV[1] - ESYM[prod]
            k = kz(A_, B_, C_, TG)*EFF_B[M]
            if n == 1:
                vt_row("VT_v1%s_%s" % (ch, M), "CO2v1", "CO2" + prod, M, k, dE1, 1, GSYM[prod], "Kozak V2%s (note b)" % ch, KOZ + "; " + KOEL)
        if n > 1:
            # 2026-12-10: per-level rate of the Koelman et al. 2017 deck (defect of each channel to its mixed product state,
            # normalised by the same channel at n = 1); the former scaling with E_n - E_(n-1) was wrong (kozak_deck/README.md)
            ktot = deck_k("CO2[v%02d] + %s -> CO2[v%02d] + %s" % (n, M, n - 1, M))
            vt_row("VT_v%d_%s" % (n, M), "CO2v%d" % n, "CO2v%d" % (n - 1), M, ktot, EV[n] - EV[n - 1], 1, 1,
                   "Kozak V2a+b+c, per-level rate of the Koelman et al. 2017 deck (status A, 2026-12-10)", KOZ + "; " + KOEL + "; deck")
# V-V' (asymmetric -> symmetric, V7a/b): CO2vn + CO2 -> CO2v(n-1) + CO2va / CO2vb (n = 1: V7a -> vb + va, V7b -> va + vb)
for n in range(1, NLEV + 1):
    for ch, xe, part in (("a", 2.8e-3, "va"), ("b", 17.6e-3, "vb")):
        k = kz(1.06e-5, 242, 633, TG)
        mu = red("CO2", "CO2"); r0 = R0["CO2"]
        if n == 1:
            other = "vb" if ch == "a" else "va"; dE = EV[1] - ESYM["va"] - ESYM["vb"]
            eq_lo = "CO2%s + CO2%s" % (other, part); gl = GSYM["va"]*GSYM["vb"]
        else:
            k = deck_k("CO2[v%02d] + CO2 -> CO2[v%02d] + CO2[%s]" % (n, n - 1, part))   # 2026-12-10, deck rate (was wrong)
            dE = EV[n] - EV[n - 1] - ESYM[part]; eq_lo = "CO2v%d + CO2%s" % (n - 1, part); gl = GSYM[part]
        rid = "VVp%s_%d" % (ch, n)
        np.savetxt(H + "/tables/%s.dat" % rid, np.c_[TG, k], fmt="%.6e", header="Tg[K] k[m3/s]")
        add(rid, "vib_table", "CO2v%d + CO2 -> %s" % (n, eq_lo), table="tables/%s.dat" % rid, src=KOZ + "; " + KOEL, variant="vib",
            notes="Kozak V7%s%s" % (ch, "" if n == 1 else ", per-level rate of the Koelman et al. 2017 deck (status A, 2026-12-10)"))
        kr = k*(1.0/gl)*np.exp(-dE*QE/(KB*TG))
        np.savetxt(H + "/tables/%sr.dat" % rid, np.c_[TG, kr], fmt="%.6e", header="Tg[K] k[m3/s] reverse by detailed balance")
        add(rid + "r", "vib_table", "%s -> CO2v%d + CO2" % (eq_lo, n), table="tables/%sr.dat" % rid, src="detailed balance of " + rid, variant="vib")
# V-V among asymmetric levels (V8): CO2vn + CO2v(m-1) -> CO2v(n-1) + CO2vm, single quantum, base k(1,0;0,1) of V8
nVV = 0
for n in range(1, NLEV + 1):
    for m in range(1, NLEV + 1):
        if m - 1 == n - 1 or (m == n): continue   # identity
        dE = (EV[n] - EV[n - 1]) - (EV[m] - EV[m - 1])
        if dE < 0: continue    # write the exothermic direction and its reverse once
        k10 = 1.32e-10*np.sqrt(TG/300)*250/TG*1e-6
        mu = 22.0; r0 = R0["CO2"]
        k = k10*Z(n, 5.25e-3)*Z(m, 5.25e-3)*Ffun(gam(dE, mu, r0, TG))/Ffun(gam(0.0, mu, r0, TG))
        lhs = "CO2v%d + %s" % (n, "CO2" if m == 1 else "CO2v%d" % (m - 1)); rhs = "%s + CO2v%d" % ("CO2" if n == 1 else "CO2v%d" % (n - 1), m)
        rid = "VV_%d_%d" % (n, m)
        if k.max() < 1e-24: continue
        np.savetxt(H + "/tables/%s.dat" % rid, np.c_[TG, k], fmt="%.6e", header="Tg[K] k[m3/s]")
        add(rid, "vib_table", "%s -> %s" % (lhs, rhs), table="tables/%s.dat" % rid, src=KOZ + "; " + KOEL, variant="vib",
            notes="Kozak V8 base 1.32e-10 (Tg/300)^0.5 250/Tg cm3/s, Z_n Z_m F(gamma(dE))/F(0), xe 5.25e-3, dE %.4f eV" % dE)
        kr = k*np.exp(-dE*QE/(KB*TG))
        np.savetxt(H + "/tables/%sr.dat" % rid, np.c_[TG, kr], fmt="%.6e", header="Tg[K] k[m3/s] reverse")
        add(rid + "r", "vib_table", "%s -> %s" % (rhs, lhs), table="tables/%sr.dat" % rid, src="detailed balance of " + rid, variant="vib"); nVV += 1

# --- neutral chemistry ----------------------------------------------------------------------------------------------
# alpha model (Fridman-Macheret, Kozak 2014 eq 10 as literature.md 5.5): Ea -> max(Ea - alpha Ev, 0)
def alpha_rows(rid, eq_tpl, A, Ea_K, alpha, typ, src, tb=""):
    add(rid, typ, eq_tpl % "CO2", A=A, bb=0, C=Ea_K, tb=tb, src=src, notes="alpha %.1f" % alpha)
    for v in VIB:
        Ce = max(Ea_K - alpha*EVIB[v]*QE/KB, 0.0)
        add(rid + "_" + v, typ, eq_tpl % v, A=A, bb=0, C=round(Ce, 1), tb=tb, src=src, variant="vib",
            notes="alpha model: C = max(%g - %.1f Ev/kB, 0), Ev %.4f eV" % (Ea_K, alpha, EVIB[v]))
alpha_rows("N1", "%s + M -> CO + O + M", 3.91e-16, 49430.0, 0.8, "three_body", KOZ + " Table A3 N1 (3.91e-10 cm3/s)", tb="M")
alpha_rows("N2", "%s + O -> CO + O2", 2.8e-17, 26500.0, 0.5, "neutral", KOZ + " Table A3 N2; " + KOEL)
add("N4", "three_body", "O + CO + M -> CO2 + M", A=1.64e-45, bb=0, C=1510, tb="M", src=KOEL + "; LoKI-GM CO2_novib.chem (Koelman)",
    notes="8.2e-46 exp(-1510/Tg) m6/s times 2 for M = CO2; M taken as CO2 for the whole gas.")
add("N5", "neutral", "O2 + CO -> CO2 + O", A=4.2e-18, bb=0, C=24000, src=KOEL, notes="alpha 0.5 applies to CO(v), not tracked.")
add("N6", "three_body", "O + O + M -> O2 + M", A=3.81e-42/300, bb=-1, C=170, tb="M", src=LOKIO + " (Eliasson 1986, Feoktistov 1995), sum of the O2, O2(a), O2(b) channels",
    notes="3.81e-42 Tg^-1 exp(-170/Tg) m6/s, given for M = O2, used for M = all.")
add("N7", "three_body", "O + O2 + M -> O3 + M", A=5.6e-46, bb=-2.6, C=0, tb="M", src=IUPAC, notes="M = N2 value used for M = all (no CO2 value read).")
add("N8", "neutral", "O + O3 -> O2 + O2", A=8.0e-18, bb=0, C=2060, src=IUPAC)
add("N9", "three_body", "O3 + M -> O + O2 + M", A=3.92e-16, bb=0, C=11400, tb="M", src="Sakiyama et al. 2012 J. Phys. D 45 425201 (chemistry/mechanism.csv R128)")
add("N10", "neutral", "O1D + CO2 -> O + CO2", A=7.4e-17, bb=0, C=-133, src=LOKI + "; NIST review")
add("N11", "neutral", "O1D + O2 -> O + O2", A=3.2e-17, bb=0, C=-67, src=IUPAC)
add("N12", "neutral", "O1D + O -> O + O", A=8e-18, bb=0, C=0, src=LOKIO + " (Eliasson 1986)")
add("N13", "neutral", "O1D + O3 -> O2 + O2", A=1.2e-16, bb=0, C=0, src=IUPAC)
add("N14", "neutral", "O1D + O3 -> O2 + O + O", A=1.2e-16, bb=0, C=0, src=IUPAC)
add("N15", "neutral", "C + O2 -> CO + O", A=3e-17, bb=0, C=0, src=LOKI + " (Koelman)")
add("N16", "neutral", "C + CO2 -> CO + CO", A=1e-21, bb=0, C=0, src=AERTS)
add("N17", "three_body", "O + C + M -> CO + M", A=2.136e-41*300**-3.08, bb=-3.08, C=-2114, tb="M", src=AERTS,
    notes="methane_reforming R327 written there as A (T/300)^b with A 2.136e-41; converted.")
for rid, eq_, A, src in (("N18", "COa + CO2 -> CO + CO2", 0.5e-17, LOKI + " (Skrzypkowski 1999)"),
                          ("N19", "COa + CO2 -> CO + CO + O", 0.5e-17, LOKI + " (Skrzypkowski 1999)"),
                          ("N20", "COa + CO -> CO2 + C", 0.57e-16*0.016, LOKI + " (Wysong 2000)"),
                          ("N21", "COa + CO -> CO + CO", 0.57e-16*0.984, LOKI + " (Wysong 2000)"),
                          ("N22", "COa + O2 -> CO + O2", 0.6e-16*0.4, LOKI + " (Wysong 2000)"),
                          ("N23", "COa + O2 -> CO + O + O", 0.6e-16*0.4, LOKI + " (Wysong 2000)"),
                          ("N24", "COa + O2 -> CO2 + O", 0.6e-16*0.2, LOKI + " (Wysong 2000)"),
                          ("N25", "COa + O -> CO + O", 1.9e-16, LOKI + " (Felder 1972)")):
    add(rid, "neutral", eq_, A=A, bb=0, C=0, src=src)
# --- charged species -------------------------------------------------------------------------------------------------
add("I01", "electron_Te", "electron + CO2p -> CO + O", A=2.7e-14, bTe=-0.75, src=LOKI + " (Viggiano 2005, Seiersen)",
    notes="k = 2.7e-14 Te[eV]^-0.75 m3/s. Kozak E2 (C + O2) left out as in Silva et al. 2020.")
add("I02", "electron_Te", "electron + COp -> C + O", A=3.68e-14, bTe=-0.55, src=KOZ + " Table A2 E4")
add("I03", "electron_Te", "electron + O2p -> O + O", A=0.36*2.2e-14, bTe=-0.5, src=LOKIO + " (Gudmundsson, Petrignani)")
add("I04", "electron_Te", "electron + O2p -> O + O1D", A=0.64*2.2e-14, bTe=-0.5, src=LOKIO + " (Gudmundsson, Petrignani)")
add("I05", "electron_Te", "electron + C2O4p -> CO2 + CO2", A=2.0e-11/300, bTe=-0.5, bb=-1, src=KOZ + " Table A2 E7 (2.0e-5 Te^-0.5 Tg^-1 cm3/s)")
add("I06", "electron_Te", "electron + CO4p -> CO2 + O2", A=1.61e-13, bTe=-0.5, src=KOZ + " Table A2 E3")
add("I07", "three_body", "electron + O2 + M -> O2m + M", A=3e-42, bb=0, C=0, tb="M", src=AERTS + "; " + KOZ + " E9", notes="Te-independent constant of the source.")
add("I08", "three_body", "electron + O + M -> Om + M", A=1e-43, bb=0, C=0, tb="M", src=AERTS)
ion = lambda rid, eq_, A, src, bb=0, C=0, tv="Tg", st="V", notes="": add(rid, "neutral" if tv == "Tg" else "ion_field", eq_, A=A, bb=bb, C=C, tv=tv, src=src, st=st, notes=notes)
ion("I10", "COp + O2 -> O2p + CO", 1.2e-16, LOKI)
ion("I11", "Op + CO2 -> O2p + CO", 9.4e-16, LOKI, tv="Tion")
ion("I12", "CO2p + O2 -> O2p + CO2", 5.3e-17, LOKI)
ion("I13", "CO2p + O -> O2p + CO", 1.64e-16, LOKI)
ion("I14", "CO2p + O -> Op + CO2", 9.62e-17, LOKI)
ion("I15", "COp + CO2 -> CO2p + CO", 1.0e-15, LOKI, tv="Tion")
ion("I16", "Op + O2 -> O2p + O", 2e-17, LOKIO + " (Eliasson 1986)", bb=-0.5)
ion("I17", "Op + O3 -> O2p + O2", 1e-16, LOKIO + " (Kossyi 1992)")
add("I18", "three_body", "CO2p + CO2 + M -> C2O4p + M", A=3.0e-40, bb=0, C=0, tv="Tion", tb="M", src=AERTS)
add("I19", "ion_field", "C2O4p + M -> CO2p + CO2 + M", A=1.0e-20, bb=0, C=0, tv="Tion", tb="M", src=AERTS, notes="two-body in [C2O4p][M], M total.")
add("I20", "three_body", "O2p + CO2 + M -> CO4p + M", A=2.3e-41, bb=0, C=0, tv="Tion", tb="M", src=AERTS)
add("I21", "three_body", "Om + CO2 + M -> CO3m + M", A=9.0e-41, bb=0, C=0, tv="Tion", tb="M", src=AERTS)
add("I22", "three_body", "O2m + CO2 + M -> CO4m + M", A=1.0e-41, bb=0, C=0, tv="Tion", tb="M", src=AERTS)
ion("I23", "O3m + CO2 -> O2 + CO3m", 5.5e-16, AERTS, tv="Tion")
ion("I24", "CO3m + CO -> CO2 + CO2 + electron", 5.0e-19, AERTS)
ion("I25", "Om + CO -> CO2 + electron", 5.8e-15*300**-0.39, LOKI + " (Koelman)", bb=-0.39)
ion("I26", "Om + CO2 -> CO2 + O + electron", 4e-18, LOKI)
ion("I27", "Om + O -> O2 + electron", 1.3e-15, LOKIO + " (Fridman 2008)")
ion("I28", "Om + O2 -> O3 + electron", 1.0e-18, LOKIO + " (Fridman 2008)")
ion("I29", "O2m + O -> O2 + Om", 3.3e-16, AERTS)
ion("I30", "O2m + O -> O3 + electron", 3.3e-16, AERTS)
add("I31", "ion_field", "O2m + M -> O2 + M + electron", A=2.7e-16, bb=0.5, C=5590, tv="Tion", tb="M", src=AERTS,
    notes="Collisional detachment 2.7e-16 (Tion/300)^0.5 exp(-5590/Tion) m3/s, as methane_reforming R319.")
ion("I32", "O + CO3m -> CO2 + O2m", 8.0e-17, AERTS)
ion("I33", "O + CO4m -> CO3m + O2", 1.1e-16, AERTS)
ion("I34", "O + CO4m -> CO2 + O2 + Om", 1.4e-17, AERTS)
ion("I35", "O + CO4m -> CO2 + O3m", 1.4e-17, AERTS)
ion("I36", "Om + O3 -> O3m + O", 8.0e-16, AERTS)
ion("I37", "Om + O3 -> O2 + O2 + electron", 3.0e-16, AERTS)
ion("I38", "O2m + O3 -> O3m + O2", 4.0e-16, AERTS)
add("I39", "three_body", "Om + O2 + M -> O3m + M", A=3.0e-40, bb=-1, C=0, tb="M", src=AERTS)
# ion-ion neutralisation: Aerts values where read, otherwise the UMIST generic 7.51e-14 (T/300)^-0.5 m3/s (status A)
known = {("O2p", "O2m"): [("O2 + O2", 2.0e-13), ("O2 + O + O", 4.2e-13)], ("O2p", "Om"): [("O2 + O", 1.0e-13), ("O + O + O", 2.6e-14)],
         ("O2p", "O3m"): [("O2 + O3", 2.0e-13)], ("CO2p", "CO3m"): [("CO2 + CO2 + O", 5.0e-13)], ("CO2p", "CO4m"): [("CO2 + CO2 + O2", 5.0e-13)],
         ("C2O4p", "CO3m"): [("CO2 + CO2 + CO2 + O", 5.0e-13)], ("C2O4p", "CO4m"): [("CO2 + CO2 + CO2 + O2", 5.0e-13)],
         ("C2O4p", "O2m"): [("CO2 + CO2 + O2", 6.0e-13)], ("O2p", "CO4m"): [("CO2 + O2 + O2", 3.0e-13)]}
NEUT = dict(CO2p="CO2", COp="CO", O2p="O2", Op="O", C2O4p="CO2 + CO2", CO4p="CO2 + O2", Om="O", O2m="O2", O3m="O3", CO3m="CO2 + O", CO4m="CO2 + O2")
ni = 0
for cp in ("CO2p", "COp", "O2p", "Op", "C2O4p", "CO4p"):
    for an in ("Om", "O2m", "O3m", "CO3m", "CO4m"):
        ni += 1
        if (cp, an) in known:
            for j, (pr, A) in enumerate(known[(cp, an)]):
                ion("II%02d%s" % (ni, "abc"[j]), "%s + %s -> %s" % (cp, an, pr), A, AERTS)
        else:
            ion("II%02d" % ni, "%s + %s -> %s + %s" % (cp, an, NEUT[cp], NEUT[an]), 7.51e-14, UMIST + " generic mutual neutralisation", bb=-0.5, st="A",
                notes="UNVERIFIED: generic estimate; products the parent neutrals.")


# ---------------------------------------------------------------- heat of each row from the formation enthalpies
def parse(eq):
    l, r = eq.split(" -> "); f = lambda s: [t.strip() for t in s.split(" + ")]
    return f(l), f(r)


def dH(eq):
    l, r = parse(eq)
    hs = lambda side: sum(HF[t] for t in side if t != "M")
    if any(HF.get(t, 0) is None for t in l + r if t != "M"): return None
    return hs(r) - hs(l)


for R in ROWS:
    if R["heat_eV"] is not None: continue
    d = dH(R["reaction"])
    if R["type"] == "electron_table" or R["type"] == "electron_Te":
        el = float(R["energy_loss_eV"]) if R["energy_loss_eV"] not in ("", None) else 0.0
        if "ENERGY LOSS ONLY" in R["notes"]: R["heat_eV"] = el      # all to heat (relaxation, quenching)
        elif d is None: R["heat_eV"] = 0.0
        elif R["type"] == "electron_Te":   # recombination / attachment: the released energy, electron at rest
            R["heat_eV"] = max(-d, 0.0)
        else: R["heat_eV"] = max(el - d, 0.0) if el else max(-d, 0.0)
    else:
        R["heat_eV"] = 0.0 if d is None else -d
    R["heat_eV"] = round(R["heat_eV"], 5)

# ---------------------------------------------------------------- write
cols = ["id", "type", "reaction", "A_SI", "b", "C_K", "temperature_variable", "third_body", "energy_loss_eV", "lxcat_process",
        "branching", "source", "status", "notes", "bTe", "table", "heat_eV"]
SPEC = ["electron", "CO2p", "COp", "O2p", "Op", "C2O4p", "CO4p", "Om", "O2m", "O3m", "CO3m", "CO4m",
        "CO", "O", "O1D", "O2", "O3", "C", "COa", "CO2"]
for var in ("vib", "novib"):
    rows = [R for R in ROWS if R["variant"] in ("both", var)]
    with open(H + "/mechanism_%s.csv" % var, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore"); w.writeheader(); [w.writerow(R) for R in rows]
    used = set()
    for R in rows:
        l, r = parse(R["reaction"]); used |= {t for t in l + r if t != "M"}
    print(var, len(rows), "reactions;", len(used), "species")
with open(H + "/species.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["name", "charge", "mass_amu", "composition", "role", "D_m2s", "mu_m2Vs", "Hf_eV", "Ev_eV", "source", "notes"])
    for s in SPEC + VIB:
        z = CHG.get(s, 0)
        if s == "electron": D, mu = "", ""
        elif z: mu = K0(s); D = mu*KB*300/QE; D, mu = "%.4e" % D, "%.4e" % mu
        else: D, mu = "%.4e" % Dbin(s if s in LJ else "CO2"), ""
        role = "background" if s == "CO2" else ("vib" if s in VIB else "solved")
        src = ("Langevin K0 = 13.876/sqrt(alpha mu) at 1 atm 300 K, alpha(CO2) 2.507 A3 (CCCBDB)" if z and s != "electron" else
               "Chapman-Enskog binary D with CO2 at 1 atm 300 K, LJ from LoKI-GM Databases, Neufeld Omega(1,1)" if s != "electron" else "boltzmann/electrons.dat")
        w.writerow([s, z, MASS[s], COMP[s], role, D, mu, "" if HF.get(s) is None else "%.5f" % HF[s], "%.5f" % EVIB.get(s, 0), src,
                    ("vibrational level, variant vib only" if s in VIB else "")])
print("levels: E(v1) %.4f eV, E(v21) %.4f eV; e-V rows %d pairs; V-V asym pairs %d" % (EV[1], EV[21], nEV, nVV))
