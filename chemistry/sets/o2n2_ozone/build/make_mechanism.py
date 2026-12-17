"""Build mechanism.csv for ozone generation in O2 and O2/N2 mixtures of any ratio (DBD, ~1 atm).

Usage:  python make_mechanism.py mechanism.csv [--xO2 1.0]

Rates are entered in the units of their sources (cm3/s, cm6/s, s-1) or, for LoKI-GM rows,
converted back from the LoKI SI value to cm units with the factor shown; add() converts to SI:
order 1 -> s-1, order 2 -> cm3/s -> m3/s (x1e-6), order 3 -> cm6/s -> m6/s (x1e-12).
k = A_SI (T/300)^b exp(-C_K/T), T = the column temperature_variable.

The only mixture-dependent rows are the two products of the Phelps 4.5 eV (Herzberg) excitation,
whose branching depends on whether O2 or N2 quenches the Herzberg states (see notes.md, conflict C3).
--xO2 is the O2 mole fraction of the O2/N2 background (1.0 = pure O2, 0.21 = dry air).
Every other row is mixture independent; the explicit third-body columns carry the composition.

Pressure-dependent (fall-off) rows and the N4+ + N2 row are fitted here, at run time, from the
source parameters, so every fitted number can be regenerated.
"""
import argparse, csv, math
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--xO2", type=float, default=1.0)
args = ap.parse_args()
xO2 = args.xO2
assert 0.0 <= xO2 <= 1.0

rows = []
EV = 11604.518          # K per eV
NREF = 2.446e19         # cm-3, 1 atm 300 K, density used for fall-off folding

# ------------------------------------------------------------------ source strings
K92 = "Kossyi et al. 1992 PSST 1 207, eq. ({})"
IU = "Atkinson et al. 2004 ACP 4 1461, Table 1 reaction {}"
JPL = "Burkholder et al. 2019 JPL Publication 19-5, Table 1 (bimolecular) entry {}"
JPLT = "Burkholder et al. 2019 JPL Publication 19-5, Table 2-1 (termolecular) note {}"
H99 = "Herron 1999 JPCRD 28 1453, Table {}"
HGS = "Herron & Green 2001 PCPP 21 459, as tabulated in Sakiyama et al. 2012 J. Phys. D 45 425201 Table 2 ({})"
S12 = "Sakiyama et al. 2012 J. Phys. D 45 425201 Table 2 ({}), citing {}"
D23 = "Dias et al. 2023 PSST 32 084003 scheme, LoKI-GM file Input/Oxygen/oxygen_novib.chem (original: {})"
G19 = "Guerra et al. 2019 PSST 28 073001 scheme, LoKI-GM file Input/Nitrogen/nitrogen_mod.chem"
P13 = "Pancheshnyi 2013 J. Phys. D 46 155201, Table 2 process ({})"
PH = "Phelps database, LXCat (lxcat/air_Phelps.txt)"
ISTX = "IST-Lisbon database, LXCat, file lxcat/IST-Lisbon_O2_extra.txt ({})"
IST3 = "IST-Lisbon database, LXCat, file lxcat/IST-Lisbon_O3_extra.txt (Gousset et al. 1991 J. Phys. D 24 290)"
LOP = "Lopaev et al. 2011 J. Phys. D 44 015201, sec. 4 and fig. 9"


def add(typ, rxn, A=None, order=2, b=0.0, C=0.0, tv="Tg", third="", eloss="", lx="", br="1", src="", st="V", notes=""):
    if A is None:
        Asi = ""
    else:
        Asi = "%.4e" % (A * {1: 1.0, 2: 1e-6, 3: 1e-12}[order])
    rows.append(dict(type=typ, reaction=rxn, A_SI=Asi,
                     b="" if A is None else "%g" % b, C_K="" if A is None else "%g" % C,
                     temperature_variable=tv, third_body=third, energy_loss_eV=eloss,
                     lxcat_process=lx, branching=br, source=src, status=st, notes=notes))


def fit_abc(kfun, T1=300.0, T2=500.0, n=41):
    """Least-squares fit of ln k = ln A + b ln(T/300) - C/T; returns A, b, C and max rel. deviation."""
    T = np.linspace(T1, T2, n)
    y = np.log([kfun(t) for t in T])
    M = np.vstack([np.ones_like(T), np.log(T / 300.0), -1.0 / T]).T
    c, *_ = np.linalg.lstsq(M, y, rcond=None)
    A, b, C = math.exp(c[0]), c[1], c[2]
    dev = max(abs(A * (t / 300) ** b * math.exp(-C / t) / kfun(t) - 1) for t in T)
    return A, b, C, dev


def troe(k0, kinf, Fc, N=NREF):
    """IUPAC (Atkinson et al. 2004, sec. 2) fall-off: k = k0N kinf/(k0N+kinf) * Fc^(1/(1+(log(k0N/kinf)/Nc)^2))."""
    def k(T):
        a, c = k0(T) * N, kinf(T)
        Nc = 0.75 - 1.27 * math.log10(Fc)
        return a * c / (a + c) * Fc ** (1.0 / (1.0 + (math.log10(a / c) / Nc) ** 2))
    return k


# ================================================================ 1. electron impact, Boltzmann tables
T = "electron_table"
add(T, "electron + N2 -> electron + electron + N2p", tv="Te", eloss="15.6", lx="E + N2 -> E + E + N2+, Ionization", src=PH + "; Rapp & Englander-Golden 1965 per file comment",
    notes="Total ionization; rate from Boltzmann solver vs mean energy or E/N.")
add(T, "electron + O2 -> electron + electron + O2p", tv="Te", eloss="12.06", lx="E + O2 -> E + E + O2+, Ionization", src=PH,
    notes="Total ionization (IST-Lisbon: 12.1 eV, same Phelps origin).")
add(T, "electron + O2 -> Om + O", tv="Te", lx="E + O2 -> O-+O, Attachment", src=PH + "; Kossyi eq. (23)",
    notes="2-body dissociative attachment.")
add(T, "electron + O2 -> electron + O2a", tv="Te", eloss="0.977", lx="E + O2 -> E + O2(a1), Excitation", src=PH + "; Kossyi eq. (5)")
add(T, "electron + O2 -> electron + O2b", tv="Te", eloss="1.627", lx="E + O2 -> E + O2(b1), Excitation", src=PH + "; Kossyi eq. (6)")
# --- 4.5 eV Herzberg states (O2(A3Su+,C3Du,c1Su-)): mixture-dependent product mapping
kq_O2 = 2.3e-13      # cm3/s, total O2(Hz)+O2, Vasiljeva 2004 via LoKI (0.23+1.86+0.21)e-19 m3/s
kq_N2 = 3.0e-13      # cm3/s, Kossyi (133) O2(A,c,C)+N2 -> O2(b)+N2
f = kq_O2 * xO2 / (kq_O2 * xO2 + kq_N2 * (1 - xO2)) if xO2 > 0 else 0.0
brA = 1.86 / 2.30 * f
brB = 0.21 / 2.30 * f + (1 - f)
hz_note = ("MIXTURE_DEPENDENT PRODUCT MAPPING (generated for xO2 = %.3f): 4.5 eV = Herzberg A3Su+/C3Du/c1Su- states (IST-Lisbon label O2(A3Su+,C3Du,c1Su-)), not a species here (lifetime ~0.2 us at 1 atm). "
           "Fraction quenched by O2 f = %.4f from k(O2) = 2.3e-13 (Vasiljeva 2004 via LoKI) and k(N2) = 3e-13 cm3/s (Kossyi 133). O2 quench products (LoKI) 0.809 O2a, 0.091 O2b, 0.100 O2; N2 quench product O2b (Kossyi 133). "
           "Branchings sum to 1 - 0.1f, the rest returns ground-state O2 (energy loss only). Regenerate with make_mechanism.py --xO2 for another mixture. Conflict C3.") % (xO2, f)
add(T, "electron + O2 -> electron + O2a", tv="Te", eloss="4.5", lx="E + O2 -> E + O2(4.5eV), Excitation", br="%.4f" % brA,
    src=PH + "; products " + D23.format("Vasiljeva et al. 2004") + "; Kossyi eq. (133)", notes=hz_note)
add(T, "electron + O2 -> electron + O2b", tv="Te", eloss="4.5", lx="E + O2 -> E + O2(4.5eV), Excitation", br="%.4f" % brB,
    src=PH + "; products " + D23.format("Vasiljeva et al. 2004") + "; Kossyi eq. (133)", notes="Second branch of the 4.5 eV process (see previous row).")
add(T, "electron + O2 -> electron + O + O", tv="Te", eloss="6.0", lx="E + O2 -> E + O2(6.0eV), Excitation", src=PH + "; channel assignment Kossyi eq. (13), IST-Lisbon label and Dias et al. 2023",
    notes="Dissociation to 2 O(3P); IST-Lisbon label E + O2 -> E + O(3P)+O(3P). Heat release 6.0-5.12 = 0.88 eV.")
add(T, "electron + O2 -> electron + O + O1D", tv="Te", eloss="8.4", lx="E + O2 -> E + O2(8.4eV), Excitation", src=PH + "; channel assignment Kossyi eq. (14), IST-Lisbon label and Dias et al. 2023",
    notes="Dissociation to O(3P)+O(1D); IST-Lisbon label E + O2 -> E + O(3P)+O(1D).")
add(T, "electron + O2 -> electron + O + O", tv="Te", eloss="9.97", lx="E + O2 -> E + O2(9.97eV), Excitation", br="0.69", src=PH + "; channel Kossyi eq. (15); O(1S) fate Kossyi eqs. (153)-(154)",
    notes="PRODUCT MAPPING: Kossyi assigns 9.7-12.1 eV states to O(3P)+O(1S); O(1S)+O2 gives O(3P):O(1D) = 0.69:0.31 (Kossyi). IST-Lisbon/LoKI treat 9.97 eV as energy loss only; conflict C4.")
add(T, "electron + O2 -> electron + O + O1D", tv="Te", eloss="9.97", lx="E + O2 -> E + O2(9.97eV), Excitation", br="0.31", src=PH + "; Kossyi eqs. (15),(153)-(154)",
    notes="Second branch of the 9.97 eV process.")
for lab, thr in (("N2(A3,v0-4)", "6.17"), ("N2(A3,v5-9)", "7.00"), ("N2(A3,v10-)", "7.80")):
    add(T, "electron + N2 -> electron + N2A", tv="Te", eloss=thr, lx="E + N2 -> E + %s, Excitation" % lab, src=PH + "; lumping Kossyi eq. (1)")
for lab, thr in (("N2(B3)", "7.35"), ("N2(W3)", "7.36"), ("N2(B'3)", "8.16")):
    add(T, "electron + N2 -> electron + N2B", tv="Te", eloss=thr, lx="E + N2 -> E + %s, Excitation" % lab, src=PH + "; lumping Kossyi eq. (2)",
        notes="W3 and B'3 cascade to B3 (Kossyi eq. 2)." if lab != "N2(B3)" else "")
for lab, thr in (("N2(a'1)", "8.40"), ("N2(a1)", "8.55"), ("N2(w1)", "8.89")):
    add(T, "electron + N2 -> electron + N2ap", tv="Te", eloss=thr, lx="E + N2 -> E + %s, Excitation" % lab, src=PH + "; lumping Kossyi eq. (3)",
        notes="a1 and w1 cascade to a'1 (Kossyi eq. 3)." if lab != "N2(a'1)" else "")
for lab, thr in (("N2(C3)", "11.03"), ("N2(E3)", "11.87"), ("N2(a''1)", "12.25")):
    add(T, "electron + N2 -> electron + N2C", tv="Te", eloss=thr, lx="E + N2 -> E + %s, Excitation" % lab, src=PH + "; lumping Kossyi eq. (4)",
        notes="E3 and a''1 cascade to C3 (Kossyi eq. 4)." if lab != "N2(C3)" else "")
add(T, "electron + N2 -> electron + N + N2D", tv="Te", eloss="13.0", lx="E + N2 -> E + N2(SUM), Excitation", src=PH + " (comment: sum of singlet states, Zipf-McLaughlin 1978); products as Kossyi eq. (8)",
    notes="PRODUCT MAPPING (assumption): singlet sum above 12 eV predissociates; N(4S)+N(2D) assigned. Kossyi eqs. (7)-(9) also allow 2N(4S) and N+N(2P).")
add(T, "electron + O3 -> electron + O + O2", tv="Te", eloss="6.0", lx="E + Oxygen -> E + O2 + O (O3(X) -> O2(X) + O(3P)), Excitation", src=IST3,
    notes="TRACE TARGET: compute the rate from the EEDF but keep O3 out of the electron energy balance unless x(O3) > ~1%. No measured cross section exists (Eliasson et al. 1987 sec. 11.1); "
          "alternatives are Kossyi (19) k = 10 x (k13+k14+k15) and Eliasson et al. 1987 rho8/rho7 = 8 (range 4-30). Conflict C9.")
add(T, "electron + O2a -> electron + O + O", tv="Te", eloss="5.023", lx="E + Oxygen -> E + 2O (O2(a1Dg) -> 2O(3P)), Excitation", src=ISTX.format("Tashiro & Morokuma 2006"),
    notes="TRACE TARGET (O2a); matters only in pure O2 when O2a exceeds ~1e-3 of the gas.")
add(T, "electron + O2a -> electron + O + O1D", tv="Te", eloss="7.423", lx="E + Oxygen -> E + O + O* (O2(a1Dg) -> O(3P) +O(1D)), Excitation", src=ISTX.format("threshold-shifted Phelps"),
    notes="TRACE TARGET (O2a).")
add(T, "electron + O2a -> Om + O", tv="Te", lx="E + Oxygen -> O- + O (O2(a1Dg) -> O- + O(3P)), Attachment", src=ISTX.format("Burrow 1973"),
    notes="TRACE TARGET (O2a).")
add(T, "electron + O2a -> electron + electron + O2p", tv="Te", eloss="11.2", lx="E + Oxygen -> E + E + O2+ (O2(a1Dg) -> O2+), Ionization", src=ISTX.format("Gousset et al. 1991"),
    notes="TRACE TARGET (O2a).")
add(T, "electron + O2b -> electron + O + O", tv="Te", eloss="4.373", lx="E + Oxygen -> E + 2O (O2(b1Sg+) -> 2O(3P)), Excitation", src=ISTX.format("Tashiro & Morokuma 2006"),
    notes="TRACE TARGET (O2b).")
add(T, "electron + O2b -> electron + O + O1D", tv="Te", eloss="6.773", lx="E + Oxygen -> E + O + O* (O2(b1Sg+) -> O(3P) + O(1D)), Excitation", src=ISTX.format("threshold-shifted Phelps"),
    notes="TRACE TARGET (O2b).")
add(T, "electron + N2 -> electron + N2", tv="Te", eloss="0.02-2.35", lx="E + N2 -> E + N2(rot); N2(v1); N2(v1res); N2(v2)...N2(v8)", src=PH,
    notes="ENERGY LOSS ONLY, no species change. N2(v) not tracked.")
add(T, "electron + O2 -> electron + O2", tv="Te", eloss="0.02-0.75", lx="E + O2 -> E + O2(rot); O2(v1); O2(v1res); O2(v2); O2(v2res); O2(v3); O2(v4)", src=PH,
    notes="ENERGY LOSS ONLY, no species change. O2(v) not tracked (notes.md sec. 3).")
add(T, "electron + N2 -> electron + N2", tv="Te", eloss="18.8", lx="E + N2 -> E + E + N2+(B2SIGMA), Ionization", src=PH + " (comment: Borst-Zipf)",
    notes="Do NOT add a second N2p source: partial (emission) cross section contained in the total ionization. Energy loss only (or omit).")

# ================================================================ 2. electron reactions with analytic Te forms
E = "electron_arrhenius_Te"
add(E, "electron + N2p -> N + N", 2.8e-7, b=-0.5, tv="Te", src=K92.format(38))
add(E, "electron + N2p -> N + N2D", 2.0e-7, b=-0.5, tv="Te", src=K92.format(39))
kO2p = 2.2e-8 * math.sqrt(EV / 300.0)  # 2.2e-14 m3/s Te[eV]^-0.5 (LoKI powerElectronTemp, Te in eV) -> Te in K form
add(E, "electron + O2p -> O + O", 0.36 * kO2p, b=-0.5, tv="Te", br="0.36", src=D23.format("Gudmundsson 2004; Petrignani 2005"),
    notes="Total 2.2e-8 Te[eV]^-0.5 cm3/s, 0.36:0.64 branching. Kossyi (40) 2e-7 (300/Te) to O+O; conflict C10.")
add(E, "electron + O2p -> O + O1D", 0.64 * kO2p, b=-0.5, tv="Te", br="0.64", src=D23.format("Gudmundsson 2004; Petrignani 2005"))
add(E, "electron + N4p -> N2 + N2", 2.0e-6, b=-0.5, tv="Te", src=K92.format(29))
add(E, "electron + O4p -> O2 + O2", 1.4e-6, b=-0.5, tv="Te", src=K92.format(30))
add(E, "electron + O2pN2 -> O2 + N2", 1.3e-6, b=-0.5, tv="Te", src=K92.format(34) + " with k34 -> k31", notes="Kossyi sets k34 = k31 = 1.3e-6 (300/Te)^0.5 cm3/s.")
for ion, nt in (("N2p", "N2"), ("O2p", "O2")):
    add(E, "electron + electron + %s -> electron + %s" % (ion, nt), 1e-19, order=3, b=-4.5, tv="Te", third="electron", src=K92.format(43),
        notes="Third body is an electron; negligible at Te > 1 eV.")
    add(E, "electron + %s + M -> %s + M" % (ion, nt), 6e-27, order=3, b=-1.5, tv="Te", third="M", src=K92.format(44))
add(E, "electron + O2 + O2 -> O2m + O2", 1.4e-29, order=3, b=-1.0, C=700.0, tv="Te", third="O2", src=K92.format(45),
    notes="SPECIAL_FORM: k = 1.4e-29 (300/Te) exp(-600/Tg) exp(700(Te-Tg)/(Te Tg)) cm6/s = [A (Te/300)^-1 exp(-700/Te)] x exp(+100/Tg); multiply the tabulated value by exp(100/Tg). "
          "Alternative: Phelps 3-body table 'E + O2, Attachment' (M = O2 only); use one or the other.")
add(E, "electron + O2 + N2 -> O2m + N2", 1.07e-31, order=3, b=-2.0, C=1500.0, tv="Te", third="N2", src=K92.format(46),
    notes="SPECIAL_FORM: k = 1.07e-31 (300/Te)^2 exp(-70/Tg) exp(1500(Te-Tg)/(Te Tg)) cm6/s = [A (Te/300)^-2 exp(-1500/Te)] x exp(+1430/Tg); multiply by exp(1430/Tg).")
add(E, "electron + O3 -> O2m + O", 1e-9, tv="Te", src=K92.format(50), notes="Constant; probably an upper estimate (conflict C9). Matters in pure O2 at high O3 (Huang 2016 attributes yield loss to it).")
add(E, "electron + O3 -> Om + O2", 1e-11, tv="Te", src=K92.format(51))
add(E, "electron + O + O2 -> Om + O2", 1e-31, order=3, tv="Te", third="O2", src=K92.format(47))
add(E, "electron + O + O2 -> O2m + O", 1e-31, order=3, tv="Te", third="O", src=K92.format(48))

# ================================================================ 3. negative ions
I = "ion_field"; Nn = "neutral"; TB = "three_body"
add(I, "O2m + N2 -> O2 + N2 + electron", 1.9e-12, b=0.5, C=4990, tv="Tion", src=K92.format(56),
    notes="Collisional detachment; Tion -> Tg at zero field. Pancheshnyi (A.1) air fit 1.24e-11 exp(-(179/(8.8+E/N[Td]))^2) cm3/s; do not add both.")
add(I, "O2m + O2 -> O2 + O2 + electron", 2.7e-10, b=0.5, C=5590, tv="Tion", src=K92.format(57),
    notes="Pancheshnyi 2013 (A.1) oxygen fit k = 1.24e-11 exp(-(259/(14.6+E/N[Td]))^2) cm3/s (total O2- detachment in pure O2, 1 bar, 300 K) is the recommended E/N form for O2-rich gas.")
add(I, "Om + O2 -> O2m + O", 6.9e-11, C=round(1.40 * EV), tv="Tion", src=P13.format(22),
    notes="k = k0 exp(-1.40 eV/theta), theta = ion temperature in field direction. E/N form (A.2): 6.96e-11 exp(-(198/(5.6+E/N))^2) cm3/s.")
add(I, "Om + N2 -> N2O + electron", 1.16e-12, C=round(0.076 * EV), tv="Tion", src=P13.format(27),
    notes="E/N form (A.3): 1.16e-12 exp(-(48.9/(11+E/N))^2) cm3/s.")
add(I, "Om + O2 + M -> O3m + M", 1.1e-30, order=3, b=-1.0, tv="Tion", third="M", src=K92.format(235),
    notes="Field suppression per Pancheshnyi 2013 (A.4): 1.1e-30 exp(-(E/N/65 Td)^2) cm6/s; prefer that factor when E/N is available.")
add(I, "O2m + O2 + M -> O4m + M", 3.5e-31, order=3, b=-1.0, tv="Tion", third="M", src=K92.format(234))
add(I, "O4m + M -> O2m + O2 + M", 1e-10, C=1044, tv="Tion", third="M", src=K92.format(262), notes="Two-body in [O4-][M]; M = N2 + O2.")
add(Nn, "O4m + O -> O3m + O2", 4e-10, src=K92.format(263))
add(Nn, "O4m + O -> Om + O2 + O2", 3e-10, src=K92.format(265))
add(Nn, "O4m + O2a -> O2m + O2 + O2", 1e-10, src=K92.format(266), notes="Kossyi gives O2(a,b) jointly.")
add(Nn, "O4m + O2b -> O2m + O2 + O2", 1e-10, src=K92.format(266))
add(Nn, "Om + O -> O2 + electron", 5e-10, src=K92.format(68), notes="Spread 1.4e-10 (Capitelli via Sakiyama) to 1.3e-9 (Fridman via LoKI); conflict C11.")
add(Nn, "Om + N -> NO + electron", 2.6e-10, src=K92.format(69))
add(Nn, "Om + O2a -> O3 + electron", 3e-10, src=K92.format(62), notes="LoKI/Dias use 0.75 x 1.9e-10 (Eliasson 1986).")
add(Nn, "Om + O2a -> O2m + O", 1e-10, src=K92.format(242))
add(Nn, "Om + O2b -> O + O2 + electron", 6.9e-10, src=K92.format(63))
add(Nn, "Om + N2A -> O + N2 + electron", 2.2e-9, src=K92.format(64))
add(Nn, "Om + N2B -> O + N2 + electron", 1.9e-9, src=K92.format(65))
add(Nn, "Om + O2 -> O3 + electron", 5e-15, src=K92.format(72), notes="LoKI and Sakiyama use 1e-12 (Fridman); conflict C11.")
add(Nn, "Om + NO -> NO2 + electron", 2.6e-10, src=K92.format(73))
add(Nn, "Om + O3 -> O3m + O", 5.3e-10, src=K92.format(243))
add(Nn, "Om + O3 -> O2 + O2 + electron", 3e-10, src=S12.format("R81", "Capitelli et al. 2000"), notes="Sakiyama value 3e-16 m3/s; primary not read.")
add(Nn, "O2m + O -> O3 + electron", 1.5e-10, src=K92.format(66))
add(Nn, "O2m + O -> Om + O2", 3.3e-10, src=K92.format(237))
add(Nn, "O2m + N -> NO2 + electron", 5e-10, src=K92.format(67))
add(Nn, "O2m + O2a -> O2 + O2 + electron", 2e-10, src=K92.format(58))
add(Nn, "O2m + O2b -> O2 + O2 + electron", 3.6e-10, src=K92.format(59))
add(Nn, "O2m + N2A -> O2 + N2 + electron", 2.1e-9, src=K92.format(60))
add(Nn, "O2m + N2B -> O2 + N2 + electron", 2.5e-9, src=K92.format(61))
add(Nn, "O2m + O3 -> O3m + O2", 4e-10, src=K92.format(238))
add(Nn, "O3m + O -> O2 + O2 + electron", 3e-10, src=K92.format(70))
add(Nn, "O3m + O -> O2m + O2", 3.2e-10, src=K92.format(247))

# ================================================================ 4. positive-ion conversion
add(I, "N2p + N2 + N2 -> N4p + N2", 5e-29, order=3, tv="Tion", third="N2", src=K92.format(165), notes="No T dependence given; third body N2 only.")
add(I, "N2p + O2 -> O2p + N2", 6e-11, b=-0.5, tv="Tion", src=K92.format(197))
add(I, "N2p + O3 -> O2p + O + N2", 1e-10, tv="Tion", src=K92.format(200))
add(I, "N4p + O2 -> O2p + N2 + N2", 2.5e-10, tv="Tion", src=K92.format(222))
kN4 = lambda t: 10 ** (-14.6 + 0.0036 * (t - 300.0))
A, b, C, dev = fit_abc(kN4, 300, 900)
add(I, "N4p + N2 -> N2p + N2 + N2", A, b=round(b, 4), C=round(C, 1), tv="Tion", src=K92.format(221) + "; A-b-C fitted here",
    notes="SPECIAL_FORM: Kossyi log10 k[cm3/s] = -14.6 + 0.0036 (T - 300), 300-900 K; least-squares fit over 300-900 K, max dev %.0f%%; evaluate with min(Tion, 900 K)." % (100 * dev))
add(I, "O2p + O2 + O2 -> O4p + O2", 2.4e-30, order=3, b=-3.2, tv="Tion", third="O2", src=K92.format(167))
add(I, "O2p + O2 + N2 -> O4p + N2", 5.5e-31, order=3, b=-2.7, tv="Tion", third="N2", src=S12.format("R178", "Bohringer et al. 1983"),
    notes="Sakiyama gives M generic (5.5e-43 m6/s); assigned to M = N2 only so the O2 third body is not counted twice with Kossyi (167).")
add(I, "O2p + N2 + N2 -> O2pN2 + N2", 0.9e-30, order=3, b=-2.0, tv="Tion", third="N2", src=K92.format(168))
add(I, "O2pN2 + N2 -> O2p + N2 + N2", 1.1e-6, b=-5.3, C=2357, tv="Tion", src=K92.format(231))
add(I, "O2pN2 + O2 -> O4p + N2", 1e-9, tv="Tion", src=K92.format(232))
add(I, "O4p + N2 -> O2pN2 + O2", 4.61e-12, b=2.5, C=2650, tv="Tion", src=K92.format(226))
add(I, "O4p + O2 -> O2p + O2 + O2", 3.3e-6, b=-4.0, C=5030, tv="Tion", src=K92.format(227))
add(Nn, "O4p + O2a -> O2p + O2 + O2", 1e-10, src=K92.format(228), notes="Kossyi gives O2(a,b) jointly.")
add(Nn, "O4p + O2b -> O2p + O2 + O2", 1e-10, src=K92.format(228))
add(Nn, "O4p + O -> O2p + O3", 3e-10, src=K92.format(229))

# ================================================================ 5. ion-ion recombination (Kossyi sec. 2.7)
neg = {"Om": ["O"], "O2m": ["O2"], "O3m": ["O3"]}
pos_s = {"N2p": ["N2"], "O2p": ["O2"]}
pos_c = {"N4p": ["N2", "N2"], "O4p": ["O2", "O2"], "O2pN2": ["O2", "N2"]}
for a, apr in neg.items():
    for p, pp in pos_s.items():
        add(Nn, "%s + %s -> %s" % (a, p, " + ".join(apr + pp)), 2e-7, b=-0.5, src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process I")
for a, apr in neg.items():
    for p, pp in pos_c.items():
        add(Nn, "%s + %s -> %s" % (a, p, " + ".join(apr + pp)), 1e-7, src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process II")
for p, pp in pos_s.items():
    add(Nn, "O4m + %s -> %s" % (p, " + ".join(["O2", "O2"] + pp)), 1e-7, src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process III (k_III -> k_II)")
for p, pp in pos_c.items():
    add(Nn, "O4m + %s -> %s" % (p, " + ".join(["O2", "O2"] + pp)), 1e-7, src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process IV",
        notes="Kossyi prints k_IV ~ 1e-7 'cm2 s-1', evidently a misprint for cm3 s-1.")
for a, apr in (("Om", "O"), ("O2m", "O2")):
    for p, pp in (("N2p", "N2"), ("O2p", "O2")):
        add(TB, "%s + %s + M -> %s + %s + M" % (a, p, apr, pp), 2e-25, order=3, b=-2.5, third="M", src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process V",
            notes="Kossyi applies V and VI only to simple ions; conflict C12.")
add(TB, "Om + N2p + M -> N2O + M", 2e-25, order=3, b=-2.5, third="M", src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process VI(b)")
add(TB, "Om + O2p + M -> O3 + M", 2e-25, order=3, b=-2.5, third="M", src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process VI(b)")

# ================================================================ 6. O / O2 / O3 neutral chemistry
add(TB, "O + O2 + N2 -> O3 + N2", 5.6e-34, order=3, b=-2.6, third="N2", src=IU.format(1),
    notes="IUPAC 100-300 K, extrapolated above 300 K. JPL 19-5 (air) 6.1e-34 (T/298)^-2.4; Kossyi (94) 6.2e-34 (300/T)^2; conflict C1.")
add(TB, "O + O2 + O2 -> O3 + O2", 6.0e-34, order=3, b=-2.6, third="O2", src=IU.format(1),
    notes="Eliasson/Dias 6.4e-35 exp(663/T) gives 5.8e-34 at 300 K; Kossyi (95) 6.9e-34 (300/T)^1.25. Dias splits 0.67 into vibrationally excited O3* (not tracked; notes.md sec. 3).")
add(TB, "O + O2 + O -> O3 + O", 2.1e-34, order=3, C=-345, third="O", src=D23.format("Eliasson & Kogelschatz 1986"),
    notes="LoKI arrheniusGasTemp 2.10e-46 m6/s exp(345/Tg).")
kO3M = lambda t: 1.66e-34 * math.exp(t / 300.0)
A, b, C, dev = fit_abc(kO3M, 300, 600)
add(TB, "O + O2 + O3 -> O3 + O3", A, order=3, b=round(b, 4), C=round(C, 1), third="O3", src=D23.format("Belmonte et al. 1997") + "; A-b-C fitted here",
    notes="SPECIAL_FORM: LoKI expGasTemp k = 1.66e-46 exp(Tg/300) m6/s (rises with T, unlike every other third body); fitted 300-600 K, max dev %.1f%%. O3 as third body matters only in pure O2 at x(O3) > ~1%%; no evaluated value exists (IUPAC and JPL give N2 and O2 only)." % (100 * dev))
add(Nn, "O + O3 -> O2 + O2", 8.0e-12, C=2060, src=IU.format(2) + "; identical in " + JPL.format("O + O3 (note A1)"),
    notes="IUPAC 200-400 K, JPL data 220-409 K. Eliasson-Kogelschatz 1.8e-11 exp(-2300/T) (Eliasson et al. 1987 eq. 24) is 39% higher at 500 K; LoKI splits it 0.5/0.33/0.17 to O2/O2a/O2b. Conflict C2.")
add(Nn, "O1D + O3 -> O2 + O2", 1.2e-10, src=IU.format(4) + "; Kossyi (148)")
add(Nn, "O1D + O3 -> O2 + O + O", 1.2e-10, src=IU.format(4) + "; Kossyi (147)")
add(Nn, "O2a + O3 -> O2 + O2 + O", 5.2e-11, C=2840, src=IU.format(8) + "; identical in " + JPL.format("O2(1Delta) + O3 (A75)"),
    notes="IUPAC 280-360 K. Kossyi (120) 9.7e-13 exp(-1564/T) is 4x lower at 500 K; conflict C5.")
add(Nn, "O2b + O3 -> O2 + O2 + O", 3.5e-11, C=135, src=JPL.format("O2(1Sigma) + O3 (A82)") + "; products Kossyi (126)",
    notes="JPL 210-370 K, k298 = 2.2e-11 equal to IUPAC reaction 10 (T-independent there). JPL form chosen for its temperature dependence. Kossyi 1.8e-11; LoKI/Eliasson 1.5e-11.")
add(Nn, "O3 -> O + O2", 3.92e-10, C=11400, third="M", src=S12.format("R577", "Jeong et al. 2000"),
    notes="Thermal decomposition O3 + M; two-body in [O3][M], M = total density; Sakiyama 3.92e-16 m3/s exp(-11400/Tg). Gives 4e-3 s-1 at 400 K and 1.2 s-1 at 500 K for N = 2.446e25 m-3; primary not read; conflict C6.")
add(TB, "O + O + N2 -> O2 + N2", 2.76e-34, order=3, C=-720, third="N2", src=K92.format(91))
add(TB, "O + O + O2 -> O2 + O2", 2.45e-31 * 300 ** -0.63, order=3, b=-0.63, third="O2", src=K92.format(92),
    notes="Kossyi 2.45e-31 T^-0.63 cm6/s. LoKI (Eliasson/Feoktistov) 3.81e-30 T^-1 exp(-170/T) split 0.5/0.33/0.17 to O2/O2a/O2b; Herron & Green 3.2e-35 exp(900/T); conflict C7.")
add(TB, "O + O + O -> O2 + O", 2.5e-31 * 300 ** -0.63, order=3, b=-0.63, third="O", src=D23.format("Gordiets et al. 1995"), notes="LoKI powerGasTemp 2.5e-43 m6/s Tg^-0.63.")

# ---------------------------------------------------------------- quenching of O(1D), O2(a), O2(b)
Q = "quench"
add(Q, "O1D + N2 -> O + N2", 1.8e-11, C=-107, src=IU.format(36) + "; Kossyi (144)", notes="JPL 2.15e-11 exp(110/T), within 10%.")
add(Q, "O1D + O2 -> O + O2b", 2.56e-11, C=-67, src=K92.format(145), notes="Kossyi split; total 3.2e-11 exp(67/T) equals IUPAC reaction 3. JPL total 3.3e-11 exp(55/T).")
add(Q, "O1D + O2 -> O + O2", 6.4e-12, C=-67, src=K92.format(146))
add(Q, "O1D + O -> O + O", 8e-12, src=D23.format("Eliasson & Kogelschatz 1986"))
add(Q, "O1D + NO -> O + NO", 4e-11, src=S12.format("R566", "NIST kinetics database"), notes="Kossyi (149) O(1D)+NO -> N+O2 1.7e-10 not used.")
add(Q, "O2a + O2 -> O2 + O2", 3.0e-18, C=200, src=IU.format(7), notes="JPL 3.6e-18 exp(-220/T); Kossyi/LoKI 2.2e-18 (T/300)^0.8.")
add(Q, "O2a + N2 -> O2 + N2", 3e-21, src=K92.format(122), notes="IUPAC upper limit 1.4e-19, JPL < 1e-20.")
add(Q, "O2a + O -> O2 + O", 7e-16, src=K92.format(124), notes="Exceeds the JPL upper limit < 2e-16 (A73); kept for consistency with LoKI and the air set; conflict C8.")
add(Q, "O2a + O2a -> O2b + O2", 1.81e-18, b=3.8, C=-700, src=D23.format("Heidner et al. 1981"), notes="LoKI 1.81e-24*300^-3.8 Tg^3.8 exp(700/Tg) m3/s.")
add(Q, "O2a + O + O2 -> O + O2 + O2", 3e-32, order=3, third="O2", src=D23.format("Braginskiy et al. 2005"), notes="LoKI range 1-3e-32 cm6/s.")
add(Q, "O2b + N2 -> O2a + N2", 2.1e-15, src=IU.format(9) + "; product O2a per Kossyi (127)", notes="Kossyi 4.9e-15 exp(-253/T) equals IUPAC at 300 K.")
add(Q, "O2b + O2 -> O2a + O2", 4.1e-17, src=IU.format(9) + "; product per Kossyi (128)", notes="JPL 3.9e-17; Kossyi (128) ~4x higher at 300 K.")
add(Q, "O2b + O -> O2a + O", 8.0e-14, src=IU.format(9) + "; Kossyi (129)", notes="LoKI (Ionin 2007 + Booth 2022) splits 4e-14 to O2a and 4e-14 + 1e-10 exp(-3700/T) to O2.")
add(Q, "O2b + O -> O2 + O1D", 3.39e-11, b=-0.1, C=4201, src=K92.format(130))
add(Q, "O2b + NO -> O2a + NO", 4e-14, src=K92.format(131))

# ---------------------------------------------------------------- excited N2 and N(2D)
add(Q, "N2A + O2 -> N2 + O + O", 0.57 * 2.5e-12, b=0.55, br="0.57", src=H99.format(7) + " total; O-atom branching 0.57 (v=0, Golde & Moyle) in Herron text",
    notes="Total 2.5e-12 (T/300)^0.55. Kossyi (100) 2.54e-12 to 2O alone. N2O+O channel (Kossyi 101) omitted.")
add(Q, "N2A + O2 -> N2 + O2a", 0.43 * 2.5e-12, b=0.55, br="0.43", src=H99.format(7) + "; non-dissociative product per Kossyi (106)", notes="PRODUCT ASSUMPTION: Kossyi gives O2(a,b); O2a chosen.")
add(Q, "N2A + O -> NO + N2D", 7e-12, src=K92.format(102), notes="Herron 1999 found no evidence for an NO channel; kept as in Kossyi; most uncertain NOx row.")
add(Q, "N2A + O -> N2 + O", 2.1e-11, src=K92.format(108), notes="Product O(1S) lumped into O. Herron Table 7 total 2.5e-11.")
add(Q, "N2A + N2 -> N2 + N2", 3e-18, src=K92.format(105) + "; Herron Table 7 upper limit")
add(Q, "N2A + N2A -> N2B + N2", 7.7e-11, src=G19, notes="Herron Table 7 4e-10 to N2(B); Kossyi (104) to N2(C).")
add(Q, "N2A + N2A -> N2C + N2", 1.5e-10, src=G19)
add(Q, "N2A + N -> N2 + N2D", 4.4e-11, src=H99.format(7), notes="Product N(2P) lumped into N2D.")
add(Q, "N2A + NO -> N2 + NO", 6.4e-11, src=H99.format(7), notes="Product NO(A), which radiates.")
add(Q, "N2A + N2O -> N2 + N + NO", 9.3e-12, C=120, src=H99.format(7) + " rate; products Kossyi (103)")
add(Q, "N2A + NO2 -> N2 + NO + O", 1.3e-11, src=H99.format(7))
add(Q, "N2A + O3 -> N2 + O2 + O", 0.8 * 4.2e-11, br="0.8", src=H99.format(7) + " and text (Bohmer & Hack; 0.8 assumed by Herron)", notes="N2-related O3 destruction.")
add(Q, "N2A + O3 -> NO + NO + O", 0.2 * 4.2e-11, br="0.2", src=H99.format(7) + " and text", notes="N2-related O3 destruction and direct NO source.")
add(Q, "N2B + N2 -> N2A + N2", 5e-11, src=K92.format(110), notes="LoKI/Guerra 2019 3e-11 total, 0.95 to N2A.")
add(Q, "N2B + O2 -> N2 + O + O", 3e-10, src=K92.format(113))
add(Q, "N2B + NO -> N2A + NO", 2.4e-10, src=K92.format(112))
add(Q, "N2ap + N2 -> N2B + N2", 2e-13, src=K92.format(114), notes="LoKI 1.9e-13.")
add(Q, "N2ap + O2 -> N2 + O + O", 2.8e-11, src=K92.format(115))
add(Q, "N2ap + NO -> N2 + N + O", 3.6e-10, src=K92.format(116))
add(Q, "N2C + N2 -> N2ap + N2", 1e-11, src=K92.format(118))
add(Q, "N2C + O2 -> N2 + O + O", 3e-10, src=K92.format(119), notes="Product O(1S) lumped into O.")
add(Q, "N2A + N2ap -> N4p + electron", 0.5e-11, src=G19, notes="Associative ionization; Kossyi (25) 5e-11 to N4+.")
add(Q, "N2A + N2ap -> N2p + N2 + electron", 0.5e-11, src=G19)
add(Q, "N2ap + N2ap -> N4p + electron", 2.5e-11, src=G19, notes="Kossyi (26) 2e-10 to N4+.")
add(Q, "N2ap + N2ap -> N2p + N2 + electron", 2.5e-11, src=G19)
add(Q, "N2D + O2 -> NO + O", 0.2 * 9.7e-12, C=185, br="0.2", src=H99.format(2) + " total; branching from Kossyi (135),(136)", notes="Kossyi split 1.5e-12:6e-12 (T/300)^0.5.")
add(Q, "N2D + O2 -> NO + O1D", 0.8 * 9.7e-12, C=185, br="0.8", src=H99.format(2) + " total; branching Kossyi (135),(136)")
add(Q, "N2D + O -> N + O", 3.3e-12, C=260, src=H99.format(2))
add(Q, "N2D + NO -> N2 + O", 6e-11, src=H99.format(2), notes="Kossyi (137) gives N2O; Herron chosen.")
add(Q, "N2D + N2O -> N2 + NO", 1.5e-11, C=570, src=H99.format(2))
add(Q, "N2D + N2 -> N + N2", 5e-12, C=1620, src=HGS.format("R520"), notes="Herron 1999 k298 1.7e-14; Kossyi (139) 6e-15.")

# ================================================================ 7. N and NOx chemistry
add(Nn, "N + O2 -> NO + O", 1.1e-14 * 300, b=1.0, C=3150, src=K92.format(74) + " (T > 300 K branch)", notes="Kossyi 1.1e-14 T exp(-3150/T).")
add(Nn, "N + NO -> N2 + O", 2.1e-11, C=-100, src=HGS.format("R510"))
add(Nn, "N + NO2 -> N2O + O", 5.8e-12, C=-220, src=HGS.format("R511"), notes="Kossyi (79) 3e-12.")
add(Nn, "N + NO2 -> N2 + O + O", 9.1e-13, src=K92.format(78))
add(Nn, "N + NO2 -> NO + NO", 2.3e-12, src=K92.format(80))
add(Nn, "N + NO2 -> N2 + O2", 7e-13, src=K92.format(77))
add(Nn, "N + O2a -> NO + O", 2e-14, C=600, src=K92.format(121))
add(TB, "N + N + M -> N2 + M", 8.27e-34, order=3, C=-500, third="M", src=K92.format(90))
add(TB, "N + O + M -> NO + M", 1.76e-31 * 300 ** -0.5, order=3, b=-0.5, third="M", src=K92.format(93), notes="Kossyi 1.76e-31 T^-0.5.")
for rxn, num, k0, kinf, Fc, tro in (
        ("NO + O -> NO2", 31, lambda t: 1.0e-31 * (t / 300) ** -1.6, lambda t: 3.0e-11 * (t / 300) ** 0.3, 0.85,
         "k0 = 1.0e-31 (T/300)^-1.6 [N2] cm6/s, kinf = 3.0e-11 (T/300)^0.3 cm3/s, Fc = 0.85"),
        ("NO2 + O -> NO3", 33, lambda t: 1.3e-31 * (t / 300) ** -1.5, lambda t: 2.3e-11 * (t / 300) ** 0.24, 0.6,
         "k0 = 1.3e-31 (T/300)^-1.5 [N2], kinf = 2.3e-11 (T/300)^0.24, Fc = 0.6"),
        ("NO2 + NO3 -> N2O5", 61, lambda t: 3.6e-30 * (t / 300) ** -4.1, lambda t: 1.9e-12 * (t / 300) ** 0.2, 0.35,
         "k0 = 3.6e-30 (T/300)^-4.1 [N2], kinf = 1.9e-12 (T/300)^0.2, Fc = 0.35")):
    A, b, C, dev = fit_abc(troe(k0, kinf, Fc))
    add(Nn, rxn, A, b=round(b, 3), C=round(C, 1), third="M folded in", src=IU.format(num) + "; effective fit made here",
        notes="FALLOFF folded in at N = 2.446e25 m-3 (1 atm, 300 K), fit 300-500 K, max dev %.1f%%. TROE: %s. Recompute if the gas density changes." % (100 * dev, tro))
A, b, C, dev = fit_abc(troe(lambda t: 1.3e-3 * (t / 300) ** -3.5 * math.exp(-11000 / t), lambda t: 9.7e14 * (t / 300) ** 0.1 * math.exp(-11080 / t), 0.35))
add(Nn, "N2O5 -> NO2 + NO3", A, order=1, b=round(b, 3), C=round(C, 1), third="M folded in", src=IU.format(62) + "; effective fit made here",
    notes="UNIMOLECULAR, A in s-1. FALLOFF folded in at N = 2.446e25 m-3, fit 300-500 K, max dev %.1f%%. TROE: k0 = 1.3e-3 (T/300)^-3.5 exp(-11000/T) [N2] cm3/s, kinf = 9.7e14 (T/300)^0.1 exp(-11080/T) s-1, Fc = 0.35." % (100 * dev))
add(Nn, "NO2 + O -> NO + O2", 5.5e-12, C=-188, src=IU.format(32))
add(Nn, "NO3 + O -> O2 + NO2", 1.7e-11, src=IU.format(34))
add(Nn, "NO + O3 -> NO2 + O2", 3.0e-12, C=1500, src=JPL.format("NO + O3 (C19)"),
    notes="JPL data 195-443 K chosen over IUPAC 54 (1.4e-12 exp(-1310/T), 195-308 K) because it covers hot-gas conditions; the two agree within 10% at 300 K and differ by 50% at 450 K. Key NOx-catalysed O3 loss.")
add(Nn, "NO2 + O3 -> NO3 + O2", 1.4e-13, C=2470, src=IU.format(58), notes="JPL 1.2e-13 exp(-2450/T).")
add(Nn, "NO + NO3 -> NO2 + NO2", 1.8e-11, C=-110, src=IU.format(57), notes="JPL 1.7e-11 exp(125/T), data 209-703 K.")
add(Nn, "NO2 + NO3 -> NO + NO2 + O2", 2.3e-13, C=1600, src=K92.format(89))
add(Nn, "NO3 + NO3 -> NO2 + NO2 + O2", 5e-12, C=3000, src=K92.format(88))
add(TB, "NO + NO + O2 -> NO2 + NO2", 3.3e-39, order=3, C=-530, third="none (O2 is a reactant)", src=IU.format(53))
add(Nn, "O1D + N2O -> NO + NO", 7.2e-11, src=IU.format(37))
add(Nn, "O1D + N2O -> N2 + O2", 4.4e-11, src=IU.format(37))
add(TB, "O1D + N2 + N2 -> N2O + N2", 2.8e-36, order=3, third="N2", src=IU.format(35), notes="JPL 2.8e-36 (T/298)^-0.9.")
add(Nn, "O1D + NO2 -> NO + O2", 1.4e-10, src=HGS.format("R567"))

# ================================================================ 8. radiative
R = "radiative"
add(R, "N2B -> N2A", 1.5e5, order=1, src=K92.format(111), notes="First positive system; A in s-1.")
add(R, "N2C -> N2B", 3e7, order=1, src=K92.format(117), notes="Second positive system; A in s-1. LoKI 2.74e7.")

# ================================================================ 9. OPTIONAL wall rows (SOMAFOAM treats walls separately)
W = "wall"
wn = ("WALL_OPTIONAL: not a volume reaction; do not pass to the volume chemistry parser. A_SI/b/C_K blank; the loss probability gamma is given here. "
      "Flux to wall = gamma v_th n/4 (with a diffusion correction in 1 atm). ")
add(W, "O + O -> O2", third="wall", br="", src=LOP + "; " + D23.format("Booth et al. 2019"),
    notes=wn + "Per O atom lost, 1/2 O2 returns (written as O + O -> O2 for balance). gamma(quartz) = 5e-4 to 8e-4 at 300 K and low pressure (Lopaev I, citing Pagnon 1995, Kim & Boudart 1991, Cartry 2000); "
          "Lopaev model gives 0.01-0.03 at 5-50 Torr (fig. 9); LoKI default 1.6e-3 (Pyrex, low p). No 1-atm DBD value verified; part of the loss makes O3 on the surface (Lopaev II).")
add(W, "O1D -> O", third="wall", br="", src=D23.format("Gordiets et al. 1995"), notes=wn + "gamma = 1.")
add(W, "O2a -> O2", third="wall", br="", src=D23.format("Booth et al. 2020"), notes=wn + "gamma = 2.2e-4 (Pyrex, low pressure).")
add(W, "O2b -> O2", third="wall", br="", src=D23.format("Booth et al. 2022"), notes=wn + "gamma = 0.135 (Pyrex, low pressure).")

# ---------------------------------------------------------------- write
cols = ["id", "type", "reaction", "A_SI", "b", "C_K", "temperature_variable", "third_body", "energy_loss_eV", "lxcat_process", "branching", "source", "status", "notes"]
with open(args.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
    for i, r in enumerate(rows, 1):
        r["id"] = "R%03d" % i; w.writerow(r)
print(len(rows), "reactions written for xO2 = %.3f (Herzberg O2-quench fraction f = %.4f)" % (xO2, f))
from collections import Counter
print(Counter(r["type"] for r in rows))
