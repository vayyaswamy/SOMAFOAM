"""Build mechanism.csv for dry-air DBD ozone/NOx chemistry.
Rates are entered in cm units as given in the sources and converted to SI here.
order: 1 -> s-1, 2 -> cm3/s -> m3/s (x1e-6), 3 -> cm6/s -> m6/s (x1e-12)."""
import csv, math, sys

OUT = sys.argv[1]
rows = []
EV = 11604.518  # K per eV

# ---------------------------------------------------------------- source strings
K92 = "Kossyi et al. 1992 PSST 1 207, eq. ({})"
IU = "Atkinson et al. 2004 ACP 4 1461, Table 1 reaction {}"
H99 = "Herron 1999 JPCRD 28 1453, Table {}"
HGS = "Herron & Green 2001 PCPP 21 459, as tabulated in Sakiyama et al. 2012 J. Phys. D 45 425201 Table 2 ({})"
S12 = "Sakiyama et al. 2012 J. Phys. D 45 425201 Table 2 ({}), citing {}"
D23 = "Dias et al. 2023 PSST 32 084003 scheme, LoKI-GM file Input/Oxygen/oxygen_novib.chem (original: {})"
G19 = "Guerra et al. 2019 PSST 28 073001 scheme, LoKI-GM file Input/Nitrogen/nitrogen_mod.chem"
P13 = "Pancheshnyi 2013 J. Phys. D 46 155201, Table 2 process ({})"
PH = "Phelps database, LXCat (file air_Phelps.txt used by the model)"
IST = "IST-Lisbon database, LoKI-GM file Input/Oxygen/O3_LXCat_extra.txt (Gousset et al. 1991 J. Phys. D 24 290)"


def add(typ, rxn, A=None, order=2, b=0.0, C=0.0, tv="Tg", third="", eloss="", lx="", br="1", src="", st="V", notes=""):
    if A is None:
        Asi = ""
    else:
        Asi = A * {1: 1.0, 2: 1e-6, 3: 1e-12}[order]
    rows.append(dict(type=typ, reaction=rxn, A_SI=Asi if Asi == "" else "%.4e" % Asi,
                     b="" if A is None else "%g" % b, C_K="" if A is None else "%g" % C,
                     temperature_variable=tv, third_body=third, energy_loss_eV=eloss,
                     lxcat_process=lx, branching=br, source=src, status=st, notes=notes))

# ================================================================ 1. electron-impact, Boltzmann tables
T = "electron_table"
add(T, "electron + N2 -> electron + electron + N2p", tv="Te", eloss="15.6", lx="E + N2 -> E + E + N2+, Ionization", src=PH + "; Rapp & Englander-Golden 1965 per file comment",
    notes="Total ionization; rate from Boltzmann solver vs mean energy or E/N.")
add(T, "electron + O2 -> electron + electron + O2p", tv="Te", eloss="12.06", lx="E + O2 -> E + E + O2+, Ionization", src=PH,
    notes="Total ionization.")
add(T, "electron + O2 -> Om + O", tv="Te", eloss="", lx="E + O2 -> O-+O, Attachment", src=PH,
    notes="2-body dissociative attachment; Kossyi eq. (23) lists the same process.")
add(T, "electron + O2 -> electron + O2a", tv="Te", eloss="0.977", lx="E + O2 -> E + O2(a1), Excitation", src=PH + "; Kossyi eq. (5)")
add(T, "electron + O2 -> electron + O2b", tv="Te", eloss="1.627", lx="E + O2 -> E + O2(b1), Excitation", src=PH + "; Kossyi eq. (6)")
add(T, "electron + O2 -> electron + O2b", tv="Te", eloss="4.5", lx="E + O2 -> E + O2(4.5eV), Excitation", src=PH + "; product per Kossyi eqs. (132)-(133)", st="V",
    notes="PRODUCT MAPPING (assumption): 4.5 eV = Herzberg A3Su+/C3Du/c1Su- states (IST-Lisbon label O2(A3Su+,C3Du,c1Su-)); not a species here. Kossyi (132),(133) quench them to O2(b) by O2 and N2 (2.9e-13, 3e-13 cm3/s); LoKI (Vasiljeva 2004) sends most to O2(a) in pure O2. O2b chosen because N2 dominates quenching in air.")
add(T, "electron + O2 -> electron + O + O", tv="Te", eloss="6.0", lx="E + O2 -> E + O2(6.0eV), Excitation", src=PH + "; channel assignment Kossyi eq. (13) and Dias et al. 2023",
    notes="Dissociation to 2 O(3P); IST-Lisbon label E + O2 -> E + O(3P)+O(3P). Heat release 6.0-5.12 = 0.88 eV.")
add(T, "electron + O2 -> electron + O + O1D", tv="Te", eloss="8.4", lx="E + O2 -> E + O2(8.4eV), Excitation", src=PH + "; channel assignment Kossyi eq. (14) and Dias et al. 2023",
    notes="Dissociation to O(3P)+O(1D); IST-Lisbon label E + O2 -> E + O(3P)+O(1D).")
add(T, "electron + O2 -> electron + O + O", tv="Te", eloss="9.97", lx="E + O2 -> E + O2(9.97eV), Excitation", br="0.69", src=PH + "; channel Kossyi eq. (15); O(1S) fate Kossyi eqs. (153)-(154)",
    notes="PRODUCT MAPPING: Kossyi assigns 9.7-12.1 eV states to O(3P)+O(1S); O(1S)+O2 gives O(3P):O(1D) = 0.69:0.31 (Kossyi). IST-Lisbon/LoKI treat 9.97 eV as energy loss only; see notes (conflict C6).")
add(T, "electron + O2 -> electron + O + O1D", tv="Te", eloss="9.97", lx="E + O2 -> E + O2(9.97eV), Excitation", br="0.31", src=PH + "; Kossyi eqs. (15),(153)-(154)",
    notes="Second branch of the 9.97 eV process (see previous row).")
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
add(T, "electron + N2 -> electron + N + N2D", tv="Te", eloss="13.0", lx="E + N2 -> E + N2(SUM), Excitation", src=PH + " (comment: sum of singlet states, Zipf-McLaughlin 1978); products as Kossyi eq. (8) and Sakiyama R1",
    notes="PRODUCT MAPPING (assumption): the singlet sum above 12 eV predissociates; N(4S)+N(2D) assigned. Kossyi eqs. (7)-(9) also allow 2N(4S) and N+N(2P).")
add(T, "electron + O3 -> electron + O + O2", tv="Te", eloss="6.0", lx="E + O3(X) -> E + O(3P) + O2(X), Excitation (IST-Lisbon)", src=IST,
    notes="Trace target, so leave it out of the EEDF. Alternative Kossyi eq. (19) k19 = 10 x (k(6.0eV)+k(8.4eV)+k(9.97eV)).")
add(T, "electron + N2 -> electron + N2", tv="Te", eloss="0.02-2.35", lx="E + N2 -> E + N2(rot); N2(v1); N2(v1res); N2(v2)...N2(v8)", src=PH,
    notes="ENERGY LOSS ONLY, no species change. N2(v) not tracked (see notes, Zeldovich NO channel omitted).")
add(T, "electron + O2 -> electron + O2", tv="Te", eloss="0.02-0.75", lx="E + O2 -> E + O2(rot); O2(v1); O2(v1res); O2(v2); O2(v2res); O2(v3); O2(v4)", src=PH,
    notes="ENERGY LOSS ONLY, no species change.")
add(T, "electron + N2 -> electron + N2", tv="Te", eloss="18.8", lx="E + N2 -> E + E + N2+(B2SIGMA), Ionization", src=PH + " (comment: Borst-Zipf)",
    notes="Do NOT add a second N2p source: this partial (emission) cross section is contained in the total ionization. Use as energy loss only (or omit).")

# ================================================================ 2. electron reactions with analytic Te forms
E = "electron_arrhenius_Te"
add(E, "electron + N2p -> N + N", 2.8e-7, b=-0.5, tv="Te", src=K92.format(38))
add(E, "electron + N2p -> N + N2D", 2.0e-7, b=-0.5, tv="Te", src=K92.format(39))
kO2p = 2.2e-8 * math.sqrt(EV / 300.0)  # cm3/s, Te in K form
add(E, "electron + O2p -> O + O", 0.36 * kO2p, b=-0.5, tv="Te", src=D23.format("Gudmundsson 2004; Petrignani 2005"),
    notes="Total 2.2e-8 Te[eV]^-0.5 cm3/s with 0.36:0.64 branching (LoKI powerElectronTemp). Kossyi eq. (40) gives 2e-7 (300/Te) to O+O only; see conflict C9.")
add(E, "electron + O2p -> O + O1D", 0.64 * kO2p, b=-0.5, tv="Te", src=D23.format("Gudmundsson 2004; Petrignani 2005"))
add(E, "electron + N4p -> N2 + N2", 2.0e-6, b=-0.5, tv="Te", src=K92.format(29))
add(E, "electron + O4p -> O2 + O2", 1.4e-6, b=-0.5, tv="Te", src=K92.format(30))
add(E, "electron + O2pN2 -> O2 + N2", 1.3e-6, b=-0.5, tv="Te", src=K92.format("34") + " with k34 -> k31",
    notes="Kossyi sets k34 equal to k31 (NO+.NO) = 1.3e-6 (300/Te)^0.5 cm3/s.")
for ion, nt in (("N2p", "N2"), ("O2p", "O2")):
    add(E, "electron + electron + %s -> electron + %s" % (ion, nt), 1e-19, order=3, b=-4.5, tv="Te", third="electron", src=K92.format(43),
        notes="Third body is an electron; negligible at Te > 1 eV.")
    add(E, "electron + %s + M -> %s + M" % (ion, nt), 6e-27, order=3, b=-1.5, tv="Te", third="M", src=K92.format(44))
add(E, "electron + O2 + O2 -> O2m + O2", 1.4e-29, order=3, b=-1.0, C=700.0, tv="Te", third="O2", src=K92.format(45),
    notes="SPECIAL_FORM: k = 1.4e-41 (300/Te) exp(-600/Tg) exp(700(Te-Tg)/(Te Tg)) m6/s = [A (Te/300)^-1 exp(-700/Te)] x exp(+100/Tg). Multiply the tabulated A-b-C value by exp(100/Tg). Alternative: Phelps 3-body table 'E + O2, Attachment' (normalized to gas density, M = O2 only); use one or the other.")
add(E, "electron + O2 + N2 -> O2m + N2", 1.07e-31, order=3, b=-2.0, C=1500.0, tv="Te", third="N2", src=K92.format(46),
    notes="SPECIAL_FORM: k = 1.07e-43 (300/Te)^2 exp(-70/Tg) exp(1500(Te-Tg)/(Te Tg)) m6/s = [A (Te/300)^-2 exp(-1500/Te)] x exp(+1430/Tg). Multiply by exp(1430/Tg).")
add(E, "electron + O3 -> O2m + O", 1e-9, tv="Te", src=K92.format(50), notes="Constant; Sakiyama R63 uses the same value. Probably an upper estimate (see notes).")
add(E, "electron + O3 -> Om + O2", 1e-11, tv="Te", src=K92.format(51))
add(E, "electron + O + O2 -> Om + O2", 1e-31, order=3, tv="Te", third="O2", src=K92.format(47))
add(E, "electron + O + O2 -> O2m + O", 1e-31, order=3, tv="Te", third="O", src=K92.format(48))

# ================================================================ 3. negative-ion reactions (detachment, conversion)
I = "ion_field"; Nn = "neutral"; TB = "three_body"
add(I, "O2m + N2 -> O2 + N2 + electron", 1.9e-12, b=0.5, C=4990, tv="Tion", src=K92.format(56),
    notes="Collisional detachment; Tion -> Tg at zero field. Pancheshnyi 2013 (21) air fit 1.24e-11 exp(-(179/(8.8+E/N[Td]))^2) cm3/s agrees within x1.5 at 100 Td; do not add both.")
add(I, "O2m + O2 -> O2 + O2 + electron", 2.7e-10, b=0.5, C=5590, tv="Tion", src=K92.format(57))
add(I, "Om + O2 -> O2m + O", 6.9e-11, C=round(1.40 * EV), tv="Tion", src=P13.format(22),
    notes="k = k0 exp(-1.40 eV/theta), theta = ion temperature in field direction. E/N form (A.2): 6.96e-11 exp(-(198/(5.6+E/N))^2) cm3/s.")
add(I, "Om + N2 -> N2O + electron", 1.16e-12, C=round(0.076 * EV), tv="Tion", src=P13.format(27),
    notes="E/N form (A.3): 1.16e-12 exp(-(48.9/(11+E/N))^2) cm3/s. Existing model writes product N2 instead of N2O.")
add(I, "Om + O2 + M -> O3m + M", 1.1e-30, order=3, b=-1.0, tv="Tion", third="M", src=K92.format(235),
    notes="Field suppression per Pancheshnyi 2013 (A.4): k = 1.1e-30 exp(-(E/N/65 Td)^2) cm6/s; prefer that factor over the (300/T) form when E/N is available.")
add(I, "O2m + O2 + M -> O4m + M", 3.5e-31, order=3, b=-1.0, tv="Tion", third="M", src=K92.format(234))
add(I, "O4m + M -> O2m + O2 + M", 1e-10, C=1044, tv="Tion", third="M", src=K92.format(262),
    notes="Two-body in [O4-][M]; M = N2 + O2.")
add(Nn, "O4m + O -> O3m + O2", 4e-10, src=K92.format(263))
add(Nn, "O4m + O -> Om + O2 + O2", 3e-10, src=K92.format(265))
add(Nn, "O4m + O2a -> O2m + O2 + O2", 1e-10, src=K92.format(266), notes="Kossyi gives O2(a,b) jointly.")
add(Nn, "O4m + O2b -> O2m + O2 + O2", 1e-10, src=K92.format(266))
add(Nn, "Om + O -> O2 + electron", 5e-10, src=K92.format(68), notes="Spread 1.4e-10 (Capitelli via Sakiyama R78) to 1.3e-9 (Fridman via LoKI); see conflict C10.")
add(Nn, "Om + N -> NO + electron", 2.6e-10, src=K92.format(69))
add(Nn, "Om + O2a -> O3 + electron", 3e-10, src=K92.format(62), notes="LoKI/Dias use 0.75 x 1.9e-10 (Eliasson 1986).")
add(Nn, "Om + O2a -> O2m + O", 1e-10, src=K92.format(242))
add(Nn, "Om + O2b -> O + O2 + electron", 6.9e-10, src=K92.format(63))
add(Nn, "Om + N2A -> O + N2 + electron", 2.2e-9, src=K92.format(64))
add(Nn, "Om + N2B -> O + N2 + electron", 1.9e-9, src=K92.format(65))
add(Nn, "Om + O2 -> O3 + electron", 5e-15, src=K92.format(72), notes="LoKI and Sakiyama use 1e-12 (Fridman; Cenian 1995); conflict C10.")
add(Nn, "Om + NO -> NO2 + electron", 2.6e-10, src=K92.format(73))
add(Nn, "Om + O3 -> O3m + O", 5.3e-10, src=K92.format(243))
add(Nn, "Om + O3 -> O2 + O2 + electron", 3e-10, src=S12.format("R81", "Capitelli et al. 2000"), notes="Read from Sakiyama table, primary not read.")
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
add(I, "N2p + N2 + N2 -> N4p + N2", 5e-29, order=3, tv="Tion", third="N2", src=K92.format(165), notes="Kossyi gives no T dependence; third body N2 only.")
add(I, "N2p + O2 -> O2p + N2", 6e-11, b=-0.5, tv="Tion", src=K92.format(197))
add(I, "N2p + O3 -> O2p + O + N2", 1e-10, tv="Tion", src=K92.format(200))
add(I, "N4p + O2 -> O2p + N2 + N2", 2.5e-10, tv="Tion", src=K92.format(222))
add(I, "N4p + N2 -> N2p + N2 + N2", 1.3266e-18, b=8.999, C=-2294.8, tv="Tion", src=K92.format(221) + "; A-b-C is a fit made here",
    notes="SPECIAL_FORM: Kossyi log10 k[cm3/s] = -14.6 + 0.0036 (T - 300), 300-900 K. A-b-C is a least-squares fit over 300-900 K (max dev 11%); evaluate with min(Tion, 900 K). Equivalent LoKI/Capitelli form 2.1e-16 exp(T/121) cm3/s.")
add(I, "O2p + O2 + O2 -> O4p + O2", 2.4e-30, order=3, b=-3.2, tv="Tion", third="O2", src=K92.format(167))
add(I, "O2p + O2 + N2 -> O4p + N2", 5.5e-31, order=3, b=-2.7, tv="Tion", third="N2", src=S12.format("R178", "Bohringer et al. 1983"),
    notes="Sakiyama gives M generic; assigned here to M = N2 only so that the O2 third body is not counted twice with the Kossyi (167) row.")
add(I, "O2p + N2 + N2 -> O2pN2 + N2", 0.9e-30, order=3, b=-2.0, tv="Tion", third="N2", src=K92.format(168))
add(I, "O2pN2 + N2 -> O2p + N2 + N2", 1.1e-6, b=-5.3, C=2357, tv="Tion", src=K92.format(231))
add(I, "O2pN2 + O2 -> O4p + N2", 1e-9, tv="Tion", src=K92.format(232))
add(I, "O4p + N2 -> O2pN2 + O2", 4.61e-12, b=2.5, C=2650, tv="Tion", src=K92.format(226))
add(I, "O4p + O2 -> O2p + O2 + O2", 3.3e-6, b=-4.0, C=5030, tv="Tion", src=K92.format(227))
add(Nn, "O4p + O2a -> O2p + O2 + O2", 1e-10, src=K92.format(228), notes="Kossyi gives O2(a,b) jointly.")
add(Nn, "O4p + O2b -> O2p + O2 + O2", 1e-10, src=K92.format(228))
add(Nn, "O4p + O -> O2p + O3", 3e-10, src=K92.format(229))

# ================================================================ 5. ion-ion recombination (Kossyi section 2.7)
neg = {"Om": ["O"], "O2m": ["O2"], "O3m": ["O3"]}
pos_s = {"N2p": ["N2"], "O2p": ["O2"]}
pos_c = {"N4p": ["N2", "N2"], "O4p": ["O2", "O2"], "O2pN2": ["O2", "N2"]}
for a, ap in neg.items():
    for p, pp in pos_s.items():
        add(Nn, "%s + %s -> %s" % (a, p, " + ".join(ap + pp)), 2e-7, b=-0.5, src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process I")
for a, ap in neg.items():
    for p, pp in pos_c.items():
        add(Nn, "%s + %s -> %s" % (a, p, " + ".join(ap + pp)), 1e-7, src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process II")
for p, pp in pos_s.items():
    add(Nn, "O4m + %s -> %s" % (p, " + ".join(["O2", "O2"] + pp)), 1e-7, src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process III (k_III -> k_II)")
for p, pp in pos_c.items():
    add(Nn, "O4m + %s -> %s" % (p, " + ".join(["O2", "O2"] + pp)), 1e-7, src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process IV",
        notes="Kossyi quotes k_IV ~ 1e-7 'cm2 s-1', evidently a misprint for cm3 s-1.")
for a, ap in (("Om", "O"), ("O2m", "O2")):
    for p, pp in (("N2p", "N2"), ("O2p", "O2")):
        add(TB, "%s + %s + M -> %s + %s + M" % (a, p, ap, pp), 2e-25, order=3, b=-2.5, third="M", src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process V",
            notes="Kossyi applies V and VI only to simple ions; see conflict C11 on ion-ion recombination at 1 atm.")
add(TB, "Om + N2p + M -> N2O + M", 2e-25, order=3, b=-2.5, third="M", src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process VI(b)")
add(TB, "Om + O2p + M -> O3 + M", 2e-25, order=3, b=-2.5, third="M", src="Kossyi et al. 1992 PSST 1 207, sec. 2.7 process VI(b)")

# ================================================================ 6. O / O2 / O3 neutral chemistry
add(TB, "O + O2 + N2 -> O3 + N2", 5.6e-34, order=3, b=-2.6, third="N2", src=IU.format(1),
    notes="IUPAC range 100-300 K, extrapolated to 500 K. Kossyi (94) 6.2e-34 (300/T)^2; see conflict C2.")
add(TB, "O + O2 + O2 -> O3 + O2", 6.0e-34, order=3, b=-2.6, third="O2", src=IU.format(1),
    notes="Dias/Eliasson 6.4e-35 exp(663/T) cm6/s gives 5.8e-34 at 300 K.")
add(TB, "O + O2 + O -> O3 + O", 2.1e-34, order=3, C=-345, third="O", src=D23.format("Eliasson & Kogelschatz 1986"))
add(Nn, "O + O3 -> O2 + O2", 8.0e-12, C=2060, src=IU.format(2), notes="Chosen over Eliasson-Kogelschatz 1.8e-11 exp(-2300/T); conflict C1.")
add(Nn, "O1D + O3 -> O2 + O2", 1.2e-10, src=IU.format(4) + "; Kossyi (148)")
add(Nn, "O1D + O3 -> O2 + O + O", 1.2e-10, src=IU.format(4) + "; Kossyi (147)")
add(Nn, "O2a + O3 -> O2 + O2 + O", 5.2e-11, C=2840, src=IU.format(8), notes="IUPAC range 280-360 K. Kossyi (120) 9.7e-13 exp(-1564/T) differs; conflict C4.")
add(Nn, "O2b + O3 -> O2 + O2 + O", 2.2e-11, src=IU.format(10) + "; products Kossyi (126)", notes="IUPAC gives 'products'; Kossyi 1.8e-11 to 2O2+O.")
add(TB, "O + O + N2 -> O2 + N2", 2.76e-34, order=3, C=-720, third="N2", src=K92.format(91))
add(TB, "O + O + O2 -> O2 + O2", 2.45e-31 * 300 ** -0.63, order=3, b=-0.63, third="O2", src=K92.format(92),
    notes="Kossyi 2.45e-31 T^-0.63 cm6/s. Herron & Green 2001 (via Sakiyama R543) 3.2e-35 exp(900/T) is 5-10x lower; conflict C5.")
add(Nn, "O3 -> O + O2", 3.92e-10, C=11400, third="M", src=S12.format("R577", "Jeong et al. 2000"),
    notes="Thermal decomposition O3 + M; two-body in [O3][M], M = total density. Matters only at long times and T >~ 450 K.")

# ---------------------------------------------------------------- quenching of O(1D), O2(a), O2(b)
Q = "quench"
add(Q, "O1D + N2 -> O + N2", 1.8e-11, C=-107, src=IU.format(36) + "; Kossyi (144)")
add(Q, "O1D + O2 -> O + O2b", 2.56e-11, C=-67, src=K92.format(145), notes="Kossyi split; total 3.2e-11 exp(67/T) equals IUPAC reaction 3.")
add(Q, "O1D + O2 -> O + O2", 6.4e-12, C=-67, src=K92.format(146))
add(Q, "O1D + O -> O + O", 8e-12, src=D23.format("Eliasson & Kogelschatz 1986"))
add(Q, "O1D + NO -> O + NO", 4e-11, src=S12.format("R566", "NIST kinetics database"), notes="Kossyi (149) O(1D)+NO -> N+O2 1.7e-10 not used (questionable product channel).")
add(Q, "O2a + O2 -> O2 + O2", 3.0e-18, C=200, src=IU.format(7), notes="Kossyi/LoKI 2.2e-18 (T/300)^0.8.")
add(Q, "O2a + N2 -> O2 + N2", 3e-21, src=K92.format(122), notes="IUPAC gives upper limit <= 1.4e-19.")
add(Q, "O2a + O -> O2 + O", 7e-16, src=K92.format(124))
add(Q, "O2a + O2a -> O2b + O2", 1.81e-18, b=3.8, C=-700, src=D23.format("Heidner et al. 1981"))
add(Q, "O2a + O + O2 -> O + O2 + O2", 3e-32, order=3, third="O2", src=D23.format("Braginskiy et al. 2005"), notes="LoKI range 1-3e-32 cm6/s.")
add(Q, "O2b + N2 -> O2a + N2", 2.1e-15, src=IU.format(9) + "; product O2a per Kossyi (127)", notes="Kossyi 4.9e-15 exp(-253/T) equals IUPAC at 300 K.")
add(Q, "O2b + O2 -> O2a + O2", 4.1e-17, src=IU.format(9) + "; product per Kossyi (128)", notes="Kossyi (128) is ~4x higher at 300 K; IUPAC chosen.")
add(Q, "O2b + O -> O2a + O", 8.0e-14, src=IU.format(9) + "; Kossyi (129)")
add(Q, "O2b + O -> O2 + O1D", 3.39e-11, b=-0.1, C=4201, src=K92.format(130))
add(Q, "O2b + NO -> O2a + NO", 4e-14, src=K92.format(131))

# ---------------------------------------------------------------- excited N2 and N(2D)
add(Q, "N2A + O2 -> N2 + O + O", 0.57 * 2.5e-12, b=0.55, br="0.57", src=H99.format(7) + " total; O-atom branching 0.57 (v=0, Golde & Moyle) quoted in Herron text",
    notes="Total 2.5e-12 (T/300)^0.55. Kossyi (100) 2.54e-12 to 2O alone; conflict C7. N2O+O channel (Kossyi 101) omitted, Herron finds <= 0.2%.")
add(Q, "N2A + O2 -> N2 + O2a", 0.43 * 2.5e-12, b=0.55, br="0.43", src=H99.format(7) + "; non-dissociative product per Kossyi (106) and Sakiyama R533",
    notes="PRODUCT ASSUMPTION: Kossyi gives O2(a,b); O2a chosen.")
add(Q, "N2A + O -> NO + N2D", 7e-12, src=K92.format(102), notes="Herron 1999 found no evidence for an NO channel; kept as in Kossyi/Capitelli/Sakiyama. Conflict C8 (main NO source).")
add(Q, "N2A + O -> N2 + O", 2.1e-11, src=K92.format(108), notes="Product O(1S) lumped into O. Herron Table 7 total 2.5e-11 with 0.75 to O(1S).")
add(Q, "N2A + N2 -> N2 + N2", 3e-18, src=K92.format(105) + "; Herron Table 7 upper limit")
add(Q, "N2A + N2A -> N2B + N2", 7.7e-11, src=G19, notes="Herron Table 7 4e-10 to N2(B) (v-dependent). Kossyi (104) to N2(C) 2e-12 or 1.6e-10(300/T)^2.64.")
add(Q, "N2A + N2A -> N2C + N2", 1.5e-10, src=G19)
add(Q, "N2A + N -> N2 + N2D", 4.4e-11, src=H99.format(7), notes="Product N(2P) lumped into N2D (both react with O2 to NO + O).")
add(Q, "N2A + NO -> N2 + NO", 6.4e-11, src=H99.format(7), notes="Product is NO(A), which radiates.")
add(Q, "N2A + N2O -> N2 + N + NO", 9.3e-12, C=120, src=H99.format(7) + " rate; products Kossyi (103)")
add(Q, "N2A + NO2 -> N2 + NO + O", 1.3e-11, src=H99.format(7))
add(Q, "N2A + O3 -> N2 + O2 + O", 0.8 * 4.2e-11, br="0.8", src=H99.format(7) + " and text (Bohmer & Hack branching, 0.8 assumed by Herron)")
add(Q, "N2A + O3 -> NO + NO + O", 0.2 * 4.2e-11, br="0.2", src=H99.format(7) + " and text")
add(Q, "N2B + N2 -> N2A + N2", 5e-11, src=K92.format(110), notes="LoKI/Guerra 2019 use 3e-11 total with 0.95 to N2A.")
add(Q, "N2B + O2 -> N2 + O + O", 3e-10, src=K92.format(113))
add(Q, "N2B + NO -> N2A + NO", 2.4e-10, src=K92.format(112))
add(Q, "N2ap + N2 -> N2B + N2", 2e-13, src=K92.format(114))
add(Q, "N2ap + O2 -> N2 + O + O", 2.8e-11, src=K92.format(115))
add(Q, "N2ap + NO -> N2 + N + O", 3.6e-10, src=K92.format(116))
add(Q, "N2C + N2 -> N2ap + N2", 1e-11, src=K92.format(118))
add(Q, "N2C + O2 -> N2 + O + O", 3e-10, src=K92.format(119), notes="Product O(1S) lumped into O.")
add(Q, "N2A + N2ap -> N4p + electron", 0.5e-11, src=G19, notes="Associative ionization; Kossyi (25) 5e-11 to N4+.")
add(Q, "N2A + N2ap -> N2p + N2 + electron", 0.5e-11, src=G19)
add(Q, "N2ap + N2ap -> N4p + electron", 2.5e-11, src=G19, notes="Kossyi (26) 2e-10 to N4+.")
add(Q, "N2ap + N2ap -> N2p + N2 + electron", 2.5e-11, src=G19)
add(Q, "N2D + O2 -> NO + O", 0.2 * 9.7e-12, C=185, br="0.2", src=H99.format(2) + " total; branching from Kossyi (135),(136)",
    notes="Kossyi split 1.5e-12:6e-12 (T/300)^0.5.")
add(Q, "N2D + O2 -> NO + O1D", 0.8 * 9.7e-12, C=185, br="0.8", src=H99.format(2) + " total; branching Kossyi (135),(136)")
add(Q, "N2D + O -> N + O", 3.3e-12, C=260, src=H99.format(2))
add(Q, "N2D + NO -> N2 + O", 6e-11, src=H99.format(2), notes="Kossyi (137) gives N2O as product; Herron evaluation (N2 + O) chosen.")
add(Q, "N2D + N2O -> N2 + NO", 1.5e-11, C=570, src=H99.format(2))
add(Q, "N2D + N2 -> N + N2", 5e-12, C=1620, src=HGS.format("R520"), notes="Herron 1999 k298 1.7e-14; Kossyi (139) 6e-15.")

# ================================================================ 7. N and NOx chemistry
add(Nn, "N + O2 -> NO + O", 1.1e-14 * 300, b=1.0, C=3150, src=K92.format(74) + " (T > 300 K branch)",
    notes="Kossyi 1.1e-14 T exp(-3150/T); Herron & Green 1.5e-11 exp(-3600/T) agrees within 10% at 300-500 K.")
add(Nn, "N + NO -> N2 + O", 2.1e-11, C=-100, src=HGS.format("R510"))
add(Nn, "N + NO2 -> N2O + O", 5.8e-12, C=-220, src=HGS.format("R511"), notes="Kossyi (79) 3e-12.")
add(Nn, "N + NO2 -> N2 + O + O", 9.1e-13, src=K92.format(78))
add(Nn, "N + NO2 -> NO + NO", 2.3e-12, src=K92.format(80))
add(Nn, "N + NO2 -> N2 + O2", 7e-13, src=K92.format(77))
add(Nn, "N + O2a -> NO + O", 2e-14, C=600, src=K92.format(121))
add(TB, "N + N + M -> N2 + M", 8.27e-34, order=3, C=-500, third="M", src=K92.format(90))
add(TB, "N + O + M -> NO + M", 1.76e-31 * 300 ** -0.5, order=3, b=-0.5, third="M", src=K92.format(93),
    notes="Kossyi 1.76e-31 T^-0.5; Herron & Green 6.3e-33 exp(140/T) gives the same value at 300 K.")
add(Nn, "NO + O -> NO2", 2.8098e-12, b=-1.680, C=83.2, third="M folded in", src=IU.format(31) + "; effective fit made here",
    notes="FALLOFF folded in at N = 2.446e25 m-3 (1 atm, 300 K), fit 300-500 K. TROE: k0 = 1.0e-31 (T/300)^-1.6 [N2] cm6/s, kinf = 3.0e-11 (T/300)^0.3 cm3/s, Fc = 0.85.")
add(Nn, "NO2 + O -> NO + O2", 5.5e-12, C=-188, src=IU.format(32))
add(Nn, "NO2 + O -> NO3", 3.2951e-12, b=-1.537, C=140.0, third="M folded in", src=IU.format(33) + "; effective fit made here",
    notes="FALLOFF folded in at N = 2.446e25 m-3, fit 300-500 K. TROE: k0 = 1.3e-31 (T/300)^-1.5 [N2], kinf = 2.3e-11 (T/300)^0.24, Fc = 0.6.")
add(Nn, "NO3 + O -> O2 + NO2", 1.7e-11, src=IU.format(34))
add(Nn, "NO + O3 -> NO2 + O2", 1.4e-12, C=1310, src=IU.format(54), notes="Kossyi (85) 4.3e-12 exp(-1560/T).")
add(Nn, "NO2 + O3 -> NO3 + O2", 1.4e-13, C=2470, src=IU.format(58))
add(Nn, "NO + NO3 -> NO2 + NO2", 1.8e-11, C=-110, src=IU.format(57))
add(Nn, "NO2 + NO3 -> N2O5", 1.6572e-11, b=-2.921, C=780.2, third="M folded in", src=IU.format(61) + "; effective fit made here",
    notes="FALLOFF folded in at N = 2.446e25 m-3, fit 300-500 K (near high-pressure limit). TROE: k0 = 3.6e-30 (T/300)^-4.1 [N2], kinf = 1.9e-12 (T/300)^0.2, Fc = 0.35. Using k0 x N alone would be ~70x too fast.")
add(Nn, "N2O5 -> NO2 + NO3", 4.3913e15, order=1, b=-2.372, C=11666.6, third="M folded in", src=IU.format(62) + "; effective fit made here",
    notes="UNIMOLECULAR, A in s-1. FALLOFF folded in at N = 2.446e25 m-3, fit 300-500 K. TROE: k0 = 1.3e-3 (T/300)^-3.5 exp(-11000/T) [N2] cm3/s, kinf = 9.7e14 (T/300)^0.1 exp(-11080/T) s-1, Fc = 0.35.")
add(Nn, "NO2 + NO3 -> NO + NO2 + O2", 2.3e-13, C=1600, src=K92.format(89))
add(Nn, "NO3 + NO3 -> NO2 + NO2 + O2", 5e-12, C=3000, src=K92.format(88))
add(TB, "NO + NO + O2 -> NO2 + NO2", 3.3e-39, order=3, C=-530, third="none (O2 is a reactant)", src=IU.format(53))
add(Nn, "O1D + N2O -> NO + NO", 7.2e-11, src=IU.format(37))
add(Nn, "O1D + N2O -> N2 + O2", 4.4e-11, src=IU.format(37))
add(TB, "O1D + N2 + N2 -> N2O + N2", 2.8e-36, order=3, third="N2", src=IU.format(35))
add(Nn, "O1D + NO2 -> NO + O2", 1.4e-10, src=HGS.format("R567"))

# ================================================================ 8. radiative
R = "radiative"
add(R, "N2B -> N2A", 1.5e5, order=1, src=K92.format(111), notes="First positive system; A in s-1. LoKI uses 2e5.")
add(R, "N2C -> N2B", 3e7, order=1, src=K92.format(117), notes="Second positive system; A in s-1. LoKI uses 2.74e7.")

# ---------------------------------------------------------------- write
cols = ["id", "type", "reaction", "A_SI", "b", "C_K", "temperature_variable", "third_body", "energy_loss_eV", "lxcat_process", "branching", "source", "status", "notes"]
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader()
    for i, r in enumerate(rows, 1):
        r["id"] = "R%03d" % i; w.writerow(r)
print(len(rows), "reactions written")
from collections import Counter
print(Counter(r["type"] for r in rows))
