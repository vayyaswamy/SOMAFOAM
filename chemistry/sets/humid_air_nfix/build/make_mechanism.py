"""Build mechanism_humid_addon.csv, the humid-air / nitrogen-fixation add-on to
chemistry/mechanism.csv (dry-air ozone/NOx set, 201 reactions, 26 species).

Rates are entered in the units of their source and converted to SI here:
order 1 -> s-1, order 2 -> cm3/s -> m3/s (x1e-6), order 3 -> cm6/s -> m6/s (x1e-12).
Sakiyama et al. 2012 already uses SI (m3/s, m6/s); those rows pass si=True.
k = A_SI (T/300)^b exp(-C_K/T), with T the variable named in temperature_variable.

Pressure-dependent (Troe) reactions are folded in at N = 2.446e25 m-3 (1 atm, 300 K)
and fitted over 300-500 K, exactly as in chemistry/make_mechanism.py.

Usage:  python make_mechanism.py mechanism_humid_addon.csv mechanism_humid_addon_eH2O_fallback.csv
"""
import csv, math, sys
import numpy as np

OUT = sys.argv[1] if len(sys.argv) > 1 else "mechanism_humid_addon.csv"
OUT_FB = sys.argv[2] if len(sys.argv) > 2 else "mechanism_humid_addon_eH2O_fallback.csv"
EV = 11604.518          # K per eV
NGAS_CM3 = 2.446e19     # cm-3, 1 atm and 300 K, same as the dry-air file
rows, fb_rows = [], []

# ---------------------------------------------------------------- source strings
IU = "Atkinson et al. 2004 ACP 4 1461, Table 1 reaction {}"
IUDS = "Atkinson et al. 2004 ACP 4 1461, data sheet {}"
S12 = "Sakiyama et al. 2012 J. Phys. D 45 425201, Table 2 ({}), citing {}"
L10 = "Liu et al. 2010 PSST 19 025018, Table A1 reaction {}, citing {}"
VG = "Van Gaens & Bogaerts 2013 J. Phys. D 46 275201, appendix table reaction ({}), citing {}"
ITK = "Itikawa & Mason 2005 J. Phys. Chem. Ref. Data 34 1 (LXCat 'Itikawa' H2O set); process list as used by Van Gaens & Bogaerts 2013 reactions (255)-(264) and Liu et al. 2010 reactions 2-10, 67-69"
GEN = ("Kossyi-type generic ion-ion recombination as tabulated by Van Gaens & Bogaerts 2013 (e.g. reactions (720)-(722), (1748)-(1785)) "
       "and Liu et al. 2010 Table A1 (e.g. 334, 335, 341), citing Kossyi et al. 1992")


def add(typ, rxn, A=None, order=2, b=0.0, C=0.0, tv="Tg", third="", eloss="", lx="", br="1",
        src="", st="V", notes="", si=False, target=None):
    if A is None:
        Asi = ""
    else:
        Asi = A if si else A * {1: 1.0, 2: 1e-6, 3: 1e-12}[order]
    (rows if target is None else target).append(dict(
        type=typ, reaction=rxn, A_SI="" if A is None else "%.4e" % Asi,
        b="" if A is None else "%g" % b, C_K="" if A is None else "%g" % C,
        temperature_variable=tv, third_body=third, energy_loss_eV=eloss, lxcat_process=lx,
        branching=br, source=src, status=st, notes=notes))


def troe_k(T, k0, kinf, Fc):
    """k0 already multiplied by [M] (cm3/s or s-1); kinf in the same unit; Fc number."""
    kr = k0 / kinf
    N = 0.75 - 1.27 * math.log10(Fc)
    logF = math.log10(Fc) / (1.0 + (math.log10(kr) / N) ** 2)
    return k0 / (1.0 + kr) * 10 ** logF


def fit_ABC(kfun, T1=300.0, T2=500.0, n=41):
    """least-squares fit ln k = ln A + b ln(T/300) - C/T over T1..T2; returns A, b, C, max rel dev."""
    T = np.linspace(T1, T2, n)
    k = np.array([kfun(t) for t in T])
    X = np.column_stack([np.ones_like(T), np.log(T / 300.0), -1.0 / T])
    coef, *_ = np.linalg.lstsq(X, np.log(k), rcond=None)
    A, b, C = math.exp(coef[0]), coef[1], coef[2]
    kf = A * (T / 300.0) ** b * np.exp(-C / T)
    return A, b, C, float(np.max(np.abs(kf / k - 1.0)))


FITLOG = []


def falloff(rxn, k0f, kinff, Fcf, src, notes, order_out=2):
    """k0f(T) in cm6/s (association) or cm3/s (dissociation), multiplied by NGAS here."""
    kf = lambda T: troe_k(T, k0f(T) * NGAS_CM3, kinff(T), Fcf(T))
    A, b, C, dev = fit_ABC(kf)
    FITLOG.append("%-40s k(300)=%.3e k(500)=%.3e fit maxdev=%.2f%%" % (rxn, kf(300), kf(500), 100 * dev))
    add("neutral", rxn, A, order=order_out, b=round(b, 3), C=round(C, 1), third="M folded in", src=src + "; effective fit made here",
        notes=("UNIMOLECULAR, A in s-1. " if order_out == 1 else "") +
              "FALLOFF folded in at N = 2.446e25 m-3 (1 atm, 300 K), fit 300-500 K, max dev %.1f%%. TROE: %s" % (100 * dev, notes))


def te_eV(A_cm3, b):
    """Liu et al. form A * Te[eV]^b -> A' * (Te/300)^b with Te in K."""
    return A_cm3 * (300.0 / EV) ** b


# ================================================================ 1. electron impact on H2O (Boltzmann tables)
T = "electron_table"
add(T, "electron + H2O -> electron + electron + H2Op", tv="Te", lx="E + H2O -> E + E + H2O+, Ionization (total ionization if the set gives it)", src=ITK, st="L",
    notes="PRODUCT MAPPING: dissociative ionization to OH+, H+, O+ (a minority of the total) mapped onto H2Op, which is justified because OH+ + H2O -> H3O+ + O and -> H2O+ + OH are fast (Liu et al. 2010 reactions 231, 232). Use the TOTAL ionization cross section, not the sum of partials plus total. Threshold from the LXCat file.")
add(T, "electron + H2O -> electron + OH + H", tv="Te", lx="E + H2O -> E + OH + H, Excitation/dissociation", src=ITK, st="L",
    notes="Neutral dissociation (Van Gaens reaction 262). Threshold from the LXCat file.")
add(T, "electron + H2O -> electron + O + H + H", tv="Te", lx="E + H2O -> E + O + H + H, Excitation/dissociation", src=ITK, st="L",
    notes="Van Gaens reaction 263; include only if the downloaded set contains it.")
add(T, "electron + H2O -> OHm + H", tv="Te", lx="E + H2O -> OH- + H, Attachment", src=ITK, st="L", notes="Dissociative attachment, OH- channel.")
add(T, "electron + H2O -> OHm + H", tv="Te", lx="E + H2O -> H- + OH, Attachment", src=ITK + "; H- + H2O -> OH- + H2 at 3.8e-9 cm3/s (Sakiyama R249)", st="L",
    notes="PRODUCT MAPPING: H- is not tracked; it converts to OH- within ~1 ns at 1-3% H2O. Charge and elements are conserved, but the true net products are OH- + OH + H2 with one more H2O consumed.")
add(T, "electron + H2O -> Om + H2", tv="Te", lx="E + H2O -> O- + H2, Attachment", src=ITK, st="L", notes="Dissociative attachment, O- channel.")
add(T, "electron + H2O -> electron + H2O", tv="Te", eloss="from file", lx="E + H2O -> E + H2O(rot); H2O(010); H2O(100+001), Excitation", src=ITK, st="L",
    notes="ENERGY LOSS ONLY, no species change. Rotational excitation of the polar H2O molecule controls the low-energy EEDF; the Boltzmann solver must include it (see lxcat/NEEDED.md).")

# ---- fallback analytic e + H2O rates (separate file), Sakiyama Table 2, k = A eps^B exp(-C/eps), eps mean energy in eV, SI units.
# eps = 3 k Te / (2 e) -> eps = Te/7736.3 K; A eps^B exp(-C/eps) = A (300/7736.3)^B (Te/300)^B exp(-7736.3 C / Te)
EPSK = 1.5 * EV
for idx, rx, A, B, Cev in (("R14", "electron + H2O -> electron + electron + H2Op", 9.65e-18, 2.53, 8.99),
                           ("R19", "electron + H2O -> electron + OH + H", 5.15e-15, 0.62, 10.9),
                           ("R72", "electron + H2O -> OHm + H", 9.6e-16, -1.70, 13.31),
                           ("R70", "electron + H2O -> OHm + H", 4.42e-14, -2.0, 13.39),
                           ("R71", "electron + H2O -> Om + H2", 2.97e-15, -1.56, 13.67)):
    add("electron_arrhenius_Te", rx, A * (300.0 / EPSK) ** B, b=B, C=round(Cev * EPSK, 1), tv="Te", si=True,
        src=S12.format(idx, "BOLSIG+ in 79/20/1 N2/O2/H2O at 300 K"), target=fb_rows,
        notes="FALLBACK ONLY, use instead of the electron_table row for the same process when no H2O cross sections are loaded. Te here is 2<eps>/3k in K as in Sakiyama. Fit valid only for humid air near 1% H2O."
              + (" PRODUCT MAPPING: Sakiyama R70 is e + H2O -> H- + OH." if idx == "R70" else ""))

# ================================================================ 2. electron-ion recombination, analytic
E = "electron_arrhenius_Te"
for rx, A, b, num in (("electron + H2Op -> OH + H", 5.1e-8, -0.5, 111), ("electron + H2Op -> O + H2", 1.86e-8, -0.5, 112),
                      ("electron + H2Op -> O + H + H", 2.32e-8, -0.5, 113), ("electron + H3Op -> H2O + H", 5.63e-8, -0.5, 114),
                      ("electron + H3Op -> OH + H + H", 1.05e-7, -0.5, 115)):
    add(E, rx, te_eV(A, b), b=b, tv="Te", src=L10.format(num, "Rosen et al./Anicich as given in Liu"), notes="Liu form %.3g Te[eV]^%g cm3/s converted to (Te/300 K)^b." % (A, b))
add(E, "electron + H5O2p -> H2O + H2O + H", te_eV(1.62e-6, -0.15), b=-0.15, tv="Te", src=L10.format(116, "Bortner & Baurer 1979"), notes="Liu 1.62e-6 Te[eV]^-0.15.")
add(E, "electron + H7O3p -> H2O + H2O + H2O + H", te_eV(2.24e-6, -0.08), b=-0.08, tv="Te", src=L10.format(122, "ref [100] of Liu"), notes="Liu 2.24e-6 Te[eV]^-0.08.")
add(E, "electron + H9O4p -> H2O + H2O + H2O + H2O + H", 3.6e-6, tv="Te", src=L10.format(123, "ref [100] of Liu"),
    notes="H9O4p is the lumped terminal cluster H3O+(H2O)n, n >= 3 (Liu: n = 4-6 recombine at 4e-6, within 11%).")
add(E, "electron + H2O3p -> H2O + O2", te_eV(7.22e-7, -0.2), b=-0.2, tv="Te", src=L10.format(120, "Bortner & Baurer 1979"),
    notes="Liu 7.22e-7 Te[eV]^-0.2. Van Gaens (1703) gives the same rate with products H + OH + O2.")
kNOp = 1.07e-11 * 300 ** -0.85
add(E, "electron + NOp -> N + O", kNOp, b=-0.85, tv="Te", si=True, src=S12.format("R36", "Kossyi et al. 1992"), notes="Sakiyama 1.07e-11 Te[K]^-0.85 m3/s.")
add(E, "electron + NOp -> N2D + O", 4.28e-11 * 300 ** -0.85, b=-0.85, tv="Te", si=True, src=S12.format("R37", "Kossyi et al. 1992"), notes="Sakiyama 4.28e-11 Te[K]^-0.85 m3/s; total equals Kossyi 4.2e-7 (300/Te)^0.85 cm3/s.")

# ================================================================ 3. positive ion-molecule (Tion, as in the dry file)
I = "ion_field"
add(I, "N2p + H2O -> H2Op + N2", 1.8e-9, src=VG.format(1501, "Sieck et al. 2000"))
add(I, "N4p + H2O -> H2Op + N2 + N2", 2.8e-9, src=VG.format(1502, "Sieck et al. 2000"))
add(I, "O2p + H2O + M -> H2O3p + M", 2.6e-28, order=3, b=-4, third="M", src=L10.format(238, "Sieck et al. 2000"),
    notes="Gateway from O2+ to protonated water clusters. At 1% H2O and 300 K this gives 1.6e9 s-1 against about 4.6e8 s-1 for the three dry clustering rows R082-R084, so most O2+ goes to H2O3p.")
add(I, "H2O3p + M -> O2p + H2O + M", 9.72e4 * 300 ** -4, b=-4, C=7610, third="M", src=L10.format(239, "Sieck et al. 2000"), notes="Liu 9.72e4 Tg^-4 exp(-7610/Tg) cm3/s.")
add(I, "O4p + H2O -> H2O3p + O2", 1.7e-9, src=VG.format(1711, "Sieck et al. 2000"))
add(I, "H2O3p + H2O -> H3Op + OH + O2", 1.3e-9, src=VG.format(1713, "Sieck et al. 2000"), notes="Liu (242) gives 3e-10; conflict N5.")
add(I, "H2O3p + H2O -> H3Op + OH + O2", 1.0e-9, src=L10.format(241, "Bortner & Baurer 1979") + "; Van Gaens (1714)",
    notes="PRODUCT MAPPING: true products H4O2+ + O2; H4O2+ (= H3O+.OH) + H2O -> H5O2+ + OH at 1.4e-9 (Liu 243), so H4O2+ is mapped to H3Op + OH and then clusters.")
add(I, "H2O3p + NO -> NOp + H2O + O2", 5.3e-10, src=VG.format(1715, "Sieck et al. 2000"))
add(I, "H2Op + H2O -> H3Op + OH", 1.86e-9, src=VG.format(1507, "Liu 2010; Anicich") + "; Liu 237 1.85e-9")
add(I, "H2Op + O2 -> O2p + H2O", 3.3e-10, src=L10.format(235, "ref [87] of Liu") + "; Van Gaens (1523)", notes="Sakiyama R270 4.3e-10.")
add(I, "H2Op + NO -> NOp + H2O", 2.7e-10, src=VG.format(1535, "UMIST/Woodall 2007"), notes="Sakiyama R271 4.6e-10.")
add(I, "H3Op + H2O + M -> H5O2p + M", 3.2e-27, order=3, b=-4, third="M", src=L10.format(244, "Sieck et al. 2000"))
add(I, "H5O2p + M -> H3Op + H2O + M", 1.05e8 * 300 ** -4, b=-4, C=16430, third="M", src=L10.format(245, "Sieck et al. 2000"), notes="Liu 1.05e8 Tg^-4 exp(-16430/Tg) cm3/s.")
add(I, "H5O2p + H2O + M -> H7O3p + M", 7.4e-27, order=3, b=-7.5, third="M", src=L10.format(246, "Sieck et al. 2000"))
add(I, "H7O3p + M -> H5O2p + H2O + M", 8e16 * 300 ** -7.5, b=-7.5, C=10030, third="M", src=L10.format(247, "Sieck et al. 2000"), notes="Liu 8e16 Tg^-7.5 exp(-10030/Tg) cm3/s.")
add(I, "H7O3p + H2O + M -> H9O4p + M", 2.5e-27, order=3, b=-8.1, third="M", src=L10.format(248, "Sieck et al. 2000"),
    notes="LUMPING: H9O4p is the terminal cluster and stands for H3O+(H2O)n with n >= 3; the n = 4-7 steps of Liu (250-255) are not carried.")
add(I, "H9O4p + M -> H7O3p + H2O + M", 2e18 * 300 ** -8.1, b=-8.1, C=8360, third="M", src=L10.format(249, "Sieck et al. 2000"), notes="Liu 2e18 Tg^-8.1 exp(-8360/Tg) cm3/s.")
add(I, "O2p + NO -> NOp + O2", 4.4e-10, src=VG.format(758, "Kossyi et al. 1992"))
add(I, "N2p + NO -> NOp + N2", 3.3e-10, src=VG.format(878, "Kossyi et al. 1992"))
add(I, "N4p + NO -> NOp + N2 + N2", 4.0e-10, src=VG.format(900, "Kossyi et al. 1992; Sieck et al. 2000"))
add(I, "O4p + NO -> NOp + O2 + O2", 1.0e-10, src=VG.format(842, "Kossyi et al. 1992"))
add(I, "H3Op + NO -> NOp + H + H2O", 1.5e-12, src=VG.format(1553, "Sieck et al. 2000"))

# ================================================================ 4. negative ions
Nn = "neutral"
add(I, "Om + H2O -> OHm + OH", 1.4e-15, si=True, src=S12.format("R198", "Capitelli et al. 2000") + "; Liu 223 1.4e-9 cm3/s")
add(I, "Om + H2 -> OHm + H", 3.3e-17, si=True, src=S12.format("R197", "Capitelli et al. 2000"), notes="Liu 220 gives 3e-11 cm3/s.")
add(Nn, "OHm + O -> HO2 + electron", 2e-16, si=True, src=S12.format("R106", "Herron & Green 2001"), notes="Van Gaens (1402) 4e-10 (T/300)^0.5 cm3/s.")
add(Nn, "OHm + H -> H2O + electron", 1.8e-15, si=True, src=S12.format("R107", "Capitelli et al. 2000") + "; Liu 150")
add(I, "OHm + O3 -> O3m + OH", 9e-16, si=True, src=S12.format("R266", "Herron & Green 2001"), notes="Van Gaens (1412) gives OH- + O3 -> O2- + HO2 at 1.08e-11 cm3/s; conflict N6.")
add(Nn, "O2m + H -> HO2 + electron", 1.4e-15, si=True, src=S12.format("R92", "Herron & Green 2001"))

# ================================================================ 5. ion-ion recombination (Kossyi convention of the dry file)
pos_new = {"H2Op": ("simple", ["H2O"]), "H3Op": ("simple", ["H", "H2O"]), "NOp": ("simple", ["NO"]),
           "H2O3p": ("cluster", ["H2O", "O2"]), "H5O2p": ("cluster", ["H", "H2O", "H2O"]),
           "H7O3p": ("cluster", ["H", "H2O", "H2O", "H2O"]), "H9O4p": ("cluster", ["H", "H2O", "H2O", "H2O", "H2O"])}
pos_old = {"N2p": ("simple", ["N2"]), "O2p": ("simple", ["O2"]), "N4p": ("cluster", ["N2", "N2"]),
           "O4p": ("cluster", ["O2", "O2"]), "O2pN2": ("cluster", ["O2", "N2"])}
neg_all = {"Om": ("simple", ["O"]), "O2m": ("simple", ["O2"]), "O3m": ("simple", ["O3"]),
           "O4m": ("cluster", ["O2", "O2"]), "OHm": ("simple", ["OH"])}
pairs = [(p, n) for p in pos_new for n in neg_all] + [(p, "OHm") for p in pos_old]
for p, n in pairs:
    pc, pp = (pos_new.get(p) or pos_old[p]); nc, nprod = neg_all[n]
    prod = " + ".join(nprod + pp)
    if pc == "simple" and nc == "simple":
        add(Nn, "%s + %s -> %s" % (n, p, prod), 2e-7, b=-0.5, src=GEN, notes="2e-7 (300/T)^0.5 cm3/s, simple ions.")
    else:
        add(Nn, "%s + %s -> %s" % (n, p, prod), 1e-7, src=GEN, notes="1e-7 cm3/s for pairs with a cluster ion, as in the dry file (conflict C11 there).")
for p, n in pairs:
    pc, pp = (pos_new.get(p) or pos_old[p]); nc, nprod = neg_all[n]
    if pc == "simple" and n in ("Om", "O2m", "OHm"):
        add("three_body", "%s + %s + M -> %s + M" % (n, p, " + ".join(nprod + pp)), 2e-25, order=3, b=-2.5, third="M", src=GEN,
            notes="2e-25 (300/T)^2.5 cm6/s; as in the dry file only for O-, O2- (and here OH-) with simple positive ions.")

# ================================================================ 6. neutral HOx chemistry (IUPAC 2004 preferred)
Q = "quench"; TB = "three_body"
add(Nn, "H + HO2 -> H2 + O2", 5.6e-12, src=IU.format(13))
add(Nn, "H + HO2 -> OH + OH", 7.2e-11, src=IU.format(13))
add(Nn, "H + HO2 -> H2O + O", 2.4e-12, src=IU.format(13))
falloff("H + O2 -> HO2", lambda T: 5.4e-32 * (T / 300) ** -1.8, lambda T: 9.5e-11 * (T / 300) ** 0.44, lambda T: 0.5, IU.format(14) + " (k0); kinf and Fc from data-sheet comments (Troe 2000 theory)",
        "k0 = 5.4e-32 (T/300)^-1.8 [N2] cm6/s; kinf = 9.5e-11 (T/300)^0.44 cm3/s and Fc = 0.5 (theory quoted in IUPAC data sheet; Cobos et al. measured kinf 7.5e-11, Fc 0.55).")
add(Nn, "O + OH -> O2 + H", 2.4e-11, C=-110, src=IU.format(15))
add(Nn, "O + HO2 -> OH + O2", 2.7e-11, C=-224, src=IU.format(16))
add(Nn, "O + H2O2 -> OH + HO2", 1.4e-12, C=2000, src=IU.format(17))
add(Nn, "O1D + H2 -> OH + H", 1.1e-10, src=IU.format(18))
add(Nn, "O1D + H2O -> OH + OH", 2.2e-10, src=IU.format(19), notes="Main OH source in the afterglow besides e + H2O. Competes with O1D + N2 (2.6e-11) at 1-3% H2O.")
add(Nn, "OH + H2 -> H2O + H", 7.7e-12, C=2100, src=IU.format(20))
add(Nn, "OH + OH -> H2O + O", 6.2e-14 * (300 / 298) ** 2.6, b=2.6, C=-945, src=IU.format(21), notes="IUPAC 6.2e-14 (T/298)^2.6 exp(945/T) rewritten with T/300.")
falloff("OH + OH -> H2O2", lambda T: 6.9e-31 * (T / 300) ** -0.8, lambda T: 2.6e-11, lambda T: 0.5, IU.format(22),
        "k0 = 6.9e-31 (T/300)^-0.8 [N2], kinf = 2.6e-11, Fc = 0.5.")
add(Nn, "OH + HO2 -> H2O + O2", 4.8e-11, C=-250, src=IU.format(23))
add(Nn, "OH + H2O2 -> H2O + HO2", 2.9e-12, C=160, src=IU.format(24))
add(Nn, "OH + O3 -> HO2 + O2", 1.7e-12, C=940, src=IU.format(25))
add(Nn, "HO2 + HO2 -> H2O2 + O2", 2.2e-13, C=-600, src=IU.format(26) + " and data sheet")
add(TB, "HO2 + HO2 + M -> H2O2 + O2 + M", 1.9e-33, order=3, C=-980, third="M", src=IU.format(27) + " and data sheet", notes="IUPAC k2 for M = N2; 4.5e-32 for O2 vs 5.2e-32 for N2 at 298 K.")
add(TB, "HO2 + HO2 + H2O -> H2O2 + O2 + H2O", 2.2e-13 * 1.4e-21, order=3, C=-(600 + 2200), third="none (H2O is a reactant)", src=IUDS.format("HO2 + HO2 -> H2O2 + O2"),
    notes="Water enhancement of k1: k1 x 1.4e-21 [H2O] exp(2200/T). Factor 2.5 at 3% H2O and 300 K. Exact algebra on the IUPAC expression.")
add(TB, "HO2 + HO2 + H2O -> H2O2 + O2 + H2O", 1.9e-33 * NGAS_CM3 * 1.4e-21, order=3, C=-(980 + 2200), third="M folded in (H2O is a reactant)", src=IUDS.format("HO2 + HO2 -> H2O2 + O2"),
    notes="Water enhancement of k2[M]: 1.9e-33 [M] exp(980/T) x 1.4e-21 [H2O] exp(2200/T), with [M] fixed at 2.446e19 cm-3.")
add(Nn, "HO2 + O3 -> OH + O2 + O2", 2.03e-16, b=4.57, C=-693, src=IU.format(28))
add(Nn, "H + O3 -> OH + O2", 2.8e-17, b=0.75, si=True, src=S12.format("R578", "Capitelli et al. 2000"),
    notes="Van Gaens (1031) 2.71e-11 (T/300)^0.75 plus (1032) HO2 + O 7.51e-13 cm3/s. Not in IUPAC 2004 Table 1.")
add(TB, "H + OH + M -> H2O + M", 6.1e-38 * 300 ** -2, order=3, b=-2, third="M", si=True, src=S12.format("R602", "Kushner 1993"), notes="Sakiyama 6.1e-38 Tg^-2 m6/s.")
add(TB, "H + H + M -> H2 + M", 1.8e-42 / 300, order=3, b=-1, third="M", si=True, src=S12.format("R601", "Kushner 1993"), notes="Sakiyama 1.8e-42 Tg^-1 m6/s.")
add(TB, "O + H + M -> OH + M", 1.62e-44, order=3, third="M", si=True, src=S12.format("R550", "Dorai & Kushner 2003"))
add(Nn, "H + H2O2 -> OH + H2O", 1.69e-17, C=1800, si=True, src=S12.format("R603", "NIST kinetics database"))
add(Nn, "H + H2O2 -> HO2 + H2", 2.8e-18, C=1900, si=True, src=S12.format("R604", "Capitelli et al. 2000"))

# ================================================================ 7. NOx-HOx coupling: HNO2, HNO3, HO2NO2, HNO
falloff("OH + NO -> HNO2", lambda T: 7.4e-31 * (T / 300) ** -2.4, lambda T: 3.3e-11 * (T / 300) ** -0.3, lambda T: math.exp(-T / 1420.0), IU.format(42),
        "k0 = 7.4e-31 (T/300)^-2.4 [N2], kinf = 3.3e-11 (T/300)^-0.3, Fc = exp(-T/1420).")
falloff("OH + NO2 -> HNO3", lambda T: 3.3e-30 * (T / 300) ** -3.0, lambda T: 4.1e-11, lambda T: 0.4, IU.format(43),
        "k0 = 3.3e-30 (T/300)^-3.0 [N2], kinf = 4.1e-11, Fc = 0.4. Main gas-phase HNO3 source.")
add(Nn, "OH + HNO2 -> H2O + NO2", 2.5e-12, C=-260, src=IU.format(39))
k1 = lambda T: 2.4e-14 * math.exp(460 / T)
k3 = lambda T: 6.5e-34 * math.exp(1335 / T)
k4 = lambda T: 2.7e-17 * math.exp(2199 / T)
kHNO3 = lambda T: k1(T) + k3(T) * NGAS_CM3 / (1 + k3(T) * NGAS_CM3 / k4(T))
A_, b_, C_, dev = fit_ABC(kHNO3)
FITLOG.append("%-40s k(300)=%.3e k(500)=%.3e fit maxdev=%.2f%%" % ("OH + HNO3 -> H2O + NO3", kHNO3(300), kHNO3(500), 100 * dev))
add(Nn, "OH + HNO3 -> H2O + NO3", A_, b=round(b_, 3), C=round(C_, 1), third="M folded in", src=IUDS.format("HO + HONO2 -> H2O + NO3") + "; effective fit made here",
    notes="SPECIAL_FORM folded in: k = k1 + k3[M]/(1 + k3[M]/k4), k1 = 2.4e-14 exp(460/T), k3 = 6.5e-34 exp(1335/T), k4 = 2.7e-17 exp(2199/T); [M] = 2.446e19 cm-3; IUPAC valid 200-350 K, extrapolated to 500 K; fit max dev %.1f%%." % (100 * dev))
add(Nn, "OH + HO2NO2 -> H2O + NO2 + O2", 1.9e-12, C=-270, src=IU.format(41) + "; products per Van Gaens (1356)", notes="PRODUCT ASSUMPTION: IUPAC gives 'products'.")
add(Nn, "OH + NO3 -> HO2 + NO2", 2.0e-11, src=IU.format(44))
add(Nn, "HO2 + NO -> OH + NO2", 3.6e-12, C=-270, src=IU.format(45), notes="Converts HO2 to OH and NO to NO2.")
falloff("HO2 + NO2 -> HO2NO2", lambda T: 1.8e-31 * (T / 300) ** -3.2, lambda T: 4.7e-12, lambda T: 0.6, IU.format(46),
        "k0 = 1.8e-31 (T/300)^-3.2 [N2], kinf = 4.7e-12, Fc = 0.6.")
falloff("HO2NO2 -> HO2 + NO2", lambda T: 4.1e-5 * math.exp(-10650 / T), lambda T: 4.8e15 * math.exp(-11170 / T), lambda T: 0.6, IU.format(47),
        "k0 = 4.1e-5 exp(-10650/T) [N2] cm3/s, kinf = 4.8e15 exp(-11170/T) s-1, Fc = 0.6; IUPAC range 260-300 K, extrapolated.", order_out=1)
add(Nn, "HO2 + NO3 -> OH + NO2 + O2", 4.0e-12, src=IU.format(48) + " and data sheet", notes="Branching to OH + NO2 + O2 taken as 1 (Mellouki et al. 1993, preferred by IUPAC). Sakiyama R595/R596 splits 4.8e-12 : 9.2e-13 with HNO3 + O2.")
falloff("NO + NO2 -> N2O3", lambda T: 3.1e-34 * (T / 300) ** -7.7, lambda T: 7.9e-12 * (T / 300) ** 1.4, lambda T: 0.6, IU.format(55),
        "k0 = 3.1e-34 (T/300)^-7.7 [N2], kinf = 7.9e-12 (T/300)^1.4, Fc = 0.6.")
falloff("N2O3 -> NO + NO2", lambda T: 1.9e-7 * (T / 300) ** -8.7 * math.exp(-4880 / T), lambda T: 4.7e15 * (T / 300) ** 0.4 * math.exp(-4880 / T), lambda T: 0.6, IU.format(56),
        "k0 = 1.9e-7 (T/300)^-8.7 exp(-4880/T) [N2] cm3/s, kinf = 4.7e15 (T/300)^0.4 exp(-4880/T) s-1, Fc = 0.6.", order_out=1)
falloff("NO2 + NO2 -> N2O4", lambda T: 1.4e-33 * (T / 300) ** -3.8, lambda T: 1.0e-12, lambda T: 0.4, IU.format(59),
        "k0 = 1.4e-33 (T/300)^-3.8 [N2], kinf = 1.0e-12, Fc = 0.4.")
falloff("N2O4 -> NO2 + NO2", lambda T: 1.3e-5 * (T / 300) ** -3.8 * math.exp(-6400 / T), lambda T: 1.15e16 * math.exp(-6460 / T), lambda T: 0.4, IU.format(60),
        "k0 = 1.3e-5 (T/300)^-3.8 exp(-6400/T) [N2] cm3/s, kinf = 1.15e16 exp(-6460/T) s-1, Fc = 0.4.", order_out=1)
add(Nn, "N2O5 + H2O -> HNO3 + HNO3", 2.5e-22, src=IU.format(63) + " and data sheet (Wahner et al. 1998)", notes="290 K value; no T dependence given.")
add(TB, "N2O5 + H2O + H2O -> HNO3 + HNO3 + H2O", 1.8e-39, order=3, third="none (H2O is a reactant)", src=IU.format(64) + " and data sheet",
    notes="IUPAC Table 1 prints the products as HNO3 + H2O; the data sheet gives 2HNO3 + H2O, used here.")
add(Nn, "H + NO2 -> OH + NO", 4.0e-10, C=340, src=VG.format(1048, "Herron & Green 2001; DeMore et al. 1997"), notes="Sakiyama R590 1.47e-10 cm3/s; same value at 300 K within 13%.")
add(TB, "H + NO + M -> HNO + M", 1e-44, order=3, C=-300, third="M", si=True, src=S12.format("R584", "Person & Ham 1988"),
    notes="Van Gaens (1042) 1.22e-31 (T/300)^-1.17 exp(-212/T) cm6/s is 2.2x higher at 300 K.")
add(Nn, "H + NO3 -> OH + NO2", 5.8e-16, C=750, si=True, src=S12.format("R593", "Capitelli et al. 2000"))
add(Nn, "N + HO2 -> NO + OH", 1.7e-17, C=1000, si=True, src=S12.format("R519", "Capitelli et al. 2000"))
add(Nn, "O + HNO -> OH + NO", 5.99e-17, si=True, src=S12.format("R554", "Matzing 1991"))
add(Nn, "O + HNO2 -> NO2 + OH", 2e-17, C=3000, si=True, src=S12.format("R555", "Dorai & Kushner 2003"))
add(Nn, "H + HNO -> NO + H2", 3e-17, C=500, si=True, src=S12.format("R608", "Herron & Green 2001"))
add(Nn, "H + HNO2 -> NO2 + H2", 2e-17, C=3700, si=True, src=S12.format("R609", "Herron & Green 2001"))
add(Nn, "H + HNO3 -> NO2 + H2O", 1.39e-20 * (300 / 298) ** 3.29, b=3.29, C=3160, si=True, src=S12.format("R610", "NIST kinetics database"), notes="Sakiyama (Tg/298)^3.29 rewritten with T/300.")
add(Nn, "OH + HNO -> NO + H2O", 8e-17, C=500, si=True, src=S12.format("R616", "Herron & Green 2001"))
add(Nn, "HNO + O2 -> NO + HO2", 5.25e-18, C=1510, si=True, src=S12.format("R620", "Dorai & Kushner 2003"))
add(Nn, "HNO + O2 -> NO2 + OH", 1.66e-21, si=True, src=S12.format("R621", "Matzing 1991"))
add(Nn, "HNO + HNO -> N2O + H2O", 1.4e-21, C=1600, si=True, src=S12.format("R622", "Matzing 1991"))
add(Nn, "HNO2 + HNO2 -> NO + NO2 + H2O", 1e-26, si=True, src=S12.format("R623", "Matzing 1991"))
add(Nn, "HNO2 + HNO3 -> NO2 + NO2 + H2O", 1.6e-23, si=True, src=S12.format("R624", "Matzing 1991"))
add(Nn, "NO + HO2 -> HNO + O2", 3.3e-19, C=1000, si=True, src=S12.format("R586", "Capitelli et al. 2000"))

# ================================================================ 8. NO formation through OH; excited-state quenching by H2O
add(Nn, "N + OH -> NO + H", 4.7e-11, src=VG.format(1309, "Herron 2001; Herron & Green 2001"),
    notes="Main humid-air NO channel besides N + O2 at 300 K. The same 4.7e-11 is used by Abdelaziz & Kim 2020 J. Phys. D 53 114001. Sakiyama R518 gives 7.5e-11 (Capitelli et al.); no evaluated (JPL/IUPAC) value was read; conflict N1.")
add(Q, "N2A + H2O -> N2 + OH + H", 5e-20, si=True, src=S12.format("R537", "Capitelli et al. 2000"),
    notes="Van Gaens (1499) 6e-14 cm3/s to the same products, plus (618) a physical quenching 2.1e-10 that is not supported elsewhere; conflict N2.")
add(Q, "N2ap + H2O -> N2 + OH + H", 5e-14, src=VG.format(1500, "Kossyi-based estimate, ref [79] of Van Gaens"))
add(Q, "O2a + H2O -> O2 + H2O", 5e-18, src=IU.format(7) + " (M = H2O)")
add(Q, "O2b + H2O -> O2a + H2O", 4.6e-12, src=IU.format(9) + " (M = H2O); product O2a per Van Gaens (546)",
    notes="IUPAC gives O2(b) + M -> O2 + M; product O2a assumed as for N2 in the dry file. At 3% H2O this is about 80 times faster than O2b + N2 (2.1e-15 cm3/s).")

# ================================================================ 9. OPTIONAL NH block (N(2D) + H2O)
OPT = "OPTIONAL_NH: include only together with species NH. "
add(Q, "N2D + H2O -> NH + OH", 2.5e-10, src=VG.format(1496, "Herron 2001; Herron & Green 2001"),
    notes=OPT + "At 3% H2O this removes N2D about 7 times faster than N2D + O2 (dry row R169/R170), so it diverts N(2D) from NO; conflict N3.")
add(Nn, "NH + O -> NO + H", 1.16e-10, src=VG.format(1565, "Baulch et al.; Tsang & Herron"), notes=OPT)
add(Nn, "NH + O -> OH + N", 1.16e-11, src=VG.format(1566, "Baulch et al.; Tsang & Herron"), notes=OPT)
add(Nn, "NH + O2 -> HNO + O", 2.3e-13, src=VG.format(1569, "Matzing; Kossyi"), notes=OPT)
add(Nn, "NH + O2 -> NO + OH", 9.8e-15, src=VG.format(1568, "Herron 2001; Herron & Green 2001"), notes=OPT)
add(Nn, "NH + NO -> N2O + H", 3.12e-11, src=VG.format(1573, "Kossyi-type sources"), notes=OPT + "Van Gaens (1575) adds NH + NO -> O + H + N2 at 5e-11 from the UMIST astrochemistry database, not used.")
add(Nn, "NH + NO -> N2 + OH", 1.44e-11, src=VG.format(1574, "refs [138],[157] of Van Gaens"), notes=OPT)
add(Nn, "NH + OH -> HNO + H", 4.0e-11, src=VG.format(1351, "refs [16],[138] of Van Gaens"), notes=OPT)
add(Nn, "NH + OH -> NO + H2", 4.0e-11, src=VG.format(1350, "refs [16],[132] of Van Gaens"), notes=OPT)
add(Nn, "NH + N -> N2 + H", 2.5e-11, src=VG.format(1571, "Herron 2001; Herron & Green 2001"), notes=OPT)
add(Nn, "NH + H -> N + H2", 1.7e-11, src=VG.format(1091, "Herron 2001; Herron & Green 2001"), notes=OPT)

# ---------------------------------------------------------------- write
cols = ["id", "type", "reaction", "A_SI", "b", "C_K", "temperature_variable", "third_body", "energy_loss_eV", "lxcat_process", "branching", "source", "status", "notes"]
for fn, rr, pre in ((OUT, rows, "H"), (OUT_FB, fb_rows, "HF")):
    with open(fn, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader()
        for i, r in enumerate(rr, 1):
            r["id"] = "%s%03d" % (pre, i); w.writerow(r)
    print(len(rr), "reactions written to", fn)
from collections import Counter
print(Counter(r["type"] for r in rows))
print(Counter(r["status"] for r in rows))
print("optional NH rows:", sum("OPTIONAL_NH" in r["notes"] for r in rows))
print("falloff fits:"); print("\n".join(FITLOG))
