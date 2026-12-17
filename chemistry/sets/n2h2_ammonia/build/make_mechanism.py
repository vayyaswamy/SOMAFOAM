"""Build the N2/H2 plasma ammonia-synthesis mechanism for SOMAFOAM.

Writes, into the directory given as the first argument (default: this script's directory):
  mechanism_core.csv   reduced set for 1D fluid runs
  mechanism_full.csv   fuller set for 0D runs (contains every core row, same order, plus extras)
  surface_mechanism.csv
  species.csv

Gas-phase rates are entered in the units of the source and converted to the SI form used by the
existing dry-air mechanism (chemistry/mechanism.csv):
  k = A_SI (T/300)^b exp(-C_K/T),  T = Tg, Te or Tion as named in temperature_variable.
order: 1 -> s-1, 2 -> cm3/s -> m3/s (x1e-6), 3 -> cm6/s -> m6/s (x1e-12).
Conversion helpers below handle the Te[eV] forms, the (0.026/Te[eV])^p forms and the
Glarborg mol-cm-s-cal modified-Arrhenius form.

Status flags: V = value read this session in the cited source; L = process and target set identified
in a source read this session, but the rate must come from an LXCat cross section that has not been
downloaded (see lxcat/NEEDED.md); such rows carry no number.
"""
import csv, math, os, sys
import numpy as np

OUTDIR = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
EV = 11604.518          # K per eV
NA = 6.02214076e23
RCAL = 1.98720          # cal mol-1 K-1
N_REF = 2.446e19        # cm-3, 1 atm and 300 K (same reference density as the air mechanism)

# ---------------------------------------------------------------- source strings
G98 = "Gordiets et al. 1998 PSST 7 363, Table {} ({})"
G98II = "Gordiets et al. 1998 PSST 7 379 (Part II), {}"
H17 = "Hong et al. 2017 J. Phys. D 50 154005, Table 2 ({}); corrigendum 2018 J. Phys. D 51 109501 checked"
VV = "van 't Veer et al. 2020 PSST 29 045020, Table {} ({})"
JR = "Jimenez-Redondo et al. 2020 PSST 29 085023, Table A1 ({})"
AK = "Arakoni et al. 2007 J. Phys. D 40 2476, Table 1 (citing their ref. {})"
GL = "Glarborg et al. 2018 PECS 67 31, Table {} reaction {}"
CAR = ("Carrasco et al. 2011 PCCP 13 19561 as tabulated in Hong et al. 2017 Table 2 ({}) and "
       "van 't Veer et al. 2020 Table A1 ({}); primary not read")
PH = "Phelps database, LXCat (N2 blocks of file air_Phelps.txt used by the air model; copy in lxcat/)"

rows = []          # each: dict(..., sets="C" core+full or "F" full only)


def add(sets, typ, rxn, A=None, order=2, b=0.0, C=0.0, tv="Tg", third="", eloss="", lx="", br="1",
        src="", st="V", notes="", si=False):
    """A in source cm units unless si=True (then A is already SI)."""
    if A is None:
        Asi = ""
    else:
        Asi = A if si else A * {1: 1.0, 2: 1e-6, 3: 1e-12}[order]
    rows.append(dict(sets=sets, type=typ, reaction=rxn,
                     A_SI="" if A is None else "%.4e" % Asi,
                     b="" if A is None else "%g" % round(b, 6), C_K="" if A is None else "%g" % round(C, 4),
                     temperature_variable=tv, third_body=third, energy_loss_eV=eloss,
                     lxcat_process=lx, branching=br, source=src, status=st, notes=notes))


def te_ev(A, p, Cev):
    """A Te[eV]^p exp(-Cev/Te[eV]) cm3/s -> (A_cm, b, C_K) in the (Te/300)^b exp(-C/Te) form."""
    return A * (300.0 / EV) ** p, p, Cev * EV


def p026(A, p):
    """A (0.026/Te[eV])^p -> A' (Te/300)^-p with Te in K."""
    return A * (0.026 * EV / 300.0) ** p, -p


def glarborg(A, beta, Ecal):
    """Glarborg k = A T^beta exp(-E/RT), mol cm s cal -> cm3/s in (T/300)^b exp(-C/T) form."""
    return A / NA * 300.0 ** beta, beta, Ecal / RCAL


def fit_abc(f, T):
    """Least-squares fit of ln k = ln A + b ln(T/300) - C/T. Returns A, b, C, max rel. deviation."""
    T = np.asarray(T, float); y = np.log(f(T))
    M = np.vstack([np.ones_like(T), np.log(T / 300.0), -1.0 / T]).T
    c, *_ = np.linalg.lstsq(M, y, rcond=None)
    fit = np.exp(M @ c); dev = np.max(np.abs(fit / f(T) - 1.0))
    return math.exp(c[0]), c[1], c[2], dev


fits = {}   # recorded for notes / printout

# ================================================================ 1. electron impact, Boltzmann tables
T = "electron_table"
add("C", T, "electron + N2 -> electron + electron + N2p", tv="Te", eloss="15.6", lx="E + N2 -> E + E + N2+, Ionization",
    src=PH + "; Rapp & Englander-Golden 1965 per file comment", notes="Total ionization, as in the air mechanism R001.")
for lab, thr in (("N2(A3,v0-4)", "6.17"), ("N2(A3,v5-9)", "7.00"), ("N2(A3,v10-)", "7.80")):
    add("C", T, "electron + N2 -> electron + N2A", tv="Te", eloss=thr, lx="E + N2 -> E + %s, Excitation" % lab,
        src=PH + "; lumping as in air mechanism (Kossyi eq. 1)")
for lab, thr in (("N2(B3)", "7.35"), ("N2(W3)", "7.36"), ("N2(B'3)", "8.16")):
    add("C", T, "electron + N2 -> electron + N2B", tv="Te", eloss=thr, lx="E + N2 -> E + %s, Excitation" % lab,
        src=PH + "; lumping as in air mechanism (Kossyi eq. 2)", notes="" if lab == "N2(B3)" else "Cascades to B3.")
for lab, thr in (("N2(a'1)", "8.40"), ("N2(a1)", "8.55"), ("N2(w1)", "8.89")):
    add("C", T, "electron + N2 -> electron + N2ap", tv="Te", eloss=thr, lx="E + N2 -> E + %s, Excitation" % lab,
        src=PH + "; lumping as in air mechanism (Kossyi eq. 3)", notes="" if lab == "N2(a'1)" else "Cascades to a'1.")
for lab, thr in (("N2(C3)", "11.03"), ("N2(E3)", "11.87"), ("N2(a''1)", "12.25")):
    add("C", T, "electron + N2 -> electron + N2C", tv="Te", eloss=thr, lx="E + N2 -> E + %s, Excitation" % lab,
        src=PH + "; lumping as in air mechanism (Kossyi eq. 4)", notes="" if lab == "N2(C3)" else "Cascades to C3.")
add("C", T, "electron + N2 -> electron + N + N2D", tv="Te", eloss="13.0", lx="E + N2 -> E + N2(SUM), Excitation",
    src=PH + " (comment: sum of singlet states, Zipf-McLaughlin 1978); dissociation via predissociating singlets as in Gordiets et al. 1998 Part I sec. 2 and Hong et al. 2017 sec. 2.1.1",
    notes="PRODUCT MAPPING (assumption, same as air mechanism R023): N(4S)+N(2D). Hong et al. take the N2 dissociation cross section as the sum of singlet states above about 12 eV.")
add("C", T, "electron + N2 -> electron + N2", tv="Te", eloss="0.02-2.35", lx="E + N2 -> E + N2(rot); N2(v1); N2(v1res); N2(v2)...N2(v8)", src=PH,
    notes="ENERGY LOSS ONLY, no species change; N2(v) not tracked (see notes.md section on vibrational kinetics).")
add("C", T, "electron + N2 -> electron + N2", tv="Te", eloss="18.8", lx="E + N2 -> E + E + N2+(B2SIGMA), Ionization", src=PH + " (comment: Borst-Zipf)",
    notes="Partial emission cross section contained in the total ionization; energy loss only or omit. Never a second N2p source.")
# H2: data set not yet downloaded -> status L, no number
H2SET = "H2 set to be downloaded from LXCat (Phelps or IST-Lisbon; see lxcat/NEEDED.md); process used by Hong et al. 2017 (W2, W3, W10) and van 't Veer et al. 2020 (G1, G7, G19)"
add("C", T, "electron + H2 -> electron + electron + H2p", tv="Te", lx="PENDING: H2 total (non-dissociative) ionization, threshold about 15.4 eV per downloaded file",
    src=H2SET, st="L", notes="Rate from Boltzmann solver once the H2 set is in place. Energy loss from file threshold.")
add("C", T, "electron + H2 -> electron + H + H", tv="Te", lx="PENDING: H2 b3Sigma_u+ excitation (dissociative triplet)",
    src=H2SET + "; Yoon et al. 2008 JPCRD 37 913 is the evaluation cited by van 't Veer (G19)", st="L",
    notes="PRODUCT MAPPING (assumption): b3Sigma_u+ is repulsive and gives 2H(1s). Fallback analytic form, verified: Carrasco via Hong W23, 1.75e-7 Te[eV]^-1.24 exp(-12.59/Te[eV]) cm3/s (see notes.md); never load both.")
add("C", T, "electron + H2 -> electron + H + H", tv="Te", lx="PENDING: H2 a3Sigma_g+ and c3Pi_u excitations",
    src=H2SET, st="L",
    notes="PRODUCT MAPPING (assumption): the bound triplets a and c decay radiatively to b3Sigma_u+ and so also give 2H. Only if the downloaded set lists them separately.")
add("C", T, "electron + H2 -> electron + H2", tv="Te", lx="PENDING: H2 singlet excitations (B1Sigma_u+, C1Pi_u and higher)",
    src=H2SET, st="L", notes="ENERGY LOSS ONLY (assumption): singlets radiate back to X (Lyman/Werner bands).")
add("C", T, "electron + H2 -> electron + H2", tv="Te", lx="PENDING: H2 rotational and vibrational excitations",
    src=H2SET, st="L", notes="ENERGY LOSS ONLY, H2(v) not tracked.")
add("C", T, "electron + NH3 -> electron + electron + NH3p", tv="Te", lx="PENDING: NH3 parent ionization (Hayashi NH3 set or Rejoub et al. 2001 partial cross sections)",
    src="Process and data source as used by Jimenez-Redondo et al. 2020 Table A1 (e43), citing Hayashi 1987 and Rejoub et al. 2001 J. Chem. Phys. 115 5053", st="L",
    notes="Trace target: compute from the EEDF but leave out of the EEDF itself. Carrasco polynomial (Hong W8) not used because it is unphysical below about 3 eV.")
add("F", T, "electron + H2 -> H + Hm", tv="Te", lx="PENDING: H2 dissociative attachment",
    src=H2SET + "; Celiberto et al. 2009/2012 vibrationally resolved set used by van 't Veer (G49)", st="L", notes="")
add("F", T, "electron + NH3 -> electron + electron + NH2p + H", tv="Te", lx="PENDING: NH3 dissociative ionization to NH2+",
    src="Jimenez-Redondo et al. 2020 Table A1 (e44), citing Hayashi 1987 and Rejoub et al. 2001", st="L", notes="Trace target.")
add("F", T, "electron + NH3 -> NH2 + Hm", tv="Te", lx="PENDING: NH3 dissociative attachment to H-",
    src="Jimenez-Redondo et al. 2020 Table A1 (e48), citing Hayashi 1987 and Sharp & Dowell 1969", st="L", notes="Trace target. NH2- channel (e47) omitted with NH2m.")
add("F", T, "electron + N -> electron + electron + Np", tv="Te", lx="PENDING: N atom ionization (IST-Lisbon)",
    src="van 't Veer et al. 2020 Table A1 (G9), IST-Lisbon database", st="L", notes="Trace target.")

# ================================================================ 2. electron reactions with analytic Te forms
E = "electron_arrhenius_Te"
CARR = "SPECIAL NOTE: analytic Te-fit from Carrasco 2011 assuming a Maxwellian EEDF; replace by cross-section rates if an NH3/NHx set is adopted."
for rx, Cev, w, g in (("electron + NH3 -> electron + NH2 + H", 4.4, "W27", "G24"),
                      ("electron + NH3 -> electron + NH + H2", 5.5, "W28", "G25"),
                      ("electron + NH2 -> electron + NH + H", 7.6, "W26", "G23"),
                      ("electron + NH2 -> electron + N + H2", 7.6, "W25", "G22"),
                      ("electron + NH -> electron + N + H", 8.6, "W24", "G21")):
    a, bb, cc = te_ev(5.0e-8, 0.5, Cev)
    add("C", E, rx, a, b=bb, C=cc, tv="Te", src=CAR.format(w, g), notes="5.0e-8 Te[eV]^0.5 exp(-%.1f/Te[eV]) cm3/s. " % Cev + CARR)
a, bb, cc = te_ev(6.5e-9, 0.49, 12.89)
add("F", E, "electron + H -> electron + electron + Hp", a, b=bb, C=cc, tv="Te", src=CAR.format("W5", "G10 uses a cross section"),
    notes="6.5e-9 Te[eV]^0.49 exp(-12.89/Te[eV]) cm3/s.")
a, bb, cc = te_ev(3.0e-8, 0.44, 37.72)
add("F", E, "electron + H2 -> electron + electron + H + Hp", a, b=bb, C=cc, tv="Te", src=CAR.format("W30", "G15 uses Yoon 2008"),
    notes="3.0e-8 Te[eV]^0.44 exp(-37.72/Te[eV]) cm3/s.")
# dissociative recombination
kN2 = 1.8e-7
add("C", E, "electron + N2p -> N + N", 0.50 * kN2, b=-0.39, tv="Te", src=VV.format("A1", "G26") + ", citing Capitelli et al. 2000; same in Hong W31",
    notes="0.50 x 1.8e-7 (300/Te)^0.39. Air mechanism uses Kossyi 2.8e-7 (300/Te)^0.5; see conflicts.")
add("C", E, "electron + N2p -> N + N2D", 0.45 * kN2, b=-0.39, tv="Te", src=VV.format("A1", "G27") + "; same in Hong W32")
add("C", E, "electron + N2p -> N + N", 0.05 * kN2, b=-0.39, tv="Te", src=VV.format("A1", "G28") + "; same in Hong W33",
    notes="CORE PRODUCT MAPPING: source product N + N(2P); N(2P) not solved in the core set and mapped to N(4S), its main fate (quenching by N2 and N).")
rows[-1]["sets"] = "Ccore"     # core only; the full set carries the N2P version below
add("Ffull", E, "electron + N2p -> N + N2P", 0.05 * kN2, b=-0.39, tv="Te", src=VV.format("A1", "G28") + "; same in Hong W33")
add("C", E, "electron + N4p -> N2 + N2", 2.3e-6, b=-0.53, tv="Te", src=VV.format("A1", "G32") + "; Gordiets R61 and Hong W35 identical")
a, bb = te_ev(3.13e-7, -0.41, 0.0)[:2]
add("F", E, "electron + N4p -> N2 + N + N", a, b=bb, tv="Te", src=VV.format("A1", "G33") + ", citing Nighan 1970", notes="3.13e-7 Te[eV]^-0.41.")
add("C", E, "electron + H2p -> H + H", 3.0e-8, b=-0.5, tv="Te", src=G98.format(5, "R62"),
    notes="3e-8 (300/Te)^0.5. Carrasco polynomial (Hong W36, van 't Veer G34) gives 5.6e-9 at 2 eV against 3.4e-9 here.")


def kH3(Te_K):   # van 't Veer (A2) total of G35 + G36, Te in eV inside
    t = Te_K / EV
    return 8.39e-9 + 3.02e-9 * t - 3.80e-10 * t**2 + 1.31e-11 * t**3 + 2.42e-13 * t**4 - 2.30e-14 * t**5 + 3.55e-16 * t**6


Tg_e = np.linspace(0.5, 6.0, 56) * EV
A3, b3, C3, d3 = fit_abc(lambda t: 0.5 * kH3(t), Tg_e)
fits["e+H3p (each channel)"] = (A3, b3, C3, d3, "Te 0.5-6 eV")
for rx, g in (("electron + H3p -> H + H + H", "G35"), ("electron + H3p -> H2 + H", "G36")):
    add("C", E, rx, A3, b=b3, C=C3, tv="Te", src=VV.format("A1", g) + ", eq. (A2), from Carrasco 2011; A-b-C is a fit made here",
        notes="SPECIAL_FORM: k = 0.5 x (8.39e-9 + 3.02e-9 Te - 3.80e-10 Te^2 + 1.31e-11 Te^3 + 2.42e-13 Te^4 - 2.30e-14 Te^5 + 3.55e-16 Te^6) cm3/s, Te in eV. Fit over 0.5-6 eV, max deviation %.0f%%. Gordiets R63 gives 1.55e-7 (300/T)^0.97 to H2 + H only." % (100 * d3))
a, bb = p026(7.1e-7, 0.72)
add("C", E, "electron + N2Hp -> N2 + H", a, b=bb, tv="Te", src=VV.format("A1", "G44") + "; Hong W46; Gordiets R64 same prefactor with (300/T)^0.72",
    notes="7.1e-7 (0.026/Te[eV])^0.72.")
for rx, A, p, w, g, s in (("electron + NH3p -> NH2 + H", 1.55e-7, 0.5, "W43", "G41", "C"),
                          ("electron + NH3p -> NH + H + H", 1.55e-7, 0.5, "W42", "G40", "C"),
                          ("electron + NH4p -> NH3 + H", 8.01e-7, 0.605, "W44", "G42", "C"),
                          ("electron + NH4p -> NH2 + H + H", 1.23e-7, 0.605, "W45", "G43", "C"),
                          ("electron + NHp -> N + H", 4.3e-8, 0.5, "W39", "G37", "F"),
                          ("electron + NH2p -> NH + H", 1.02e-7, 0.4, "W40", "G38", "F"),
                          ("electron + NH2p -> N + H + H", 1.98e-7, 0.4, "W41", "G39", "F")):
    a, bb = p026(A, p)
    add(s, E, rx, a, b=bb, tv="Te", src=CAR.format(w, g), notes="%.3g (0.026/Te[eV])^%g." % (A, p))
add("F", E, "electron + N3p -> N2 + N", 2.0e-7, b=-0.5, tv="Te", src=VV.format("A1", "G29") + "; Hong W34")
a, bb = te_ev(6.91e-8, -0.5, 0.0)[:2]
add("F", E, "electron + N3p -> N2A + N", a, b=bb, tv="Te", src=VV.format("A1", "G30") + ", citing Nighan 1970", notes="6.91e-8 Te[eV]^-0.5.")
add("F", E, "electron + N3p -> N2B + N", a, b=bb, tv="Te", src=VV.format("A1", "G31") + ", citing Nighan 1970", notes="6.91e-8 Te[eV]^-0.5.")
# three-body electron-ion recombination
a, bb = te_ev(2.49e-29, -1.5, 0.0)[:2]
add("C", E, "electron + N2p + M -> N2 + M", a, order=3, b=bb, tv="Te", third="M", src=VV.format("A1", "G48") + ", citing Nighan 1970",
    notes="2.49e-29 Te[eV]^-1.5 cm6/s, equal to 6.0e-27 (300/Te)^1.5 as in the air mechanism (Kossyi 44).")
add("C", E, "electron + electron + N2p -> electron + N2", 1.0e-19, order=3, b=-4.5, tv="Te", third="electron", src=VV.format("A1", "G47"),
    notes="Third body is an electron; negligible at Te > 1 eV.")
add("F", E, "electron + electron + Np -> electron + N", 7.0e-20, order=3, b=-4.5, tv="Te", third="electron", src=VV.format("A1", "G45"))
add("F", E, "electron + Np + M -> N + M", 6.0e-27, order=3, b=-1.5, tv="Te", third="M", src=VV.format("A1", "G46") + ", citing Kossyi 1992")

# ================================================================ 3. ion-molecule (Tion)
I = "ion_field"
add("C", I, "N2p + N2 + N2 -> N4p + N2", 5.2e-29, order=3, b=-2.2, tv="Tion", third="N2", src=VV.format("A3", "G142") + "; Hong W51",
    notes="Gordiets R58 5e-29; Jimenez-Redondo 6.8e-29 (300/T)^1.64. Source third body N2(X,V) only.")


def kN4(T):
    return np.where(T < 1700.0, 2.1e-16 * np.exp(T / 121.0), 5e-10)


Tg_i = np.linspace(300, 900, 61)
A4, b4, C4, d4 = fit_abc(lambda t: 2.1e-16 * np.exp(t / 121.0), Tg_i)
fits["N4p+N2"] = (A4, b4, C4, d4, "Tion 300-900 K")
add("C", I, "N4p + N2 -> N2p + N2 + N2", A4, b=b4, C=C4, tv="Tion", src=VV.format("A3", "G124") + "; Hong W55; A-b-C is a fit made here",
    notes="SPECIAL_FORM: 2.1e-16 exp(Tion/121) cm3/s for Tion < 1700 K, 5e-10 above (Hong W55). Fit 300-900 K, max deviation %.0f%%; evaluate with Tion capped at 900 K because the fit diverges above it (same treatment as the air mechanism R081). Gordiets R50 uses exp(T/120)." % (100 * d4))
add("C", I, "N2p + H2 -> N2Hp + H", 2.0e-9, tv="Tion", src=VV.format("A3", "G119") + ", citing Carrasco 2011; Hong W47",
    notes="Gordiets R52 and Jimenez-Redondo (im6) give 1.7e-9.")
add("C", I, "N4p + H2 -> N2Hp + H + N2", 6.7 * 1.7e-9, tv="Tion", src=G98.format(4, "R54") + "; Jimenez-Redondo im12 gives 1.139e-8",
    notes="Gordiets gives 6.7 x k(R52) = 1.14e-8, above the Langevin limit; any value above about 1e-10 makes N4p conversion instantaneous at 1 atm, so the choice is not sensitive. Not in Hong or van 't Veer.")
add("F", I, "N4p + H2 -> H2p + N2 + N2", 3e-10, C=1800, tv="Tion", src=G98.format(4, "R53"), notes="Endothermic channel.")
add("C", I, "N2p + NH3 -> NH3p + N2", 1.95e-9, tv="Tion", src=VV.format("A3", "G121") + ", citing Carrasco 2011; Hong W52")
add("C", I, "H2p + H2 -> H3p + H", 2.0e-9, tv="Tion", src=VV.format("A3", "G127") + "; Hong W61", notes="Gordiets R51 2.1e-9.")
add("C", I, "H2p + N2 -> N2Hp + H", 2.0e-9, tv="Tion", src=VV.format("A3", "G128") + ", citing Anicich 1993; Hong W63", notes="Gordiets R55 1.95e-9.")
add("C", I, "H2p + NH3 -> NH3p + H2", 5.7e-9, tv="Tion", src=VV.format("A3", "G129") + ", citing Anicich 1993; Hong W62")
add("C", I, "H3p + N2 -> N2Hp + H2", 1.8e-9, tv="Tion", src=G98.format(4, "R56") + "; Jimenez-Redondo im22")
add("C", I, "H3p + NH3 -> NH4p + H2", 4.4e-9, tv="Tion", src=JR.format("im23") + "; Arakoni Table 1, 4.4e-9")
add("C", I, "N2Hp + NH3 -> NH4p + N2", 2.3e-9, tv="Tion", src=VV.format("A3", "G139") + "; Hong W74; Jimenez-Redondo im24",
    notes="Hong et al. removed W74 in the corrigendum for numerical stability only.")
add("C", I, "NH3p + NH3 -> NH4p + NH2", 2.10e-9, tv="Tion", src=VV.format("A3", "G138") + ", citing Anicich 1993; Hong W73",
    notes="Jimenez-Redondo im32 and Arakoni 2.2e-9.")
add("C", I, "NH3p + H2 -> NH4p + H", 4.0e-13, tv="Tion", src=JR.format("im33") + "; Arakoni Table 1, 4e-13")
add("F", I, "N2p + N -> Np + N2", 7.2e-13, b=1.0, tv="Tion", src=VV.format("A3", "G118"), notes="Hong W49 uses (Teff/300)^2.2.")
add("F", I, "N2p + N2A -> N3p + N", 3.0e-10, tv="Tion", src=VV.format("A3", "G120") + "; Hong W48")
add("F", I, "N3p + N -> N2p + N2", 6.6e-11, tv="Tion", src=VV.format("A3", "G122") + "; Hong W53")
add("F", I, "N4p + N -> Np + N2 + N2", 1.0e-11, tv="Tion", src=VV.format("A3", "G123") + "; Hong W54")
add("F", I, "Np + H2 -> NHp + H", 5.0e-10, tv="Tion", src=VV.format("A3", "G114") + ", citing Anicich 1993; Hong W56", notes="Jimenez-Redondo im2 5.6e-10.")
add("F", I, "Np + NH3 -> NH2p + NH", 0.20 * 2.35e-9, tv="Tion", src=VV.format("A3", "G115"))
add("F", I, "Np + NH3 -> NH3p + N", 0.71 * 2.35e-9, tv="Tion", src=VV.format("A3", "G116"))
add("F", I, "Np + NH3 -> N2Hp + H2", 0.09 * 2.35e-9, tv="Tion", src=VV.format("A3", "G117"))
add("F", I, "Np + H -> N + Hp", 2.0e-9, tv="Tion", src=JR.format("im1") + "; Arakoni Table 1")
add("F", I, "Hp + NH3 -> NH3p + H", 5.2e-9, tv="Tion", src=VV.format("A3", "G125") + "; Hong W64")
add("F", I, "H2p + H -> Hp + H2", 6.4e-10, tv="Tion", src=VV.format("A3", "G126") + "; Hong W60")
add("F", I, "NHp + H2 -> H3p + N", 0.15 * 1.23e-9, tv="Tion", src=VV.format("A3", "G130"))
add("F", I, "NHp + H2 -> NH2p + H", 0.85 * 1.23e-9, tv="Tion", src=VV.format("A3", "G131"))
add("F", I, "NHp + NH3 -> NH3p + NH", 0.75 * 2.40e-9, tv="Tion", src=VV.format("A3", "G132"))
add("F", I, "NHp + NH3 -> NH4p + N", 0.25 * 2.40e-9, tv="Tion", src=VV.format("A3", "G133"))
add("F", I, "NHp + N2 -> N2Hp + N", 6.5e-10, tv="Tion", src=VV.format("A3", "G134"))
add("F", I, "NH2p + H2 -> NH3p + H", 1.95e-10, tv="Tion", src=VV.format("A3", "G135"), notes="Arakoni and Jimenez-Redondo 1e-9.")
add("F", I, "NH2p + NH3 -> NH3p + NH2", 0.5 * 2.30e-9, tv="Tion", src=VV.format("A3", "G136"))
add("F", I, "NH2p + NH3 -> NH4p + NH", 0.5 * 2.30e-9, tv="Tion", src=VV.format("A3", "G137"))
add("F", I, "N2p + N + N2 -> N3p + N2", 9.0e-30, order=3, C=-400, tv="Tion", third="N2", src=VV.format("A3", "G140") + "; Hong W50")
add("F", I, "Np + N2 + N2 -> N3p + N2", 1.7e-29, order=3, b=-2.1, tv="Tion", third="N2", src=VV.format("A3", "G141"))
add("F", I, "Np + N + N2 -> N2p + N2", 1.0e-29, order=3, tv="Tion", third="N2", src=VV.format("A3", "G143"))

# ================================================================ 4. negative-ion and ion-ion reactions (Tg)
Nn = "neutral"; TB = "three_body"; Q = "quench"; R = "radiative"
add("F", Nn, "Hm + H -> H2 + electron", 1.8e-9, src=G98.format(4, "R57") + "; Jimenez-Redondo im34")
for rx, r in (("Hm + H2p -> H + H + H", "R65"), ("Hm + H3p -> H2 + H + H", "R66"), ("Hm + N2p -> N2 + H", "R67"),
              ("Hm + N4p -> N2 + N2 + H", "R68"), ("Hm + N2Hp -> H2 + N2", "R69")):
    add("F", Nn, rx, 2e-7, b=-1.0, src=G98.format(6, r), notes="Gordiets: 2e-7 (300/T) assumed for R65 and same for R66-R69. Hong and van 't Veer identical.")
for rx, r in (("Hm + H2p + M -> H2 + H + M", "R70"), ("Hm + H3p + M -> H2 + H2 + M", "R71"), ("Hm + N2p + M -> N2 + H + M", "R72"),
              ("Hm + N4p + M -> N2 + N2 + H + M", "R73"), ("Hm + N2Hp + M -> H2 + N2 + M", "R74")):
    add("F", TB, rx, 2e-25, order=3, b=-2.5, third="M", src=G98.format(6, r),
        notes="SENSITIVITY: Gordiets value (assumed). Hong (5e-28) and van 't Veer apply a factor 1/380 to this low-pressure value; not applied here (see notes.md conflict on three-body scaling).")
add("F", Nn, "Hm + NH4p -> NH3 + H2", 3.0e-6, src=JR.format("ii5") + ", citing Arakoni 2007")
for rx in ("Hm + NH3p -> NH3 + H", "Hm + NH2p -> NH2 + H", "Hm + NHp -> NH + H", "Hm + Np -> N + H"):
    add("F", Nn, rx, 3.0e-6, src=JR.format("ii4") + ", citing Arakoni 2007", notes="Product H + M as printed.")
add("F", Nn, "Hm + Hp -> H + H", 8.73e-9, b=-0.5, src=JR.format("ii1") + ", citing Eerden et al. 1995")

# ================================================================ 5. excited N2 and N(2D,2P) (Tg)
add("C", Q, "N2A + N2 -> N2 + N2", 3e-16, src=G98.format(1, "R3") + "; Hong W77; van 't Veer G59")
add("C", Q, "N2A + N -> N2 + N", 2e-12, src=G98.format(1, "R1") + "; Hong W75; van 't Veer G58")
add("C", Q, "N2A + N -> N2 + N", 4e-11, b=-2.0 / 3.0, src=G98.format(1, "R2") + "; Hong W76; van 't Veer G57",
    notes="CORE PRODUCT MAPPING: source product N2 + N(2P); N(2P) mapped to N(4S) in the core set.")
rows[-1]["sets"] = "Ccore"
add("Ffull", Q, "N2A + N -> N2 + N2P", 4e-11, b=-2.0 / 3.0, src=G98.format(1, "R2") + "; Hong W76; van 't Veer G57")
add("C", Nn, "N2A + N2A -> N2 + N2B", 7e-11, src=G98.format(1, "R4"),
    notes="Hong W78 and van 't Veer G61 use 3e-10; Jimenez-Redondo n2 7.7e-11 (Guerra/Alves). See conflicts.")
add("C", Nn, "N2A + N2A -> N2 + N2C", 1.5e-10, src=G98.format(1, "R5") + "; Hong W79; van 't Veer G62")
add("C", Nn, "N2A + N2A -> N2 + N + N", 3e-11, src=G98.format(1, "R6") + "; Hong W80", notes="Gordiets: rough estimate (~3e-11, p.w.).")
add("C", Q, "N2B + N2 -> N2A + N2", 3e-11, src=G98.format(1, "R8") + "; Hong W82; van 't Veer G64", notes="Jimenez-Redondo n10 0.95 x 3e-11.")
add("C", Q, "N2B + N2 -> N2 + N2", 2e-12, src=G98.format(1, "R9") + "; Hong W83; van 't Veer G63", notes="Jimenez-Redondo n11 0.05 x 3e-11.")
add("C", Q, "N2ap + N2 -> N2B + N2", 1.9e-13, src=G98.format(1, "R10") + "; Hong W84; van 't Veer G56")
add("C", Q, "N2C + N2 -> N2ap + N2", 1e-11, src=G98.format(1, "R16") + "; van 't Veer G65")
add("C", Q, "N2A + H -> N2 + H", 5e-11, src=G98.format(1, "R18") + "; Hong W92; van 't Veer G78")
add("C", Nn, "N2A + H2 -> N2 + H + H", 2e-10, C=3500, src=G98.format(1, "R19") + "; Hong W93; van 't Veer G79")
add("C", Q, "N2A + NH3 -> N2 + NH3", 1.6e-10, src=G98.format(1, "R20") + "; Hong W94; van 't Veer G80",
    notes="Pure quenching as printed in all three sources; a dissociative channel was not found in the sources read.")
add("C", Q, "N2B + H2 -> N2A + H2", 2.5e-11, src=G98.format(1, "R21") + "; Hong W95; van 't Veer G81")
add("C", Q, "N2ap + H -> N2 + H", 1.5e-11, src=G98.format(1, "R22") + "; Hong W96; van 't Veer G82", notes="Gordiets: estimated (~1.5e-11, p.w.).")
add("C", Nn, "N2ap + H2 -> N2 + H + H", 2.6e-11, src=G98.format(1, "R23") + "; Hong W97 as corrected in the 2018 corrigendum; van 't Veer G83",
    notes="Main H2 dissociation channel for H2 fractions below 50% at low pressure (Gordiets Part II fig. 5).")
add("F", Q, "N2ap + N2 -> N2 + N2", 3.7e-16, src=VV.format("A2", "G55") + ", citing Van Gaens & Bogaerts 2013")
add("F", Nn, "N2ap + N2ap -> N4p + electron", 1e-11, src=G98.format(1, "R12") + "; van 't Veer G107",
    notes="Gordiets: N4+ + e or N2+ + N2 + e, split not given; all assigned to N4p here. van 't Veer adds G106 5e-13 to N2+ + N2 + e.")
add("F", Nn, "N2ap + N2A -> N4p + electron", 3.2e-12, src=G98.format(1, "R11") + " (p.w.)", notes="Hong W87 4e-12.")
add("C", Q, "N2D + N2 -> N + N2", 2e-14, src=G98.format(2, "R26"),
    notes="Hong W88 2.3e-14 exp(-510/T); van 't Veer G51 2.4e-14 (any M); Jimenez-Redondo n20 1e-13 exp(-510/T). See conflicts.")
add("C", Nn, "N2D + H2 -> NH + H", 2.3e-12, src=G98.format(2, "R29") + "; Hong W99; van 't Veer G85")
add("C", Nn, "N2D + NH3 -> NH + NH2", 1.1e-10, src=G98.format(2, "R30") + "; Hong W100; van 't Veer G86")
add("F", Q, "N2P + N -> N + N", 1.8e-12, src=G98.format(2, "R27") + "; Hong W89")
add("F", Q, "N2P + N -> N2D + N", 6.0e-13, src=H17.format("W90"), notes="van 't Veer G52 puts 1.8e-12 into this channel.")
add("F", Q, "N2P + N2 -> N + N2", 2e-18, src=G98.format(2, "R28") + "; van 't Veer G53", notes="Hong W91 and Jimenez-Redondo n21 6e-14; see conflicts.")
add("F", Nn, "N2P + H2 -> NH + H", 2.5e-14, src=G98.format(2, "R31") + "; Hong W101; van 't Veer G87")

# ================================================================ 6. N, H, NHx neutral chemistry (Tg)
add("C", Nn, "N + H2 -> NH + H", 4e-10, b=0.5, C=16600, src="Gordiets et al. 1998 PSST 7 363, eq. (A8) with Ea = 16600 K and K0 = 4e-10 (T/300)^0.5, section 2; Hong W98 and van 't Veer G75",
    notes="Thermal (v = 0) limit of the alpha-model expression. In the source the rate is k0 exp(-(Ea - 0.3 Ev)/T) for H2(v); van 't Veer let it act on H2(v>0) only. Negligible without H2(v); see notes.md.")
add("C", Nn, "N + NH -> H + N2", 5e-11, src=G98.format(3, "R33") + "; Hong W102; van 't Veer G66", notes="Arakoni 2.5e-11.")
add("C", Nn, "H + NH -> N + H2", 5.4e-11, C=165, src=G98.format(3, "R34") + "; Hong W103; van 't Veer G67")
add("C", Nn, "H + NH2 -> NH + H2", 6.6e-11, C=1840, src=G98.format(3, "R38") + "; Hong W107; van 't Veer G71", notes="Arakoni 1.1e-10 exp(-4451/T).")
add("C", Nn, "N + NH2 -> N2 + H2", 1.2e-10, src=G98.format(3, "R39") + ", second alternative; choice per Gordiets Part II eq. (61b)",
    notes="Gordiets lists N2 + 2H OR N2 + H2, each 1.2e-10, as alternatives and found (61b) fits better. Hong W108/W109 and van 't Veer G72/G73 include BOTH (total 2.4e-10); see conflicts.")
add("C", Nn, "H2 + NH2 -> NH3 + H", 5.4e-11, C=6492, src=G98.format(3, "R41") + "; Hong W111; van 't Veer G76", notes="Arakoni 2.1e-12 exp(-4277/T), 10x faster at 400 K.")
a, bb, cc = glarborg(6.4e5, 2.39, 10171)
add("C", Nn, "H + NH3 -> NH2 + H2", a, b=bb, C=cc, src=GL.format(9, 53),
    notes="6.4e5 T^2.39 exp(-10171 cal/RT) cm3 mol-1 s-1. Gordiets R42 8.4e-14 (T/300)^4.1 exp(-4760/T) is 2.7x lower at 300 K.")
a, bb, cc = glarborg(2.1e13, 0.0, 15417)
add("F", Nn, "NH + H2 -> NH2 + H", a, b=bb, C=cc, src=GL.format(9, 57),
    notes="2.1e13 exp(-15417 cal/RT) cm3 mol-1 s-1; reverse of H + NH2 -> NH + H2.")
add("F", Nn, "NH + NH -> H2 + N2", 5e-14, b=1.0, src=G98.format(3, "R35") + "; Hong W104; van 't Veer G68", notes="Jimenez-Redondo n48 uses (T/300)^0.5.")
add("F", Nn, "NH + NH -> N + NH2", 1.7e-12, b=1.5, src=G98.format(3, "R36") + "; Hong W105; van 't Veer G69")
add("F", Nn, "NH + NH -> N2 + H + H", 8.5e-11, src=G98.format(3, "R37") + "; Hong W106; van 't Veer G70", notes="Arakoni 1.2e-9.")
add("F", Nn, "NH + NH2 -> NH3 + N", 1.66e-12, src=G98.format(3, "R40") + " (printed as NH3 + H, unbalanced); products as corrected in Hong W110 and van 't Veer G74")
add("F", Nn, "NH + NH -> N2H2", 3.5e-12, third="M folded in", src=AK.format("[59]") + "; Jimenez-Redondo n51", notes="Two-body association as printed; pressure dependence unknown.")
add("F", Nn, "NH + NH2 -> N2H2 + H", 2.5e-9, b=-0.5, src=AK.format("[46]") + "; Jimenez-Redondo n53")
add("F", Nn, "NH + NH2 -> N2H3", 1.2e-10, third="M folded in", src=AK.format("[56]") + "; Jimenez-Redondo n54", notes="Two-body association as printed.")
add("F", Nn, "NH2 + NH2 -> N2H2 + H2", 1.3e-12, src=AK.format("[54]") + "; Jimenez-Redondo n57")
add("F", Nn, "NH2 + NH2 -> NH3 + NH", 1.8e-14, b=2.79, C=660, src=AK.format("[55]") + "; Jimenez-Redondo n58")
add("F", TB, "NH2 + NH2 + NH3 -> N2H4 + NH3", 6.9e-30, order=3, third="none (NH3 is a reactant)", src=AK.format("[46]") + "; Jimenez-Redondo n59",
    notes="Third body NH3 only, as printed for an NH3 discharge; N2 and H2 efficiencies unknown, so this underestimates N2H4 formation in N2/H2.")
add("F", TB, "NH + NH3 + NH3 -> N2H4 + NH3", 1e-33, order=3, third="none (NH3 is a reactant)", src=AK.format("[69]") + "; Jimenez-Redondo n56")
add("F", TB, "NH + NH3 + M -> N2H4 + M", 4e-35, order=3, third="M", src=JR.format("n55") + ", citing Arakoni 2007")
add("F", Nn, "N2H2 + H -> N2 + H2 + H", 4.5e-13, b=2.63, C=-115, src=AK.format("[62]") + "; Jimenez-Redondo n60",
    notes="Lumps N2H2 + H -> NNH + H2 followed by fast NNH -> N2 + H (Arakoni eqs. 9-10); NNH not solved (see notes.md).")
add("F", Nn, "N2H2 + NH2 -> N2 + H + NH3", 1.5e-13, b=4.05, C=-810, src=JR.format("n61") + ", citing Arakoni 2007")
add("F", Nn, "N2H3 + H -> NH2 + NH2", 2.7e-12, src=JR.format("n62") + ", citing Arakoni 2007")
add("F", Nn, "N2H3 + N2H3 -> NH3 + NH3 + N2", 5.0e-12, src=JR.format("n63") + ", citing Arakoni 2007")
add("F", Nn, "N2H3 + N2H3 -> N2H4 + N2H2", 2.0e-11, src=JR.format("n64") + ", citing Arakoni 2007")
add("F", Nn, "N2H4 + H -> N2H3 + H2", 1.2e-11, C=1260, src=JR.format("n65") + ", citing Arakoni 2007")
add("F", Nn, "N2H4 + N -> N2H2 + NH2", 1.3e-13, src=JR.format("n66") + ", citing Arakoni 2007")
add("F", Nn, "N2H4 + NH2 -> N2H3 + NH3", 5.2e-13, src=JR.format("n67") + ", citing Arakoni 2007")

# ---------------------------------------------------------------- three-body (unscaled values)
SC = "SENSITIVITY: Hong 2017 and van 't Veer 2020 multiply the Gordiets value by 1/380; not applied here (see notes.md conflict on three-body scaling)."
add("C", TB, "N + N + M -> N2 + M", 8.3e-34, order=3, C=-500, third="M", src=G98.format(3, "R43"),
    notes="van 't Veer G88 1.38e-33 exp(503/T) (Clyne & Stedman); Arakoni 7.2e-33. " + SC)
add("C", TB, "N + N + M -> N2A + M", 1.7e-33, order=3, third="M", src=G98.format(1, "R24"),
    notes="Source M = N2, H2 (1e-32 for M = N, H, full set). Capitelli value via van 't Veer G91 identical for M = N2.")
add("C", TB, "N + N + M -> N2B + M", 2.4e-33, order=3, third="M", src=G98.format(1, "R25"), notes="Source M = N2, H2 (1.4e-32 for M = N, H, full set).")
add("F", TB, "N + N + N -> N2A + N", 1e-32, order=3, third="none (N is a reactant)", src=G98.format(1, "R24") + "; van 't Veer G89")
add("F", TB, "N + N + H -> N2A + H", 1e-32, order=3, third="H", src=G98.format(1, "R24"))
add("F", TB, "N + N + N -> N2B + N", 1.4e-32, order=3, third="none (N is a reactant)", src=G98.format(1, "R25") + "; van 't Veer G90")
add("F", TB, "N + N + H -> N2B + H", 1.4e-32, order=3, third="H", src=G98.format(1, "R25"))
add("C", TB, "H + H + H2 -> H2 + H2", 8.8e-33, order=3, b=-0.6, third="H2", src=G98.format(3, "R44") + "; Arakoni 8.9e-33",
    notes="van 't Veer G104 same value x 1/380. " + SC)
add("C", TB, "H + H + N2 -> H2 + N2", 8.3e-33, order=3, b=-1.0, third="N2", src=G98.format(3, "R44"), notes=SC)
add("C", TB, "N + H + M -> NH + M", 5e-32, order=3, third="M", src=AK.format("[46] Kushner 1992") + "; Jimenez-Redondo n43",
    notes="Gordiets R45 assumed 1e-33 (and van 't Veer G95 1e-33/380). 50x spread; first-priority sensitivity test.")
add("C", TB, "N + H2 + M -> NH2 + M", 1e-36, order=3, third="M", src=AK.format("[66] Petrishchev & Sapozhkov 1981") + "; Jimenez-Redondo n40",
    notes="Gordiets R46 gives only an upper bound < 1e-34 (assumed); Hong W121 2.6e-37 and van 't Veer G96 1e-34/380.")
add("C", TB, "H + NH + M -> NH2 + M", 1e-32, order=3, third="M", src=G98.format(3, "R47") + " (assumed in source)", notes=SC)


def kfall(T, k0A=3.6e22, k0b=-1.76, kinf=1.6e14, a=0.5, T3=1e-30, T1=1e30, N=N_REF):
    k0 = k0A * T ** k0b / NA ** 2          # cm6/s
    ki = kinf / NA                          # cm3/s
    Pr = k0 * N / ki
    Fc = (1 - a) * np.exp(-T / T3) + a * np.exp(-T / T1)
    c = -0.4 - 0.67 * np.log10(Fc); n = 0.75 - 1.27 * np.log10(Fc); d = 0.14
    f1 = (np.log10(Pr) + c) / (n - d * (np.log10(Pr) + c))
    F = 10 ** (np.log10(Fc) / (1 + f1 ** 2))
    return ki * Pr / (1 + Pr) * F


Tg_n = np.linspace(300, 500, 41)
Af, bf, Cf, df = fit_abc(kfall, Tg_n)
fits["H+NH2(+M)"] = (Af, bf, Cf, df, "Tg 300-500 K at N = 2.446e19 cm-3")
add("C", Nn, "H + NH2 -> NH3", Af, b=bf, C=Cf, third="M folded in", src=GL.format(9, 52) + "; effective fit made here",
    notes="FALLOFF folded in at N = 2.446e25 m-3 (1 atm, 300 K), fit 300-500 K, max deviation %.1f%%. TROE: kinf = 1.6e14 cm3/mol/s (2.66e-10 cm3/s), k0 = 3.6e22 T^-1.76 cm6/mol2/s, a = 0.5, T*** = 1e-30, T* = 1e30. k(300 K) = %.2e cm3/s. Gordiets R48 5.5e-30 cm6/s (low-pressure limit only, 1.35e-10 cm3/s at 1 atm); Hong W123 1.4e-32 = Gordiets/380." % (100 * df, kfall(300.0)))
add("C", TB, "NH + H2 + M -> NH3 + M", 2.5e-35, order=3, b=1.0, C=-1700, third="M", src=G98.format(3, "R49") + ", citing their ref. [65]",
    notes="Jimenez-Redondo n41 uses (T/300)^2.63. Spin-forbidden for NH(X3Sigma-); at 1 atm and 300 K it converts NH to NH3 in about 1 us, so it can dominate NH3 formation. " + SC)

# ================================================================ 7. radiative
add("C", R, "N2B -> N2A", 1.34e5, order=1, src=VV.format("A2", "G111") + "; Hong W19", notes="A in s-1. Air mechanism (Kossyi) 1.5e5; Jimenez-Redondo 2.0e5.")
add("C", R, "N2C -> N2B", 2.45e7, order=1, src=VV.format("A2", "G113") + "; Hong W21", notes="A in s-1. Air mechanism 3e7; Jimenez-Redondo 2.74e7.")
add("C", R, "N2ap -> N2", 1.0e2, order=1, src=VV.format("A2", "G112") + "; Hong W20", notes="A in s-1.")
add("F", R, "N2A -> N2", 0.5, order=1, src=VV.format("A2", "G110"), notes="A in s-1.")

# ================================================================ write gas-phase sets
cols = ["id", "type", "reaction", "A_SI", "b", "C_K", "temperature_variable", "third_body", "energy_loss_eV", "lxcat_process", "branching", "source", "status", "notes"]


def write_set(fname, keep):
    out = [r for r in rows if keep(r["sets"])]
    with open(os.path.join(OUTDIR, fname), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader()
        for i, r in enumerate(out, 1):
            r2 = dict(r); r2["id"] = "R%03d" % i; w.writerow(r2)
    return out


core = write_set("mechanism_core.csv", lambda s: s in ("C", "Ccore"))
full = write_set("mechanism_full.csv", lambda s: s in ("C", "F", "Ffull"))

# ================================================================ surface mechanism
scols = ["id", "type", "reaction", "gamma_metal", "gamma_Al2O3", "gamma_ND", "Ea_eV", "Ed_eV", "source", "status", "notes"]
srows = []


def sadd(typ, rxn, gm="", ga="", gn="", Ea="", Ed="", src="", st="V", notes=""):
    srows.append(dict(type=typ, reaction=rxn, gamma_metal=gm, gamma_Al2O3=ga, gamma_ND=gn, Ea_eV=Ea, Ed_eV=Ed, source=src, status=st, notes=notes))


HT5 = "Hong et al. 2017 Table 5 ({}), corrected per 2018 corrigendum; metal values from Carrasco 2011"
VB1 = "van 't Veer et al. 2020 Table B1 ({})"
JRw = "Jimenez-Redondo et al. 2020 Table A1 ({})"
# wall de-excitation (gas species only)
sadd("wall_quench", "N2A -> N2", "1e-3", "1e-3", "1e-3", src="Hong et al. 2017 Table 2 (W125), from Gordiets et al. 1998; " + VB1.format("S1"),
     notes="gamma surface independent in Hong. Jimenez-Redondo w19 uses 1.0 on steel/aluminium.")
sadd("wall_quench", "N2ap -> N2B", "1e-3", "1e-3", "1e-3", src="Hong et al. 2017 Table 2 (W126); " + VB1.format("S2, printed N2(A1)"),
     notes="Jimenez-Redondo w20 returns N2(a') to N2(X) with gamma 1.")
sadd("wall_quench", "N2D -> N", "1.0", "1.0", "1.0", src=JRw.format("w23"), notes="Gordiets Part I treats the N(2D) wall loss as diffusion-limited (large gamma).")
sadd("wall_quench", "N2P -> N", "1.0", "1.0", "1.0", src=JRw.format("w24"), notes="Full set only.")
# ion neutralization (products returned to gas)
for rx, w in (("N2p -> N2", "w26"), ("N4p -> N2 + N2", "w28"), ("N3p -> N2 + N", "w27"), ("Np -> N", "w25"), ("Hp -> H", "w29"),
              ("H2p -> H2", "w30"), ("H3p -> H2 + H", "w31"), ("N2Hp -> H + N2", "w32"), ("NHp -> NH", "w33"), ("NH2p -> NH2", "w34"),
              ("NH3p -> NH3", "w35"), ("NH4p -> NH3 + H", "w36")):
    l, r_ = rx.split(" -> ")
    sadd("ion_neutralization", l + " + electron -> " + r_, "1.0", "1.0", "1.0", src=JRw.format(w),
         notes="The electron is supplied by the wall (metal) or taken from the stored surface charge (dielectric), not from the gas; it is written only to balance charge.")
# adsorption
for rx, gm, ga, gn, s3 in (("N + Sv -> Ns", "1", "1e-1", "2e-1", "S1"), ("H + Sv -> Hs", "1", "1e-2", "2e-2", "S2"),
                           ("NH + Sv -> NHs", "1", "1e-2", "2e-2", "S3"), ("NH2 + Sv -> NH2s", "1", "1e-2", "2e-2", "S4")):
    vb = {"S1": "S6", "S2": "S7", "S3": "S8", "S4": "S9"}[s3]
    sadd("adsorption", rx, gm, ga, gn, src=HT5.format(s3) + "; " + VB1.format(vb) + " (metal 1); Jimenez-Redondo w1-w4 (1.0)",
         notes="Hong prints Al2O3/ND/metal as 1e-1/2e-1/1 for N and 1e-2/2e-2/1 for H, NH, NH2. N(2D) and N(2P) adsorb like N in van 't Veer (N(X,E)).")
# Eley-Rideal
ER = (("N + Ns -> N2 + Sv", "6e-3", "6e-4", "1.2e-3", "S5", "S10", "w8 1.2e-2"),
      ("H + Hs -> H2 + Sv", "1.5e-3", "1.5e-4", "3.0e-4", "S6", "S11", "w7 3.5e-3"),
      ("N + Hs -> NHs", "1e-2", "1e-3", "2e-3", "S7", "S12", "w9 1.5e-3"),
      ("NH + Hs -> NH2s", "1e-2", "1e-3", "2e-3", "S8", "S13", "w12 1.5e-3"),
      ("NH2 + Hs -> NH3 + Sv", "1e-2", "1e-3", "2e-3", "S9", "S17", "w14 1.5e-3"),
      ("H + Ns -> NHs", "8e-3", "8e-4", "1.6e-3", "S10", "S14", "w10 1.2e-3"),
      ("H + NHs -> NH2s", "8e-3", "8e-4", "1.6e-3", "S11", "S15", "w11 1.2e-3"),
      ("H + NH2s -> NH3 + Sv", "8e-3", "8e-4", "1.6e-3", "S12", "S18", "w13 1.2e-3"),
      ("H2 + NHs -> NH3 + Sv", "8e-4", "8e-5", "1.6e-4", "S13", "S19", "w15 1.2e-4"))
for rx, gm, ga, gn, s, v, j in ER:
    sadd("eley_rideal", rx, gm, ga, gn, src=HT5.format(s) + "; " + VB1.format(v) + " (metal)",
         notes="Jimenez-Redondo (stainless steel, assumed) %s." % j + (" Hong prints S12 product as NH3 only; free site restored here." if s == "S12" else ""))
# Langmuir-Hinshelwood (Ea from corrigendum; Ed per surface)
for rx, Ea, s, v, j in (("Ns + Hs -> NHs + Sv", "1.099", "S14", "S20", "w18 E_LH 1.5"),
                        ("NHs + Hs -> NH2s + Sv", "0.3", "S15", "S21", "w16 E_LH 0.70"),
                        ("NH2s + Hs -> NH3 + Sv + Sv", "0.2", "S16", "S22", "w17 E_LH 0.60")):
    sadd("langmuir_hinshelwood", rx, Ea=Ea, Ed="0.2 (metal); 0.5 (Al2O3); 0.3 (ND)", src=HT5.format(s) + "; " + VB1.format(v),
         notes="k_LH = nu/(4 S_T) exp(-(Ea+Ed)/(kB Tw)), nu = 1e13 s-1, S_T = 1e15 cm-2. Corrigendum swapped S15/S16 Ea to 0.3/0.2 eV. Jimenez-Redondo %s eV (total)." % j)
# dissociative adsorption
sadd("dissociative_adsorption", "N2 + Sv + Sv -> Ns + Ns", gm="see notes", ga="see notes", gn="see notes",
     src=HT5.format("S17") + " and Table 6 (Hansen et al. 1992 fit); " + VB1.format("S23") + "; Jimenez-Redondo w5 3.5e-7",
     notes="gamma(Ez,v) from log10 gamma = a_v + b_v[1-exp(-c_v Ez)] + [1-exp(-d_v Ez)] (Hong eq. 38; as printed) averaged over the flux distribution P(Ez) (van 't Veer B6-B7); Hong scales by 0.01/0.1/1 for Al2O3/ND/metal. For v = 0 and Ez -> 0, gamma -> 10^-6.616 = 2.4e-7, close to Jimenez-Redondo 3.5e-7.")
for sp in ("N2A", "N2B", "N2ap", "N2C"):
    sadd("dissociative_adsorption", "%s + Sv + Sv -> Ns + Ns" % sp, "1e-1", "1e-3", "1e-2", src=HT5.format("S17 footnote b") + "; " + VB1.format("S24"),
         notes="Assumed in Hong et al. for all electronically excited N2.")
sadd("dissociative_adsorption", "H2 + Sv + Sv -> Hs + Hs", "1e-3", "1e-5", "1e-4", src=HT5.format("S18") + "; " + VB1.format("S25") + "; Jimenez-Redondo w6 1e-3",
     notes="H2(v=1,2,3) on Al2O3 1e-4, 5e-4, 1e-3 (x10 ND, x100 metal) in Hong; van 't Veer metal 1e-2, 5e-2, 1e-1. Not used here because H2(v) is not solved.")
# desorption
sadd("desorption", "NH3s -> NH3 + Sv", src="Carrasco 2011 via Hong et al. 2017 sec. 2: adsorbed NH3 desorbs spontaneously, NH3(s) not defined",
     notes="Implemented implicitly: every surface step that forms NH3 releases it to the gas and frees the site. Listed for completeness, not a separate rate.")
sadd("desorption", "Ns -> N + Sv", src="Hong et al. 2017 sec. 2.2.1 and Carrasco 2011: no spontaneous desorption of N, H or NHx",
     notes="Rate zero in Hong/Carrasco/van 't Veer. Gordiets Part II includes desorption of chemisorbed species with Arrhenius frequency factors but gives activation energies only as fits (E = 3000 K for S15, S16, S19, S22); not used.")

with open(os.path.join(OUTDIR, "surface_mechanism.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=scols); w.writeheader()
    for i, r in enumerate(srows, 1):
        r["id"] = "S%03d" % i; w.writerow(r)

# ================================================================ species
AM = {"N": 14.0067, "H": 1.00794}
ME = 5.48579909e-4
# D at 400 K from van 't Veer Table B2 (m2/s), scaled to 300 K by (300/400)^1.5 (Hong et al. sec. 2.1.5: D ~ T^1.5/p)
DB2 = {"N": (6.910e-5, 2.234e-4), "H": (2.005e-4, 3.650e-4), "N2": (3.470e-5, 1.700e-4), "H2": (1.262e-4, 2.497e-4),
       "NH": (5.848e-5, 1.871e-4), "NH2": (5.260e-5, 1.681e-4)}
XN2, XH2 = 0.25, 0.75
sc = (300.0 / 400.0) ** 1.5


def Dmix(key):
    dn, dh = DB2[key]; dn *= sc; dh *= sc
    return 1.0 / (XN2 / dn + XH2 / dh), dn, dh


MU = {"Np": 2.88e-4, "N2p": 1.60e-4, "N3p": 2.66e-4, "N4p": 2.32e-4}   # Hong et al. 2017 sec. 2.1.3 citing Tsyganov et al.
sp_list = [
    # name, composition, role, Dkey, sets, note
    ("N2", {"N": 2}, "background", None, "C", ""),
    ("H2", {"H": 2}, "background", None, "C", ""),
    ("electron", {}, "solved", None, "C", "Transport from the Boltzmann solver tables."),
    ("N2p", {"N": 2}, "solved", None, "C", ""), ("N4p", {"N": 4}, "solved", None, "C", ""),
    ("H2p", {"H": 2}, "solved", None, "C", ""), ("H3p", {"H": 3}, "solved", None, "C", ""),
    ("N2Hp", {"N": 2, "H": 1}, "solved", None, "C", ""), ("NH3p", {"N": 1, "H": 3}, "solved", None, "C", ""),
    ("NH4p", {"N": 1, "H": 4}, "solved", None, "C", "Terminal positive ion with N2Hp."),
    ("N2A", {"N": 2}, "solved", "N2", "C", "N2(A3Sigma_u+)."), ("N2B", {"N": 2}, "solved", "N2", "C", "N2(B3Pi_g)."),
    ("N2ap", {"N": 2}, "solved", "N2", "C", "N2(a'1Sigma_u-)."), ("N2C", {"N": 2}, "solved", "N2", "C", "N2(C3Pi_u)."),
    ("N", {"N": 1}, "solved", "N", "C", "N(4S)."), ("N2D", {"N": 1}, "solved", "N", "C", "N(2D)."),
    ("H", {"H": 1}, "solved", "H", "C", ""), ("NH", {"N": 1, "H": 1}, "solved", "NH", "C", ""),
    ("NH2", {"N": 1, "H": 2}, "solved", "NH2", "C", ""), ("NH3", {"N": 1, "H": 3}, "solved", None, "C", "Product. No D in the sources read."),
    ("Np", {"N": 1}, "solved", None, "F", ""), ("N3p", {"N": 3}, "solved", None, "F", ""), ("Hp", {"H": 1}, "solved", None, "F", ""),
    ("NHp", {"N": 1, "H": 1}, "solved", None, "F", ""), ("NH2p", {"N": 1, "H": 2}, "solved", None, "F", ""),
    ("Hm", {"H": 1}, "solved", None, "F", "Negative ion."),
    ("N2P", {"N": 1}, "solved", "N", "F", "N(2P)."),
    ("N2H2", {"N": 2, "H": 2}, "solved", None, "F", "Diazene."), ("N2H3", {"N": 2, "H": 3}, "solved", None, "F", ""),
    ("N2H4", {"N": 2, "H": 4}, "solved", None, "F", "Hydrazine."),
    ("Sv", {}, "solved", None, "S", "SURFACE: vacant site, density in m-2 (S_T = 1e19 m-2 total)."),
    ("Ns", {"N": 1}, "solved", None, "S", "SURFACE: adsorbed N, m-2."), ("Hs", {"H": 1}, "solved", None, "S", "SURFACE: adsorbed H, m-2."),
    ("NHs", {"N": 1, "H": 1}, "solved", None, "S", "SURFACE: adsorbed NH, m-2."), ("NH2s", {"N": 1, "H": 2}, "solved", None, "S", "SURFACE: adsorbed NH2, m-2."),
    ("NH3s", {"N": 1, "H": 3}, "solved", None, "S", "SURFACE: not solved; desorbs instantly (listed for the desorption row only)."),
]
with open(os.path.join(OUTDIR, "species.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["name", "charge", "mass_amu", "composition", "role", "D_m2s", "mu_m2Vs", "source", "notes"])
    for name, comp, role, dk, sets, note in sp_list:
        q = -1 if name == "electron" else (1 if name.endswith("p") and name != "N2ap" else (-1 if name.endswith("m") else 0))
        mass = ME if name == "electron" else sum(AM[e] * n for e, n in comp.items()) - q * ME
        compstr = " ".join("%s:%d" % (e, comp[e]) for e in ("N", "H") if e in comp)
        D = mu = ""; src = []; nt = {"C": "Core and full sets. ", "F": "Full set only. ", "S": "Surface mechanism. "}[sets] + note
        if dk:
            Dm, dn, dh = Dmix(dk)
            D = "%.3e" % Dm
            src.append("D: van 't Veer et al. 2020 Table B2 (400 K) scaled by (300/400)^1.5; Blanc's law for 25% N2 / 75% H2")
            nt += " D in N2 %.3e, in H2 %.3e m2/s at 300 K." % (dn, dh)
            if dk != name:
                nt += " Excited state given the D of its ground state (Gordiets 1998 Part I sec. 2.4)."
        if name in MU:
            mu = "%.2e" % MU[name]
            src.append("mu: Hong et al. 2017 sec. 2.1.3 citing Tsyganov et al. (value in cm2/V/s converted)")
            nt += " Mobility in N2 as quoted by Hong; probably a reduced mobility at 273 K, so multiply by about 1.1 for 1 atm and 300 K if confirmed."
        w.writerow([name, q, "%.5f" % mass, compstr, role, D, mu, "; ".join(src), nt.strip()])

# ---------------------------------------------------------------- report
from collections import Counter
print("core:", len(core), "reactions", dict(Counter(r["type"] for r in core)), "status", dict(Counter(r["status"] for r in core)))
print("full:", len(full), "reactions", dict(Counter(r["type"] for r in full)), "status", dict(Counter(r["status"] for r in full)))
print("surface:", len(srows), "rows", dict(Counter(r["type"] for r in srows)))
print("species:", len(sp_list))
for k, (A, b, C, d, rng) in fits.items():
    print("fit %-22s A=%.4e (cm units) b=%.4f C=%.1f maxdev=%.1f%% over %s" % (k, A, b, C, 100 * d, rng))
print("H+NH2(+M) at 300/400/500 K: %.3e %.3e %.3e cm3/s" % tuple(kfall(np.array([300.0, 400.0, 500.0]))))
