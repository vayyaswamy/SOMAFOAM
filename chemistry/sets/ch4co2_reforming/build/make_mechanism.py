"""Build the methane-reforming (CH4/CO2 dry reforming, pure CH4, pure CO2) plasma mechanism for SOMAFOAM.

Usage:  python3 make_mechanism.py [xCH4]

xCH4 is the CH4 mole fraction of the CH4/CO2 feed used only to fold collider efficiencies into the
pressure-dependent (fall-off) rows; default 0.5 (1:1 dry reforming).  Use 1.0 for pure CH4 and 0.0 for
pure CO2.  The script writes mechanism_full.csv, mechanism_core.csv and species.csv next to itself.

Every rate is entered in the units of its source and converted here:
  order 1 -> s-1, order 2 -> cm3/s x 1e-6 = m3/s, order 3 -> cm6/s x 1e-12 = m6/s.
GRI-Mech 3.0 values are entered as printed (cm, mol, cal/mol, k = A T^b exp(-Ea/RT)) and converted with
gri() to the per-molecule form k = A_SI (T/300)^b exp(-C_K/T).
Rows are written once; the core file keeps the rows whose species all belong to the CORE species set.
"""
import csv, math, os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
XCH4 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
XCO2 = 1.0 - XCH4
NA = 6.02214076e23
RCAL = 1.987204        # cal/(mol K)
KB = 1.380649e-23
EV = 11604.518         # K per eV
NREF = 2.446e25        # m-3, 1 atm and 300 K, density used to fold fall-off rows (same as the air mechanism)
TFIT = np.linspace(300.0, 500.0, 41)

rows = []


def add(typ, rxn, A=None, order=2, b=0.0, C=0.0, tv="Tg", third="", eloss="", lx="", br="1", src="", st="V", notes=""):
    """A in source cm-units (cm3/s, cm6/s) or s-1 unless order=0 (already SI)."""
    if A is None:
        Asi = ""
    else:
        Asi = A * {0: 1.0, 1: 1.0, 2: 1e-6, 3: 1e-12}[order]
    rows.append(dict(type=typ, reaction=rxn, A_SI="" if A is None else "%.4e" % Asi,
                     b="" if A is None else "%.4g" % b, C_K="" if A is None else "%.6g" % C,
                     temperature_variable=tv, third_body=third, energy_loss_eV=eloss,
                     lxcat_process=lx, branching=br, source=src, status=st, notes=notes))


# ------------------------------------------------------------------ GRI-Mech helpers
def gri(A, b, Ea, order=2):
    """GRI A [cm^(3(n-1)) mol^(1-n) s-1], T^b, Ea [cal/mol] -> (A in cm-molecule units at (T/300)^b, b, C_K)."""
    Am = A * 300.0 ** b / NA ** (order - 1)
    return Am, b, Ea / RCAL


def fit_abc(T, k):
    """Least-squares fit of ln k = ln A + b ln(T/300) - C/T over T; returns A, b, C, max relative deviation."""
    M = np.vstack([np.ones_like(T), np.log(T / 300.0), -1.0 / T]).T
    sol, *_ = np.linalg.lstsq(M, np.log(k), rcond=None)
    A, b, C = math.exp(sol[0]), sol[1], sol[2]
    kf = A * (T / 300.0) ** b * np.exp(-C / T)
    return A, b, C, float(np.max(np.abs(kf / k - 1.0)))


def eff_mix(eff):
    """Collider efficiency of the CH4/CO2 feed; species missing from the GRI list count 1."""
    return XCH4 * eff.get("CH4", 1.0) + XCO2 * eff.get("CO2", 1.0)


def troe_gri(T, hi, lo, troe, eff, nr=2):
    """GRI fall-off rate at density NREF per molecule in SI (s-1 for nr = 1, m3/s for nr = 2)."""
    Ah, bh, Eh = hi
    Al, bl, El = lo
    kinf = Ah * T ** bh * np.exp(-Eh / (RCAL * T))          # cm3/mol/s
    k0 = Al * T ** bl * np.exp(-El / (RCAL * T))            # cm6/mol2/s
    M = eff_mix(eff) * NREF * 1e-6 / NA                     # mol/cm3
    Pr = k0 * M / kinf
    if troe is None:
        F = 1.0
    else:
        a, T3, T1 = troe[0], troe[1], troe[2]
        Fc = (1 - a) * np.exp(-T / T3) + a * np.exp(-T / T1)
        if len(troe) > 3:
            Fc = Fc + np.exp(-troe[3] / T)
        c = -0.4 - 0.67 * np.log10(Fc)
        n = 0.75 - 1.27 * np.log10(Fc)
        f1 = (np.log10(Pr) + c) / (n - 0.14 * (np.log10(Pr) + c))
        F = 10 ** (np.log10(Fc) / (1 + f1 ** 2))
    k = kinf * Pr / (1 + Pr) * F                            # cm3/mol/s or s-1
    return k * (1e-6 / NA) ** (nr - 1)


def falloff(rxn, hi, lo, troe, eff, src, eq, nr=2):
    k = troe_gri(TFIT, hi, lo, troe, eff, nr)
    A, b, C, dev = fit_abc(TFIT, k)
    effs = " ".join("%s/%g" % kv for kv in eff.items())
    add("neutral", rxn, A, order=0, b=b, C=C, third="M folded in", src=src + "; effective fit made here",
        notes="FALLOFF folded in at N = 2.446e25 m-3 with collider efficiency %.3g (xCH4 = %.2f), fit 300-500 K, max dev %.1f%%. "
              "GRI: %s; kinf A=%g b=%g Ea=%g cal/mol; LOW A=%g b=%g Ea=%g; TROE %s; efficiencies %s."
              % (eff_mix(eff), XCH4, 100 * dev, eq, hi[0], hi[1], hi[2], lo[0], lo[1], lo[2], troe, effs))


def iupac_falloff(rxn, k0, n0, kinf, ninf, Fc, src, notes=""):
    """IUPAC form k = k0 M/(1+k0 M/kinf) Fc^(1/(1+(log10(k0M/kinf)/N)^2)), N = 0.75-1.27 log10 Fc. cm units."""
    T = TFIT
    M = NREF * 1e-6
    k0T = k0 * (T / 300.0) ** n0 * M
    kiT = kinf * (T / 300.0) ** ninf
    N = 0.75 - 1.27 * math.log10(Fc)
    k = k0T / (1 + k0T / kiT) * Fc ** (1 / (1 + (np.log10(k0T / kiT) / N) ** 2))
    A, b, C, dev = fit_abc(T, k * 1e-6)
    add("neutral", rxn, A, order=0, b=b, C=C, third="M folded in", src=src + "; effective fit made here",
        notes="FALLOFF folded in at N = 2.446e25 m-3, fit 300-500 K, max dev %.1f%%. IUPAC: k0 = %g (T/300)^%g [N2] cm6/s, kinf = %g (T/300)^%g cm3/s, Fc = %g. %s"
              % (100 * dev, k0, n0, kinf, ninf, Fc, notes))


# ------------------------------------------------------------------ GRI thermochemistry (thermo30.dat, NASA 7-coefficient)
THERMO_TXT = """O                 L 1/90O   1               G   200.000  3500.000  1000.000    1
 2.56942078E+00-8.59741137E-05 4.19484589E-08-1.00177799E-11 1.22833691E-15    2
 2.92175791E+04 4.78433864E+00 3.16826710E+00-3.27931884E-03 6.64306396E-06    3
-6.12806624E-09 2.11265971E-12 2.91222592E+04 2.05193346E+00                   4
O2                TPIS89O   2               G   200.000  3500.000  1000.000    1
 3.28253784E+00 1.48308754E-03-7.57966669E-07 2.09470555E-10-2.16717794E-14    2
-1.08845772E+03 5.45323129E+00 3.78245636E+00-2.99673416E-03 9.84730201E-06    3
-9.68129509E-09 3.24372837E-12-1.06394356E+03 3.65767573E+00                   4
H                 L 7/88H   1               G   200.000  3500.000  1000.000    1
 2.50000001E+00-2.30842973E-11 1.61561948E-14-4.73515235E-18 4.98197357E-22    2
 2.54736599E+04-4.46682914E-01 2.50000000E+00 7.05332819E-13-1.99591964E-15    3
 2.30081632E-18-9.27732332E-22 2.54736599E+04-4.46682853E-01                   4
H2                TPIS78H   2               G   200.000  3500.000  1000.000    1
 3.33727920E+00-4.94024731E-05 4.99456778E-07-1.79566394E-10 2.00255376E-14    2
-9.50158922E+02-3.20502331E+00 2.34433112E+00 7.98052075E-03-1.94781510E-05    3
 2.01572094E-08-7.37611761E-12-9.17935173E+02 6.83010238E-01                   4
OH                RUS 78O   1H   1          G   200.000  3500.000  1000.000    1
 3.09288767E+00 5.48429716E-04 1.26505228E-07-8.79461556E-11 1.17412376E-14    2
 3.85865700E+03 4.47669610E+00 3.99201543E+00-2.40131752E-03 4.61793841E-06    3
-3.88113333E-09 1.36411470E-12 3.61508056E+03-1.03925458E-01                   4
H2O               L 8/89H   2O   1          G   200.000  3500.000  1000.000    1
 3.03399249E+00 2.17691804E-03-1.64072518E-07-9.70419870E-11 1.68200992E-14    2
-3.00042971E+04 4.96677010E+00 4.19864056E+00-2.03643410E-03 6.52040211E-06    3
-5.48797062E-09 1.77197817E-12-3.02937267E+04-8.49032208E-01                   4
HO2               L 5/89H   1O   2          G   200.000  3500.000  1000.000    1
 4.01721090E+00 2.23982013E-03-6.33658150E-07 1.14246370E-10-1.07908535E-14    2
 1.11856713E+02 3.78510215E+00 4.30179801E+00-4.74912051E-03 2.11582891E-05    3
-2.42763894E-08 9.29225124E-12 2.94808040E+02 3.71666245E+00                   4
H2O2              L 7/88H   2O   2          G   200.000  3500.000  1000.000    1
 4.16500285E+00 4.90831694E-03-1.90139225E-06 3.71185986E-10-2.87908305E-14    2
-1.78617877E+04 2.91615662E+00 4.27611269E+00-5.42822417E-04 1.67335701E-05    3
-2.15770813E-08 8.62454363E-12-1.77025821E+04 3.43505074E+00                   4
C                 L11/88C   1               G   200.000  3500.000  1000.000    1
 2.49266888E+00 4.79889284E-05-7.24335020E-08 3.74291029E-11-4.87277893E-15    2
 8.54512953E+04 4.80150373E+00 2.55423955E+00-3.21537724E-04 7.33792245E-07    3
-7.32234889E-10 2.66521446E-13 8.54438832E+04 4.53130848E+00                   4
CH                TPIS79C   1H   1          G   200.000  3500.000  1000.000    1
 2.87846473E+00 9.70913681E-04 1.44445655E-07-1.30687849E-10 1.76079383E-14    2
 7.10124364E+04 5.48497999E+00 3.48981665E+00 3.23835541E-04-1.68899065E-06    3
 3.16217327E-09-1.40609067E-12 7.07972934E+04 2.08401108E+00                   4
CH2               L S/93C   1H   2          G   200.000  3500.000  1000.000    1
 2.87410113E+00 3.65639292E-03-1.40894597E-06 2.60179549E-10-1.87727567E-14    2
 4.62636040E+04 6.17119324E+00 3.76267867E+00 9.68872143E-04 2.79489841E-06    3
-3.85091153E-09 1.68741719E-12 4.60040401E+04 1.56253185E+00                   4
CH3               L11/89C   1H   3          G   200.000  3500.000  1000.000    1
 2.28571772E+00 7.23990037E-03-2.98714348E-06 5.95684644E-10-4.67154394E-14    2
 1.67755843E+04 8.48007179E+00 3.67359040E+00 2.01095175E-03 5.73021856E-06    3
-6.87117425E-09 2.54385734E-12 1.64449988E+04 1.60456433E+00                   4
CH4               L 8/88C   1H   4          G   200.000  3500.000  1000.000    1
 7.48514950E-02 1.33909467E-02-5.73285809E-06 1.22292535E-09-1.01815230E-13    2
-9.46834459E+03 1.84373180E+01 5.14987613E+00-1.36709788E-02 4.91800599E-05    3
-4.84743026E-08 1.66693956E-11-1.02466476E+04-4.64130376E+00                   4
CO                TPIS79C   1O   1          G   200.000  3500.000  1000.000    1
 2.71518561E+00 2.06252743E-03-9.98825771E-07 2.30053008E-10-2.03647716E-14    2
-1.41518724E+04 7.81868772E+00 3.57953347E+00-6.10353680E-04 1.01681433E-06    3
 9.07005884E-10-9.04424499E-13-1.43440860E+04 3.50840928E+00                   4
CO2               L 7/88C   1O   2          G   200.000  3500.000  1000.000    1
 3.85746029E+00 4.41437026E-03-2.21481404E-06 5.23490188E-10-4.72084164E-14    2
-4.87591660E+04 2.27163806E+00 2.35677352E+00 8.98459677E-03-7.12356269E-06    3
 2.45919022E-09-1.43699548E-13-4.83719697E+04 9.90105222E+00                   4
HCO               L12/89H   1C   1O   1     G   200.000  3500.000  1000.000    1
 2.77217438E+00 4.95695526E-03-2.48445613E-06 5.89161778E-10-5.33508711E-14    2
 4.01191815E+03 9.79834492E+00 4.22118584E+00-3.24392532E-03 1.37799446E-05    3
-1.33144093E-08 4.33768865E-12 3.83956496E+03 3.39437243E+00                   4
CH2O              L 8/88H   2C   1O   1     G   200.000  3500.000  1000.000    1
 1.76069008E+00 9.20000082E-03-4.42258813E-06 1.00641212E-09-8.83855640E-14    2
-1.39958323E+04 1.36563230E+01 4.79372315E+00-9.90833369E-03 3.73220008E-05    3
-3.79285261E-08 1.31772652E-11-1.43089567E+04 6.02812900E-01                   4
CH2OH             GUNL93C   1H   3O   1     G   200.000  3500.000  1000.000    1
 3.69266569E+00 8.64576797E-03-3.75101120E-06 7.87234636E-10-6.48554201E-14    2
-3.24250627E+03 5.81043215E+00 3.86388918E+00 5.59672304E-03 5.93271791E-06    3
-1.04532012E-08 4.36967278E-12-3.19391367E+03 5.47302243E+00                   4
CH3O              121686C   1H   3O   1     G   300.00   3000.00   1000.000    1
 0.03770799E+02 0.07871497E-01-0.02656384E-04 0.03944431E-08-0.02112616E-12    2
 0.12783252E+03 0.02929575E+02 0.02106204E+02 0.07216595E-01 0.05338472E-04    3
-0.07377636E-07 0.02075610E-10 0.09786011E+04 0.13152177E+02                   4
CH3OH             L 8/88C   1H   4O   1     G   200.000  3500.000  1000.000    1
 1.78970791E+00 1.40938292E-02-6.36500835E-06 1.38171085E-09-1.17060220E-13    2
-2.53748747E+04 1.45023623E+01 5.71539582E+00-1.52309129E-02 6.52441155E-05    3
-7.10806889E-08 2.61352698E-11-2.56427656E+04-1.50409823E+00                   4
C2H               L 1/91C   2H   1          G   200.000  3500.000  1000.000    1
 3.16780652E+00 4.75221902E-03-1.83787077E-06 3.04190252E-10-1.77232770E-14    2
 6.71210650E+04 6.63589475E+00 2.88965733E+00 1.34099611E-02-2.84769501E-05    3
 2.94791045E-08-1.09331511E-11 6.68393932E+04 6.22296438E+00                   4
C2H2              L 1/91C   2H   2          G   200.000  3500.000  1000.000    1
 4.14756964E+00 5.96166664E-03-2.37294852E-06 4.67412171E-10-3.61235213E-14    2
 2.59359992E+04-1.23028121E+00 8.08681094E-01 2.33615629E-02-3.55171815E-05    3
 2.80152437E-08-8.50072974E-12 2.64289807E+04 1.39397051E+01                   4
C2H3              L 2/92C   2H   3          G   200.000  3500.000  1000.000    1
 3.01672400E+00 1.03302292E-02-4.68082349E-06 1.01763288E-09-8.62607041E-14    2
 3.46128739E+04 7.78732378E+00 3.21246645E+00 1.51479162E-03 2.59209412E-05    3
-3.57657847E-08 1.47150873E-11 3.48598468E+04 8.51054025E+00                   4
C2H4              L 1/91C   2H   4          G   200.000  3500.000  1000.000    1
 2.03611116E+00 1.46454151E-02-6.71077915E-06 1.47222923E-09-1.25706061E-13    2
 4.93988614E+03 1.03053693E+01 3.95920148E+00-7.57052247E-03 5.70990292E-05    3
-6.91588753E-08 2.69884373E-11 5.08977593E+03 4.09733096E+00                   4
C2H5              L12/92C   2H   5          G   200.000  3500.000  1000.000    1
 1.95465642E+00 1.73972722E-02-7.98206668E-06 1.75217689E-09-1.49641576E-13    2
 1.28575200E+04 1.34624343E+01 4.30646568E+00-4.18658892E-03 4.97142807E-05    3
-5.99126606E-08 2.30509004E-11 1.28416265E+04 4.70720924E+00                   4
C2H6              L 8/88C   2H   6          G   200.000  3500.000  1000.000    1
 1.07188150E+00 2.16852677E-02-1.00256067E-05 2.21412001E-09-1.90002890E-13    2
-1.14263932E+04 1.51156107E+01 4.29142492E+00-5.50154270E-03 5.99438288E-05    3
-7.08466285E-08 2.68685771E-11-1.15222055E+04 2.66682316E+00                   4
C3H8              L 4/85C   3H   8          G   300.000  5000.000  1000.000    1
 0.75341368E+01 0.18872239E-01-0.62718491E-05 0.91475649E-09-0.47838069E-13    2
-0.16467516E+05-0.17892349E+02 0.93355381E+00 0.26424579E-01 0.61059727E-05    3
-0.21977499E-07 0.95149253E-11-0.13958520E+05 0.19201691E+02                   4
C3H7              L 9/84C   3H   7          G   300.000  5000.000  1000.000    1
 0.77026987E+01 0.16044203E-01-0.52833220E-05 0.76298590E-09-0.39392284E-13    2
 0.82984336E+04-0.15480180E+02 0.10515518E+01 0.25991980E-01 0.23800540E-05    3
-0.19609569E-07 0.93732470E-11 0.10631863E+05 0.21122559E+02                   4"""


def _thermo():
    L = THERMO_TXT.strip("\n").split("\n")
    out = {}
    for i in range(0, len(L), 4):
        name = L[i].split()[0]
        tmid = float(L[i][65:75])
        nums = "".join(x[:75] for x in L[i + 1:i + 4])
        c = [float(nums[15 * j:15 * j + 15]) for j in range(14)]
        out[name] = (tmid, c[:7], c[7:])
    return out


TH = _thermo()


def g_rt(sp, T):
    """G/RT of species sp at temperature T (standard state 1 bar)."""
    tmid, hi, lo = TH["HCO" if sp == "CHO" else sp]
    a = lo if T < tmid else hi
    h = a[0] + a[1] * T / 2 + a[2] * T ** 2 / 3 + a[3] * T ** 3 / 4 + a[4] * T ** 4 / 5 + a[5] / T
    s = a[0] * math.log(T) + a[1] * T + a[2] * T ** 2 / 2 + a[3] * T ** 3 / 3 + a[4] * T ** 4 / 4 + a[6]
    return h - s


def reverse_gri(rxn_rev, fwd_reac, fwd_prod, kf_si, fwd_order, src, eq, third="", A_note=""):
    """Reverse rate from k_f / K_c, K_c from GRI thermochemistry; kf_si(T) returns forward k in SI per molecule.
    Reverse k in SI per molecule; order of the reverse reaction = len(fwd_prod) (+1 if third-body)."""
    ks = []
    for T in TFIT:
        dG = sum(g_rt(s, T) for s in fwd_prod) - sum(g_rt(s, T) for s in fwd_reac)
        Kp = math.exp(-dG)
        dn = len(fwd_prod) - len(fwd_reac)
        c0 = 1e5 / (KB * T)                                  # m-3, standard concentration at 1 bar
        Kc = Kp * c0 ** dn                                   # (m-3)^dn per molecule
        ks.append(kf_si(T) / Kc)
    ks = np.array(ks)
    A, b, C, dev = fit_abc(TFIT, ks)
    add("three_body" if third else "neutral", rxn_rev, A, order=0, b=b, C=C, third=third,
        src=src + "; reverse from GRI-Mech 3.0 thermochemistry (thermo30.dat), fit made here",
        notes="REVERSE of GRI %s via K_c from NASA polynomials, fit 300-500 K, max dev %.1f%%. %s" % (eq, 100 * dev, A_note))


def kgri(A, b, Ea, order=2):
    """forward GRI rate as a function of T in SI per molecule."""
    return lambda T: A * T ** b * math.exp(-Ea / (RCAL * T)) / NA ** (order - 1) * 1e-6 ** (order - 1)

# ================================================================== source strings
SB = "Community database, LXCat, Song-Bouwman CH4 set (Bouwman et al. 2021 PSST 30 075012, doi:10.1088/1361-6595/ac0b2b; Song et al. 2015 JPCRD 44 023101, doi:10.1063/1.4918630)"
ISTC = "IST-Lisbon database, LXCat, CO2 set (Grofulovic et al. 2016 J. Phys. D 49 395207; Liu et al. 2025 PSST 34 035003)"
ISTCO = "IST-Lisbon database, LXCat, CO set (Ogloblina et al. 2020 PSST 29 015002)"
ISTH = "IST-Lisbon database, LXCat, H2 set (Baghel, Marques and Alves 2026 PSST 35 085023)"
PHO = "Phelps database, LXCat, O2 set (as in air_Phelps.txt of the air model)"
HAY = "Hayashi database, LXCat, %s set"
MOR = "Morgan database, LXCat, %s set"
AE = "Aerts, Martens and Bogaerts 2012 J. Phys. Chem. C 116 23257 (doi:10.1021/jp307525t), Table %s reaction (%s), citing %s"
SN = "Snoeckx et al. 2013 J. Phys. Chem. C 117 4957 (doi:10.1021/jp311912b), SI Table %s, citing %s"
GR = "GRI-Mech 3.0 (Smith et al. 1999, combustion.berkeley.edu/gri-mech), %s"
IU1 = "Atkinson et al. 2004 ACP 4 1461 (doi:10.5194/acp-4-1461-2004), Table 1 reaction %s"
IU2 = "Atkinson et al. 2006 ACP 6 3625 (doi:10.5194/acp-6-3625-2006), summary table reaction %s"
UMS = "UMIST RATE22 (Millar et al. 2024 A&A 682 A109, doi:10.1051/0004-6361/202346908), id %s, method %s, valid %s K; primary %s"
NIST = "NIST Chemical Kinetics Database (kinetics.nist.gov), %s"

T_ = "electron_table"
EL = "electron_arrhenius_Te"
NN = "neutral"
IF = "ion_field"
TB = "three_body"
QQ = "quench"

# ================================================================== 1. electron impact, Boltzmann tables
# ---- CH4, Song-Bouwman set (products are given explicitly in the LXCat process names)
add(T_, "electron + CH4 -> electron + electron + CH4p", tv="Te", eloss="12.63", lx="E + CH4 -> E + E + CH4+, Ionization", src=SB, notes="Partial ionization cross section (Lindsay and Mangan).")
add(T_, "electron + CH4 -> electron + electron + CH3p + H", tv="Te", eloss="12.63", lx="E + CH4 -> E + E + H CH3+, Ionization", src=SB, notes="Dissociative ionization; LXCat lists threshold 12.63 eV.")
add(T_, "electron + CH4 -> electron + electron + CH2p + H2", tv="Te", eloss="16.2", lx="E + CH4 -> E + E + H2 CH2+, Ionization", src=SB)
add(T_, "electron + CH4 -> electron + electron + Hp + CH3", tv="Te", eloss="21.1", lx="E + CH4 -> E + E + CH3 H+, Ionization", src=SB, notes="Full set only (Hp).")
add(T_, "electron + CH4 -> electron + electron + Cp + H2 + H2", tv="Te", eloss="22.0", lx="E + CH4 -> E + E + H2 H2 C+, Ionization", src=SB, notes="Full set only (Cp).")
add(T_, "electron + CH4 -> electron + electron + CHp + H + H2", tv="Te", eloss="22.2", lx="E + CH4 -> E + E + H H2 CH+, Ionization", src=SB, notes="Full set only (CHp).")
add(T_, "electron + CH4 -> electron + electron + H2p + CH2", tv="Te", eloss="22.3", lx="E + CH4 -> E + E + CH2 H2+, Ionization", src=SB, notes="Full set only (H2p).")
add(T_, "electron + CH4 -> electron + CH3 + H", tv="Te", eloss="7.5", lx="E + CH4 -> E + CH3 H, Excitation", src=SB, notes="Neutral dissociation (Bouwman et al. 2021 analytical cross section).")
add(T_, "electron + CH4 -> electron + CH2 + H2", tv="Te", eloss="9.1", lx="E + CH4 -> E + CH2 H2, Excitation", src=SB,
    notes="PRODUCT MAPPING: CH2 spin state not given; assigned to ground-state triplet CH2 (GRI 'CH2'). Singlet CH2 would insert into CH4 faster (GRI CH2(S)+CH4).")
add(T_, "electron + CH4 -> electron + CH + H2 + H", tv="Te", eloss="15.5", lx="E + CH4 -> E + CH H2 H, Excitation", src=SB)
add(T_, "electron + CH4 -> electron + C + H2 + H2", tv="Te", eloss="15.5", lx="E + CH4 -> E + C H2 H2, Excitation", src=SB, notes="Full set only (C).")
add(T_, "electron + CH4 -> CH3 + Hm", tv="Te", lx="E + CH4 -> CH3 H-, Attachment", src=SB, notes="Dissociative attachment (Rawat et al. 2008). Full set only (Hm). The second channel 'E + CH4 -> H2 CH2-' was omitted because CH2- is not a species; it removes electrons at a similar small rate.")
add(T_, "electron + CH4 -> electron + CH4", tv="Te", eloss="0.162; 0.362", lx="E + CH4 -> E + CH4(v2); E + CH4 -> E + CH4(v1)", src=SB, notes="ENERGY LOSS ONLY, no species change. CH4(v) not tracked.")

# ---- CO2, IST-Lisbon set (dissociation separated from the 7 and 10.5 eV electronic losses)
add(T_, "electron + CO2 -> electron + electron + CO2p", tv="Te", eloss="13.8", lx="E + CO2 -> E + E + CO2(+,X), Ionization", src=ISTC, notes="Total ionization of Itikawa 2002; the set has no separate dissociative ionization, so CO+ and O+ from CO2 are not produced.")
add(T_, "electron + CO2 -> CO + Om", tv="Te", lx="E + CO2 -> CO(X) + O(-,X), Attachment", src=ISTC, notes="Dissociative attachment, threshold 3.9 eV.")
add(T_, "electron + CO2 -> electron + CO + O1D", tv="Te", eloss="7.0", lx="E + CO2 -> E + CO(X) + O(1D), Excitation", src=ISTC, notes="Dissociative part of the 7 eV loss (Polak and Slovetsky split, Grofulovic 2016 / Liu 2025).")
add(T_, "electron + CO2 -> electron + CO + O", tv="Te", eloss="10.5", lx="E + CO2 -> E + CO(a3P) + O(3P), Excitation", src=ISTC,
    notes="PRODUCT MAPPING: CO(a3Pi) is not a species and is assigned to CO; its 6 eV excess is not tracked as chemistry.")
add(T_, "electron + CO2 -> electron + CO2", tv="Te", eloss="7.0", lx="E + CO2 -> E + CO2(e1), Excitation", src=ISTC, notes="ENERGY LOSS ONLY. Non-dissociative part of the 7 eV electronic loss.")
add(T_, "electron + CO2 -> electron + CO2", tv="Te", eloss="0.083-2.5", lx="E + CO2 <-> E + CO2(v=010); (v=020); (v=100); (v=030+110); (v=001); (v=040+120+011); (X,v=200); (X,v=050+210+130+021+101); (X,v=300); (X,v=060+220+140); (X,v=0n0+n00)", src=ISTC,
    notes="ENERGY LOSS ONLY, lumped CO2 vibration (see notes.md section 5). Keep the (010)->(000) superelastic term in the Boltzmann solver, as the set requires at low E/N.")

# ---- O2, Phelps set (O2a and O2b are not species here)
add(T_, "electron + O2 -> electron + electron + O2p", tv="Te", eloss="12.06", lx="E + O2 -> E + E + O2+, Ionization", src=PHO)
add(T_, "electron + O2 -> Om + O", tv="Te", lx="E + O2 -> O-+O, Attachment", src=PHO, notes="2-body dissociative attachment.")
add(T_, "electron + O2 -> electron + O + O", tv="Te", eloss="6.0", lx="E + O2 -> E + O2(6.0eV), Excitation", src=PHO + "; channel as in the air mechanism (Kossyi eq. 13, Dias et al. 2023)", notes="Product assignment copied from chemistry/mechanism.csv R007, read this session.")
add(T_, "electron + O2 -> electron + O + O1D", tv="Te", eloss="8.4", lx="E + O2 -> E + O2(8.4eV), Excitation", src=PHO + "; channel as in the air mechanism (Kossyi eq. 14)", notes="Product assignment copied from chemistry/mechanism.csv R008.")
add(T_, "electron + O2 -> electron + O2", tv="Te", eloss="0.02-0.75; 0.977; 1.627; 4.5; 9.97", lx="E + O2 -> E + O2(rot); O2(v1)...O2(v4); O2(a1); O2(b1); O2(4.5eV); O2(9.97eV)", src=PHO,
    notes="ENERGY LOSS ONLY. O2(a), O2(b) and Herzberg states are not species; the 9.97 eV O(1S) channel of the air mechanism (R009-R010) is treated as loss only because its branching was not re-read this session.")

# ---- CO, IST-Lisbon set
add(T_, "electron + CO -> electron + electron + COp", tv="Te", eloss="14.01", lx="E + CO -> E + E + CO(+,X), Ionization", src=ISTCO, notes="Full set only (COp).")
add(T_, "electron + CO -> C + Om", tv="Te", lx="E + CO -> C(X) + O(-,gnd), Attachment", src=ISTCO, notes="Threshold 9.2 eV. Full set only (C).")
add(T_, "electron + CO -> electron + C + O", tv="Te", eloss="11.1", lx="E + CO -> E + C(X) + O(3P), Excitation", src=ISTCO, notes="Cosby 1993 dissociation. Full set only (C).")
add(T_, "electron + CO -> electron + CO", tv="Te", eloss="0.266-11.524", lx="E + CO <-> E + CO(v=0-v=1)...(v=0-v=10); CO(a3P); CO(a'3Su+); CO(A1P); CO(b3Su+); CO(B1Su+); CO(C1Su+); CO(E1P)", src=ISTCO,
    notes="ENERGY LOSS ONLY. Electronic states of CO are not species.")

# ---- H2, IST-Lisbon set
add(T_, "electron + H2 -> electron + H + H", tv="Te", eloss="5.9", lx="E + H2 -> E + H2(b3Su), Excitation", src=ISTH, notes="PRODUCT MAPPING: b3Sigma_u+ is repulsive and dissociates to 2 H(1s).")
for thr, lab in (("14.68", "E + H2 -> E + H(1s)+H(2p)"), ("14.68", "E + H2 -> E + H(1s)+H(2s)"), ("16.57", "E + H2 -> E + H(1s)+H(3)"), ("17.22", "E + H2 -> E + H(1s)+H(4)"), ("17.53", "E + H2 -> E + H(1s)+H(5)")):
    add(T_, "electron + H2 -> electron + H + H", tv="Te", eloss=thr, lx=lab + ", Excitation", src=ISTH, notes="Dissociative excitation; excited H assigned to H(1s).")
add(T_, "electron + H2 -> electron + electron + H2p", tv="Te", eloss="15.4", lx="E + H2 -> E + E + H2+, Ionization", src=ISTH, notes="Full set only (H2p).")
add(T_, "electron + H2 -> electron + electron + Hp + H", tv="Te", eloss="18", lx="E + H2 -> E + E + H + H+, Ionization", src=ISTH, notes="Full set only (Hp).")
add(T_, "electron + H2 -> electron + H2", tv="Te", eloss="0.516-14.6", lx="E + H2 -> E + H2(v=0-v=1..3); H2(B1Su); H2(a3Sg); H2(c3Pu); H2(C1Pu); H2(E1Sg,F1Sg); H2(e3Su); H2(B'1Su); H2(D1Pu); H2(B''1Su); H2(D'1Pu)", src=ISTH,
    notes="ENERGY LOSS ONLY. Triplet states a3Sg and c3Pu cascade partly into b3Su and would add H atoms; not counted (no source read for the fraction).")

# ---- C2 hydrocarbons, Hayashi sets (no neutral-dissociation channels in these sets)
add(T_, "electron + C2H6 -> electron + electron + C2H6p", tv="Te", eloss="12.7", lx="E + C2H6 -> E + E + C2H6+, Ionization", src=HAY % "C2H6", notes="Total ionization. Full set only (C2H6p).")
add(T_, "electron + C2H4 -> electron + electron + C2H4p", tv="Te", eloss="10.507", lx="E + C2H4 -> E + E + C2H4+, Ionization", src=HAY % "C2H4")
add(T_, "electron + C2H2 -> electron + electron + C2H2p", tv="Te", eloss="11.43", lx="E + C2H2 -> E + E + C2H2+, Ionization", src=HAY % "C2H2")
add(T_, "electron + C2H6 -> electron + C2H6", tv="Te", eloss="0.16; 0.371; 7.53; 10.12", lx="E + C2H6 -> E + C2H6(V24); C2H6(v13); C2H6*(7.53eV); C2H6*(10.12eV)", src=HAY % "C2H6",
    notes="ENERGY LOSS ONLY. Hayashi gives no product channels; Snoeckx et al. 2013 used Janev and Reiter 2004 dissociation channels, which were not read (notes.md).")
add(T_, "electron + C2H4 -> electron + C2H4", tv="Te", eloss="0.11; 0.36; 3.8; 5; 7", lx="E + C2H4 -> E + C2H4(V1); C2H4(V2); C2H4*(3.8eV); C2H4*(5eV); C2H4*(7eV)", src=HAY % "C2H4", notes="ENERGY LOSS ONLY.")
add(T_, "electron + C2H2 -> electron + C2H2", tv="Te", eloss="0.09; 0.255; 0.407; 1.911; 5.089; 7.902", lx="E + C2H2 -> E + C2H2(v5); C2H2(V2); C2H2(V31); C2H2*(1.911ev); C2H2*(5.089eV); C2H2*(7.902eV)", src=HAY % "C2H2", notes="ENERGY LOSS ONLY.")

# ---- CHx radicals, Morgan sets (ionization only; trace targets, keep out of the EEDF)
for tgt, prod, thr in (("CH3", "CH3p", "10"), ("CH3", "CH2p + H", "15"), ("CH2", "CH2p", "11"), ("CH2", "CHp + H", "16"), ("CH", "CHp", "11"), ("CH", "Cp + H", "16")):
    ion = prod.split()[0]
    add(T_, "electron + %s -> electron + electron + %s" % (tgt, prod), tv="Te", eloss=thr, lx="E + %s -> E + E + %s+, Ionization" % (tgt, ion[:-1]), src=MOR % tgt,
        notes="Trace target: compute the rate from the EEDF but leave it out of the EEDF. Neutral fragment H added for balance (LXCat label gives the ion only)." if "+" in prod else "Trace target: leave out of the EEDF.")


# ================================================================== bookkeeping for precedence
def side(s):
    return [x for x in s.split(" + ") if x != "M"]


def key(rxn):
    l, r = rxn.split(" -> ")
    return (tuple(sorted(side(l))), tuple(sorted(side(r))))


def has(rxn, skip_gri=False):
    """True if a non-table row with the same reactants and products exists (GRI DUPLICATE pairs are allowed with skip_gri)."""
    k = key(rxn)
    return any(key(r["reaction"]) == k for r in rows
               if r["type"] != T_ and not (skip_gri and r["source"].startswith("GRI-Mech")))


SKIPPED = []   # (reaction, source skipped, reason) -> printed for notes.md

# ================================================================== 2. UMIST RATE22 ion chemistry (verbatim rows, species renamed)
# (id, type, reactants, products, alpha, beta, gamma, valid range K, accuracy, DOI, reference)
UMIST = [
    ('57', 'AD', ['C', 'Om'], ['CO', 'electron'], 5.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('58', 'AD', ['C', 'OHm'], ['CHO', 'electron'], 5.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('60', 'AD', ['CH2', 'Om'], ['CH2O', 'electron'], 5.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('62', 'AD', ['CH3', 'OHm'], ['CH3OH', 'electron'], 1.00e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('63', 'AD', ['CH', 'Om'], ['CHO', 'electron'], 5.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('65', 'AD', ['CH', 'OHm'], ['CH2O', 'electron'], 5.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('68', 'AD', ['Hm', 'C2H'], ['C2H2', 'electron'], 1.00e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('69', 'AD', ['Hm', 'C'], ['CH', 'electron'], 1.00e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('70', 'AD', ['Hm', 'CH3'], ['CH4', 'electron'], 1.00e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('71', 'AD', ['Hm', 'CH'], ['CH2', 'electron'], 1.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('73', 'AD', ['Hm', 'CO'], ['CHO', 'electron'], 2.00e-11, 0.00, 0.0, '10-41000', 'M', '10.1088/0004-637X/720/1/173', 'Martinez O et al, ApJ, 720, 173 (2010)'),
    ('74', 'AD', ['Hm', 'H'], ['H2', 'electron'], 4.82e-09, 0.02, 4.3, '10-100', 'M', '10.1103/PhysRevA.82.042708', '06_4031D.notes'),
    ('75', 'AD', ['Hm', 'CHO'], ['CH2O', 'electron'], 1.00e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('79', 'AD', ['Hm', 'O'], ['OH', 'electron'], 1.00e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('80', 'AD', ['Hm', 'OH'], ['H2O', 'electron'], 1.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('82', 'AD', ['H2', 'Om'], ['H2O', 'electron'], 7.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1016/0092-640X(73)90017-X', 'Ferguson E E, Atom Data & Nucl Data Tab, 12, 159 (1973)'),
    ('111', 'AD', ['H', 'Om'], ['OH', 'electron'], 5.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('112', 'AD', ['H', 'OHm'], ['H2O', 'electron'], 1.40e-09, 0.00, 0.0, '10-41000', 'L', '10.1016/0092-640X(73)90017-X', 'Ferguson E E, Atom Data & Nucl Data Tab, 12, 159 (1973)'),
    ('130', 'AD', ['Om', 'CO'], ['CO2', 'electron'], 6.50e-10, 0.00, 0.0, '10-41000', 'L', '10.1016/0092-640X(73)90017-X', 'Ferguson E E, Atom Data & Nucl Data Tab, 12, 159 (1973)'),
    ('132', 'AD', ['Om', 'O'], ['O2', 'electron'], 1.90e-10, 0.00, 0.0, '10-41000', 'L', '10.1016/0092-640X(73)90017-X', 'Ferguson E E, Atom Data & Nucl Data Tab, 12, 159 (1973)'),
    ('158', 'CE', ['Cp', 'C2H4'], ['C2H4p', 'C'], 1.70e-11, 0.00, 0.0, '10-41000', 'M', '10.1086/161046', ''),
    ('159', 'CE', ['Cp', 'C2H5'], ['C2H5p', 'C'], 5.00e-10, 0.00, 0.0, '10-41000', 'L', 'http', '//articles.adsabs.harvard.edu/pdf/1991A%26AS...87..585M'),
    ('171', 'CE', ['Cp', 'CH2'], ['CH2p', 'C'], 5.20e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('181', 'CE', ['Cp', 'CH'], ['CHp', 'C'], 3.80e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('223', 'CE', ['C2H2p', 'C2H3'], ['C2H3p', 'C2H2'], 3.30e-10, -0.50, 0.0, '10-300', 'L', '10.1086/191314', 'Herbst & Leung, ApJS, 69, 271 (1989)'),
    ('224', 'CE', ['C2H2p', 'C2H4'], ['C2H4p', 'C2H2'], 4.14e-10, 0.00, 0.0, '10-41000', 'L', '10.1063/1.555940', 'Anicich, VG, JPCRD, 22, 1469 (1993)'),
    ('237', 'CE', ['C2H2', 'CO2p'], ['CO2', 'C2H2p'], 7.30e-10, 0.00, 0.0, '10-41000', 'M', '10.1039/f29807601084', ''),
    ('241', 'CE', ['C2H3', 'C2H4p'], ['C2H4', 'C2H3p'], 5.00e-10, -0.50, 0.0, '10-41000', 'L', '', ''),
    ('248', 'CE', ['C2H4', 'CO2p'], ['CO2', 'C2H4p'], 1.50e-10, 0.00, 0.0, '10-41000', 'M', '10.1039/f29807601084', ''),
    ('250', 'CE', ['C2H4', 'O2p'], ['C2H4p', 'O2'], 6.80e-10, 0.00, 0.0, '10-41000', 'M', '10.1016/0168-1176(86)87041-0', ''),
    ('256', 'CE', ['C', 'COp'], ['CO', 'Cp'], 1.10e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('258', 'CE', ['C', 'O2p'], ['O2', 'Cp'], 5.20e-11, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('271', 'CE', ['CH2', 'COp'], ['CO', 'CH2p'], 4.30e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('277', 'CE', ['CH2', 'O2p'], ['O2', 'CH2p'], 4.30e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('279', 'CE', ['CH3p', 'C2H3'], ['C2H3p', 'CH3'], 3.00e-10, -0.50, 0.0, '10-300', 'L', '10.1086/191314', 'Herbst & Leung, ApJS, 69, 271 (1989)'),
    ('287', 'CE', ['CH4p', 'C2H2'], ['C2H2p', 'CH4'], 1.13e-09, 0.00, 0.0, '10-41000', 'M', '10.1021/j100534a002', ''),
    ('288', 'CE', ['CH4p', 'C2H4'], ['C2H4p', 'CH4'], 1.38e-09, 0.00, 0.0, '10-41000', 'M', '10.1021/j100534a002', ''),
    ('293', 'CE', ['CH4p', 'O2'], ['O2p', 'CH4'], 3.90e-10, 0.00, 0.0, '10-41000', 'M', '10.1063/1.555940', 'Anicich, VG, JPCRD, 22, 1469 (1993)'),
    ('295', 'CE', ['CH4', 'COp'], ['CO', 'CH4p'], 7.93e-10, 0.00, 0.0, '10-41000', 'M', '10.1016/0020-7381(78)80059-X', ''),
    ('296', 'CE', ['CH4', 'CO2p'], ['CO2', 'CH4p'], 5.50e-10, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(82)83164-3', ''),
    ('299', 'CE', ['CH', 'COp'], ['CO', 'CHp'], 3.20e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('306', 'CE', ['CH', 'O2p'], ['O2', 'CHp'], 3.10e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('317', 'CE', ['COp', 'CO2'], ['CO2p', 'CO'], 1.00e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0020-7381(78)80059-X', ''),
    ('322', 'CE', ['COp', 'O2'], ['O2p', 'CO'], 1.20e-10, 0.00, 0.0, '10-41000', 'M', '10.1016/0020-7381(78)80059-X', ''),
    ('334', 'CE', ['Hp', 'C2H2'], ['C2H2p', 'H'], 5.40e-10, 0.00, 0.0, '10-41000', 'L', '10.1016/0168-1176(92)80108-D', ''),
    ('335', 'CE', ['Hp', 'C2H3'], ['C2H3p', 'H'], 2.00e-09, -0.50, 0.0, '10-41000', 'L', '10.1086/190982', 'Leung et al, ApJS, 56, 231 (1984)'),
    ('336', 'CE', ['Hp', 'C2H4'], ['C2H4p', 'H'], 1.00e-09, 0.00, 0.0, '10-300', 'M', '10.1093/mnras/266.1.31', 'Smith et al, MNRAS, 266, 31 (1994)'),
    ('337', 'CE', ['Hp', 'C2H5'], ['C2H3p', 'H2', 'H'], 3.06e-09, 0.00, 0.0, '10-41000', 'L', '10.1016/0168-1176(92)80108-D', ''),
    ('369', 'CE', ['Hp', 'CH2'], ['CH2p', 'H'], 1.40e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('372', 'CE', ['Hp', 'CH3'], ['CH3p', 'H'], 3.40e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('381', 'CE', ['Hp', 'CH4'], ['CH4p', 'H'], 1.50e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0032-0633(75)90141-5', ''),
    ('382', 'CE', ['Hp', 'CH'], ['CHp', 'H'], 1.90e-09, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('416', 'CE', ['Hp', 'O2'], ['O2p', 'H'], 2.00e-09, 0.00, 0.0, '10-300', 'M', '10.1016/0168-1176(92)80108-D', ''),
    ('448', 'CE', ['H2p', 'C2H2'], ['C2H2p', 'H2'], 4.82e-09, 0.00, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('449', 'CE', ['H2p', 'C2H4'], ['C2H4p', 'H2'], 2.21e-09, 0.00, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('451', 'CE', ['H2p', 'CH2'], ['CH2p', 'H2'], 1.00e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('453', 'CE', ['H2p', 'CH4'], ['CH4p', 'H2'], 1.40e-09, 0.00, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('454', 'CE', ['H2p', 'CH'], ['CHp', 'H2'], 7.10e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('456', 'CE', ['H2p', 'CO'], ['COp', 'H2'], 6.44e-10, 0.00, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('466', 'CE', ['H2p', 'O2'], ['O2p', 'H2'], 8.00e-10, 0.00, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('499', 'CE', ['H', 'COp'], ['CO', 'Hp'], 7.50e-10, 0.00, 0.0, '10-41000', 'M', '10.1103/PhysRevLett.52.2084', ''),
    ('500', 'CE', ['H', 'H2p'], ['H2', 'Hp'], 6.40e-10, 0.00, 0.0, '10-41000', 'M', '10.1063/1.437823', ''),
    ('678', 'CE', ['Om', 'O2'], ['O2m', 'O'], 7.30e-10, 0.00, 890.0, '200-700', 'M', '10.1021/jp710539s', '06_8044N.notes'),
    ('679', 'CE', ['O2p', 'C2H2'], ['C2H2p', 'O2'], 1.11e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/S1387-3806(99)00146-3', '06_8043N.notes'),
    ('689', 'CE', ['O2', 'CO2p'], ['CO2', 'O2p'], 5.30e-11, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(82)83164-3', ''),
    ('1277', 'DR', ['C2H2p', 'electron'], ['C2H', 'H'], 9.00e-08, -0.50, 0.0, '10-300', 'M', '10.1016/0370-1573(90)90159-Y', ''),
    ('1278', 'DR', ['C2H2p', 'electron'], ['CH', 'CH'], 9.00e-08, -0.50, 0.0, '10-300', 'M', '10.1016/0370-1573(90)90159-Y', ''),
    ('1280', 'DR', ['C2H3p', 'electron'], ['C2H2', 'H'], 1.45e-07, -0.84, 0.0, '50-1000', 'L', '10.1051/0004-6361', '20020882'),
    ('1281', 'DR', ['C2H3p', 'electron'], ['C2H', 'H2'], 3.00e-08, -0.84, 0.0, '50-1000', 'L', '10.1051/0004-6361', '20020882'),
    ('1282', 'DR', ['C2H3p', 'electron'], ['C2H', 'H', 'H'], 2.95e-07, -0.84, 0.0, '50-1000', 'L', '10.1051/0004-6361', '20020882'),
    ('1283', 'DR', ['C2H3p', 'electron'], ['CH2', 'CH'], 1.50e-08, -0.84, 0.0, '50-1000', 'L', '10.1051/0004-6361', '20020882'),
    ('1284', 'DR', ['C2H3p', 'electron'], ['CH3', 'C'], 3.00e-09, -0.84, 0.0, '50-1000', 'L', '10.1051/0004-6361', '20020882'),
    ('1285', 'DR', ['C2H4p', 'electron'], ['C2H2', 'H2'], 3.36e-08, -0.76, 0.0, '10-300', 'M', '10.1039/b314882c', ''),
    ('1286', 'DR', ['C2H4p', 'electron'], ['C2H2', 'H', 'H'], 3.70e-07, -0.76, 0.0, '10-300', 'M', '10.1039/b314882c', ''),
    ('1287', 'DR', ['C2H4p', 'electron'], ['C2H3', 'H'], 6.16e-08, -0.76, 0.0, '10-300', 'M', '10.1039/b314882c', ''),
    ('1288', 'DR', ['C2H4p', 'electron'], ['C2H', 'H2', 'H'], 5.60e-08, -0.76, 0.0, '10-300', 'M', '10.1039/b314882c', ''),
    ('1289', 'DR', ['C2H4p', 'electron'], ['CH2', 'CH2'], 2.24e-08, -0.76, 0.0, '10-300', 'M', '10.1039/b314882c', ''),
    ('1290', 'DR', ['C2H4p', 'electron'], ['CH3', 'CH'], 1.12e-08, -0.76, 0.0, '10-300', 'M', '10.1039/b314882c', ''),
    ('1291', 'DR', ['C2H4p', 'electron'], ['CH4', 'C'], 5.60e-09, -0.76, 0.0, '10-300', 'M', '10.1039/b314882c', ''),
    ('1292', 'DR', ['C2H5p', 'electron'], ['C2H2', 'H2', 'H'], 8.12e-08, -0.79, 0.0, '10-300', 'M', '10.1103/PhysRevLett.93.153201', ''),
    ('1293', 'DR', ['C2H5p', 'electron'], ['C2H2', 'H', 'H', 'H'], 3.64e-08, -0.79, 0.0, '10-300', 'M', '10.1103/PhysRevLett.93.153201', ''),
    ('1294', 'DR', ['C2H5p', 'electron'], ['C2H3', 'H', 'H'], 7.56e-08, -0.79, 0.0, '10-300', 'M', '10.1103/PhysRevLett.93.153201', ''),
    ('1295', 'DR', ['C2H5p', 'electron'], ['C2H4', 'H'], 3.36e-08, -0.79, 0.0, '10-300', 'M', '10.1103/PhysRevLett.93.153201', ''),
    ('1296', 'DR', ['C2H5p', 'electron'], ['CH3', 'CH2'], 4.76e-08, -0.79, 0.0, '10-300', 'M', '10.1103/PhysRevLett.93.153201', ''),
    ('1436', 'DR', ['CHp', 'electron'], ['C', 'H'], 1.50e-07, -0.42, 0.0, '10-300', 'M', '10.1016/0370-1573(90)90159-Y', ''),
    ('1437', 'DR', ['CH2p', 'electron'], ['C', 'H2'], 7.68e-08, -0.60, 0.0, '10-1000', 'M', '10.1086/306164', ''),
    ('1438', 'DR', ['CH2p', 'electron'], ['C', 'H', 'H'], 4.03e-07, -0.60, 0.0, '10-1000', 'M', '10.1086/306164', ''),
    ('1439', 'DR', ['CH2p', 'electron'], ['CH', 'H'], 1.60e-07, -0.60, 0.0, '10-1000', 'M', '10.1086/306164', ''),
    ('1455', 'DR', ['CH3p', 'electron'], ['CH2', 'H'], 7.75e-08, -0.50, 0.0, '10-300', 'M', '10.1016/0370-1573(90)90159-Y', ''),
    ('1456', 'DR', ['CH3p', 'electron'], ['CH', 'H2'], 1.95e-07, -0.50, 0.0, '10-300', 'M', '10.1016/0370-1573(90)90159-Y', ''),
    ('1457', 'DR', ['CH3p', 'electron'], ['CH', 'H', 'H'], 2.00e-07, -0.40, 0.0, '10-1000', 'L', '', ''),
    ('1505', 'DR', ['CH4p', 'electron'], ['CH2', 'H', 'H'], 1.75e-07, -0.50, 0.0, '10-300', 'M', '10.1016/0370-1573(90)90159-Y', ''),
    ('1506', 'DR', ['CH4p', 'electron'], ['CH3', 'H'], 1.75e-07, -0.50, 0.0, '10-300', 'M', '10.1016/0370-1573(90)90159-Y', ''),
    ('1509', 'DR', ['CH5p', 'electron'], ['CH2', 'H2', 'H'], 4.76e-08, -0.52, 0.0, '10-300', 'M', '10.1086/305581', 'Semaniak J et al, ApJ, 498, 886 (1998)'),
    ('1510', 'DR', ['CH5p', 'electron'], ['CH3', 'H2'], 1.40e-08, -0.52, 0.0, '10-300', 'M', '10.1086/305581', 'Semaniak J et al, ApJ, 498, 886 (1998)'),
    ('1511', 'DR', ['CH5p', 'electron'], ['CH3', 'H', 'H'], 1.96e-07, -0.52, 0.0, '10-300', 'M', '10.1086/305581', 'Semaniak J et al, ApJ, 498, 886 (1998)'),
    ('1512', 'DR', ['CH5p', 'electron'], ['CH4', 'H'], 1.40e-08, -0.52, 0.0, '10-300', 'M', '10.1086/305581', 'Semaniak J et al, ApJ, 498, 886 (1998)'),
    ('1513', 'DR', ['CH5p', 'electron'], ['CH', 'H2', 'H2'], 8.40e-09, -0.52, 0.0, '10-300', 'M', '10.1086/305581', 'Semaniak J et al, ApJ, 498, 886 (1998)'),
    ('1517', 'DR', ['COp', 'electron'], ['O', 'C'], 2.00e-07, -0.48, 0.0, '10-41000', 'L', '', ''),
    ('1518', 'DR', ['CO2p', 'electron'], ['CO', 'O'], 3.80e-07, -0.50, 0.0, '10-300', 'M', '10.1016/0370-1573(90)90159-Y', ''),
    ('1524', 'DR', ['H2p', 'electron'], ['H', 'H'], 1.60e-08, -0.43, 0.0, '10-300', 'M', '10.1016/0370-1573(90)90159-Y', ''),
    ('1577', 'DR', ['H3p', 'electron'], ['H2', 'H'], 2.34e-08, -0.52, 0.0, '10-1000', 'M', '10.1103/PhysRevA.70.052716', ''),
    ('1578', 'DR', ['H3p', 'electron'], ['H', 'H', 'H'], 4.36e-08, -0.52, 0.0, '10-1000', 'M', '10.1103/PhysRevA.70.052716', ''),
    ('1594', 'DR', ['H3Op', 'electron'], ['H2O', 'H'], 7.09e-08, -0.50, 0.0, '10-1000', 'M', '10.1021/jp9104097', '06_3560D.notes'),
    ('1595', 'DR', ['H3Op', 'electron'], ['O', 'H2', 'H'], 5.60e-09, -0.50, 0.0, '10-1000', 'M', '10.1086/317137', ''),
    ('1596', 'DR', ['H3Op', 'electron'], ['OH', 'H2'], 5.37e-08, -0.50, 0.0, '10-1000', 'M', '10.1021/jp9104097', '06_3560D.notes'),
    ('1597', 'DR', ['H3Op', 'electron'], ['OH', 'H', 'H'], 3.05e-07, -0.50, 0.0, '10-1000', 'M', '10.1021/jp9104097', '06_3560D.notes'),
    ('1731', 'DR', ['O2p', 'electron'], ['O', 'O'], 1.95e-07, -0.70, 0.0, '10-300', 'M', '10.1088/0022-3700/16/8/017', ''),
    ('2097', 'IN', ['Cp', 'C2H4'], ['C2H3p', 'CH'], 8.50e-11, 0.00, 0.0, '10-41000', 'M', '10.1086/161046', ''),
    ('2151', 'IN', ['Cp', 'CH3'], ['C2H2p', 'H'], 1.30e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2182', 'IN', ['Cp', 'CH3OH'], ['CHO', 'CH3p'], 2.08e-09, -0.50, 0.0, '10-41000', 'M', '10.1016/0009-2614(78)85279-8', ''),
    ('2183', 'IN', ['Cp', 'CH4'], ['C2H2p', 'H2'], 3.89e-10, 0.00, 0.0, '10-300', 'M', '10.1086/591548', 'Martinez, O et al ApJ, 685, 1486 (2008)'),
    ('2184', 'IN', ['Cp', 'CH4'], ['C2H3p', 'H'], 1.00e-09, 0.00, 0.0, '10-300', 'M', '10.1086/591548', 'Martinez, O et al ApJ, 685, 1486 (2008)'),
    ('2187', 'IN', ['Cp', 'CO2'], ['COp', 'CO'], 1.10e-09, 0.00, 0.0, '10-41000', 'M', '10.1029/GL008i010p01115', ''),
    ('2190', 'IN', ['Cp', 'CH2O'], ['CO', 'CH2p'], 2.34e-09, -0.50, 0.0, '10-41000', 'M', '10.1016/0009-2614(78)85279-8', ''),
    ('2211', 'IN', ['Cp', 'CHO'], ['CO', 'CHp'], 4.80e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2225', 'IN', ['Cp', 'O2'], ['COp', 'O'], 3.42e-10, 0.00, 0.0, '10-41000', 'M', '10.1086/591548', 'Martinez, O et al ApJ, 685, 1486 (2008)'),
    ('2232', 'IN', ['Cp', 'OH'], ['COp', 'H'], 7.70e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2331', 'IN', ['C2H2p', 'CHO'], ['CO', 'C2H3p'], 3.70e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2385', 'IN', ['C2H3p', 'C2H3'], ['C2H5p', 'C2H'], 5.00e-10, -0.50, 0.0, '10-41000', 'L', '', ''),
    ('2387', 'IN', ['C2H3p', 'C2H4'], ['C2H5p', 'C2H2'], 8.90e-10, 0.00, 0.0, '10-41000', 'M', '10.1063/1.555940', 'Anicich, VG, JPCRD, 22, 1469 (1993)'),
    ('2436', 'IN', ['C2H3', 'C2H4p'], ['C2H5p', 'C2H2'], 5.00e-10, -0.50, 0.0, '10-41000', 'L', '', ''),
    ('2537', 'IN', ['C2H', 'C2H3p'], ['C2H2p', 'C2H2'], 3.30e-10, 0.00, 0.0, '10-300', 'L', '10.1086/191314', 'Herbst & Leung, ApJS, 69, 271 (1989)'),
    ('2709', 'IN', ['C', 'CH5p'], ['CH4', 'CHp'], 1.20e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2722', 'IN', ['C', 'O2p'], ['COp', 'O'], 5.20e-11, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2748', 'IN', ['CHp', 'CH3OH'], ['CH2O', 'CH3p'], 1.45e-09, -0.50, 0.0, '10-41000', 'M', '10.1016/0009-2614(78)85279-8', ''),
    ('2750', 'IN', ['CHp', 'CH4'], ['C2H2p', 'H2', 'H'], 1.43e-10, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(77)80043-2', ''),
    ('2751', 'IN', ['CHp', 'CH4'], ['C2H3p', 'H2'], 1.09e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(77)80043-2', ''),
    ('2752', 'IN', ['CHp', 'CH4'], ['C2H4p', 'H'], 6.50e-11, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(77)80043-2', ''),
    ('2758', 'IN', ['CHp', 'CH2O'], ['CO', 'CH3p'], 9.60e-10, -0.50, 0.0, '10-41000', 'M', '10.1016/0009-2614(78)85279-8', ''),
    ('2762', 'IN', ['CHp', 'H2O'], ['H3Op', 'C'], 5.80e-10, -0.50, 0.0, '10-41000', 'M', '10.1016/0009-2614(77)80043-2', ''),
    ('2769', 'IN', ['CHp', 'CHO'], ['CO', 'CH2p'], 4.60e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2776', 'IN', ['CHp', 'O2'], ['COp', 'OH'], 1.00e-11, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(77)80043-2', ''),
    ('2779', 'IN', ['CHp', 'O'], ['COp', 'H'], 3.50e-10, 0.00, 0.0, '10-41000', 'M', '10.1086/157766', 'Viggiano et al ApJ, 236, 492 (1980)'),
    ('2782', 'IN', ['CHp', 'OH'], ['COp', 'H2'], 7.50e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2786', 'IN', ['CH2p', 'CH4'], ['C2H4p', 'H2'], 8.40e-10, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(77)80043-2', ''),
    ('2787', 'IN', ['CH2p', 'CH4'], ['C2H5p', 'H'], 3.60e-10, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(77)80043-2', ''),
    ('2797', 'IN', ['CH2p', 'CHO'], ['CO', 'CH3p'], 4.50e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2809', 'IN', ['CH2', 'CH3p'], ['C2H3p', 'H2'], 9.90e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2810', 'IN', ['CH2', 'CH5p'], ['CH4', 'CH3p'], 9.60e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2814', 'IN', ['CH2', 'H3Op'], ['H2O', 'CH3p'], 9.40e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2855', 'IN', ['CH3p', 'C2H4'], ['C2H3p', 'CH4'], 3.50e-10, 0.00, 0.0, '10-41000', 'M', '10.1021/j100534a002', ''),
    ('2876', 'IN', ['CH3p', 'CH3CHO'], ['CH2O', 'C2H5p'], 3.03e-09, -0.50, 0.0, '10-41000', 'M', '10.1086/169000', ''),
    ('2884', 'IN', ['CH3p', 'CH4'], ['C2H5p', 'H2'], 1.20e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(78)85279-8', ''),
    ('2892', 'IN', ['CH3p', 'CHO'], ['CO', 'CH4p'], 4.40e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('2944', 'IN', ['CH4p', 'C2H2'], ['C2H3p', 'CH3'], 1.23e-09, 0.00, 0.0, '10-41000', 'M', '10.1021/j100534a002', ''),
    ('2946', 'IN', ['CH4p', 'C2H4'], ['C2H5p', 'CH3'], 4.23e-10, 0.00, 0.0, '10-41000', 'M', '10.1021/j100534a002', ''),
    ('2949', 'IN', ['CH4p', 'CH4'], ['CH5p', 'CH3'], 1.50e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(77)80043-2', ''),
    ('2953', 'IN', ['CH4p', 'H2O'], ['H3Op', 'CH3'], 2.60e-09, -0.50, 0.0, '10-41000', 'M', '10.1016/0009-2614(77)80043-2', ''),
    ('3030', 'IN', ['CH5p', 'C2H2'], ['C2H3p', 'CH4'], 1.60e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0020-7381(77)80020-X', ''),
    ('3031', 'IN', ['CH5p', 'C2H4'], ['C2H5p', 'CH4'], 1.50e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0020-7381(74)80082-3', ''),
    ('3032', 'IN', ['CH5p', 'C2H'], ['C2H2p', 'CH4'], 9.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3038', 'IN', ['CH5p', 'H2O'], ['H3Op', 'CH4'], 3.70e-09, -0.50, 0.0, '10-41000', 'M', '10.1016/0009-2614(75)85030-5', 'Betowski et al, CPL, 31, 321 (1975)'),
    ('3055', 'IN', ['CH', 'CH3p'], ['C2H2p', 'H2'], 7.10e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3056', 'IN', ['CH', 'CH5p'], ['CH4', 'CH2p'], 6.90e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3061', 'IN', ['CH', 'H3Op'], ['H2O', 'CH2p'], 6.80e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3107', 'IN', ['Hp', 'C2H3'], ['C2H2p', 'H2'], 2.00e-09, -0.50, 0.0, '10-41000', 'L', '10.1086/190982', 'Leung et al, ApJS, 56, 231 (1984)'),
    ('3108', 'IN', ['Hp', 'C2H4'], ['C2H2p', 'H2', 'H'], 1.00e-09, 0.00, 0.0, '10-41000', 'M', '10.1093/mnras/266.1.31', 'Smith et al, MNRAS, 266, 31 (1994)'),
    ('3109', 'IN', ['Hp', 'C2H4'], ['C2H3p', 'H2'], 3.00e-09, 0.00, 0.0, '10-41000', 'M', '10.1093/mnras/266.1.31', 'Smith et al, MNRAS, 266, 31 (1994)'),
    ('3110', 'IN', ['Hp', 'C2H5'], ['C2H4p', 'H2'], 1.65e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0168-1176(92)80108-D', ''),
    ('3126', 'IN', ['Hp', 'CH2'], ['CHp', 'H2'], 1.40e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3142', 'IN', ['Hp', 'CH3OH'], ['CH3p', 'H2O'], 5.90e-10, -0.50, 0.0, '10-41000', 'M', '10.1016/0168-1176(92)80108-D', ''),
    ('3145', 'IN', ['Hp', 'CH4'], ['CH3p', 'H2'], 2.30e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0032-0633(75)90141-5', ''),
    ('3148', 'IN', ['Hp', 'CH2O'], ['COp', 'H2', 'H'], 1.06e-09, -0.50, 0.0, '10-41000', 'M', '10.1086/171331', ''),
    ('3155', 'IN', ['Hp', 'CHO'], ['COp', 'H2'], 9.40e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3156', 'IN', ['Hp', 'CHO'], ['CO', 'H2p'], 9.40e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3180', 'IN', ['Hm', 'H2O'], ['OHm', 'H2'], 4.80e-09, 0.00, 0.0, '10-41000', 'M', '10.1088/0004-637X/720/1/173', 'Martinez O et al, ApJ, 720, 173 (2010)'),
    ('3182', 'IN', ['H2p', 'C2H2'], ['C2H3p', 'H'], 4.80e-10, 0.00, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('3183', 'IN', ['H2p', 'C2H4'], ['C2H2p', 'H2', 'H2'], 8.82e-10, 0.00, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('3184', 'IN', ['H2p', 'C2H4'], ['C2H3p', 'H2', 'H'], 1.81e-09, 0.00, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('3185', 'IN', ['H2p', 'C2H'], ['C2H2p', 'H'], 1.00e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3186', 'IN', ['H2p', 'C'], ['CHp', 'H'], 2.40e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3187', 'IN', ['H2p', 'CH2'], ['CH3p', 'H'], 1.00e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3190', 'IN', ['H2p', 'CH4'], ['CH3p', 'H2', 'H'], 2.30e-09, 0.00, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('3191', 'IN', ['H2p', 'CH4'], ['CH5p', 'H'], 1.14e-10, 0.00, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('3192', 'IN', ['H2p', 'CH'], ['CH2p', 'H'], 7.10e-10, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3196', 'IN', ['H2p', 'H2'], ['H3p', 'H'], 2.08e-09, 0.00, 0.0, '10-41000', 'M', '10.1063/1.1681453', ''),
    ('3198', 'IN', ['H2p', 'H2O'], ['H3Op', 'H'], 3.40e-09, -0.50, 0.0, '10-41000', 'M', '10.1063/1.430817', ''),
    ('3201', 'IN', ['H2p', 'CHO'], ['CO', 'H3p'], 1.00e-09, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3211', 'IN', ['H2', 'Cp'], ['CHp', 'H'], 1.00e-10, 0.00, 4640.0, '154-3000', 'M', '10.1093/mnras/211.4.857', 'Adams et al MNRAS, 211, 857 (1984)'),
    ('3216', 'IN', ['H2', 'C2H2p'], ['C2H3p', 'H'], 1.00e-11, 0.00, 0.0, '10-41000', 'M', '10.1086/306861', 'McEwan, M et al, ApJ, 513,287 (1999)'),
    ('3240', 'IN', ['H2', 'CHp'], ['CH2p', 'H'], 1.20e-09, 0.00, 0.0, '10-41000', 'M', '10.1086/306861', 'McEwan, M et al, ApJ, 513,287 (1999)'),
    ('3241', 'IN', ['H2', 'CH2p'], ['CH3p', 'H'], 1.60e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0009-2614(77)80043-2', ''),
    ('3245', 'IN', ['H2', 'CH4p'], ['CH5p', 'H'], 4.89e-11, -0.14, -36.1, '15-41000', 'M', '10.1016/0009-2614(77)80043-2', 'Roellig M, A&A, 530, A9 (2011) fit'),
    ('3282', 'IN', ['H2', 'Om'], ['OHm', 'H'], 3.00e-11, 0.00, 0.0, '10-41000', 'L', '10.1016/0092-640X(73)90017-X', 'rate06_blank_refs_IN.notes'),
    ('3337', 'IN', ['H2O', 'C2H2p'], ['C2H', 'H3Op'], 2.20e-10, -0.50, 0.0, '10-41000', 'M', '10.1086/191151', 'Anicich & Huntress Jr. ApJS, 62, 553 (1986)'),
    ('3338', 'IN', ['H2O', 'C2H3p'], ['C2H2', 'H3Op'], 1.11e-09, -0.50, 0.0, '10-41000', 'M', '10.1086/191151', 'Anicich & Huntress Jr. ApJS, 62, 553 (1986)'),
    ('3339', 'IN', ['H2O', 'C2H5p'], ['C2H4', 'H3Op'], 1.40e-09, -0.50, 0.0, '10-41000', 'M', '10.1021/ja00399a006', ''),
    ('3402', 'IN', ['H3p', 'C2H2'], ['C2H3p', 'H2'], 3.50e-09, 0.00, 0.0, '10-41000', 'M', '10.1016/0020-7381(75)87007-0', ''),
    ('3403', 'IN', ['H3p', 'C2H3'], ['C2H4p', 'H2'], 2.00e-09, -0.50, 0.0, '10-41000', 'L', '10.1086/190982', 'Leung et al, ApJS, 56, 231 (1984)'),
    ('3404', 'IN', ['H3p', 'C2H4'], ['C2H3p', 'H2', 'H2'], 1.15e-09, 0.00, 0.0, '10-41000', 'M', '10.1093/mnras/266.1.31', 'Smith et al, MNRAS, 266, 31 (1994)'),
    ('3405', 'IN', ['H3p', 'C2H4'], ['C2H5p', 'H2'], 1.15e-09, 0.00, 0.0, '10-41000', 'M', '10.1093/mnras/266.1.31', 'Smith et al, MNRAS, 266, 31 (1994)'),
    ('3412', 'IN', ['H3p', 'C2H'], ['C2H2p', 'H2'], 1.70e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3447', 'IN', ['H3p', 'C'], ['CHp', 'H2'], 2.00e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3449', 'IN', ['H3p', 'CH2'], ['CH3p', 'H2'], 1.70e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3456', 'IN', ['H3p', 'CH3'], ['CH4p', 'H2'], 2.10e-09, 0.00, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3468', 'IN', ['H3p', 'CH3CHO'], ['C2H3p', 'H2', 'H2O'], 8.97e-10, -0.50, 0.0, '10-41000', 'M', '10.1016/0168-1176(92)80088-I', ''),
    ('3469', 'IN', ['H3p', 'CH3CHO'], ['C2H5p', 'H2O'], 7.59e-10, -0.50, 0.0, '10-41000', 'M', '10.1016/0168-1176(92)80088-I', ''),
    ('3470', 'IN', ['H3p', 'CH3CHO'], ['CH3p', 'CH3OH'], 1.45e-09, -0.50, 0.0, '10-41000', 'M', '10.1016/0168-1176(92)80088-I', ''),
    ('3473', 'IN', ['H3p', 'CH3CHO'], ['CH5p', 'CH2O'], 8.28e-10, -0.50, 0.0, '10-41000', 'M', '10.1016/0168-1176(92)80088-I', ''),
    ('3474', 'IN', ['H3p', 'CH3CHO'], ['H3Op', 'C2H4'], 1.04e-09, -0.50, 0.0, '10-41000', 'M', '10.1016/0168-1176(92)80088-I', ''),
    ('3487', 'IN', ['H3p', 'CH3OH'], ['CH3p', 'H2O', 'H2'], 3.71e-09, -0.50, 0.0, '10-41000', 'M', '10.1016/0168-1176(92)80088-I', ''),
    ('3491', 'IN', ['H3p', 'CH4'], ['CH5p', 'H2'], 2.40e-09, 0.00, 0.0, '10-41000', 'M', '10.1063/1.431067', ''),
    ('3492', 'IN', ['H3p', 'CH'], ['CH2p', 'H2'], 1.20e-09, -0.50, 0.0, '10-41000', 'L', '10.1086/190665', 'Prasad and Huntress 1980'),
    ('3506', 'IN', ['H3p', 'H2O'], ['H3Op', 'H2'], 5.90e-09, -0.50, 0.0, '10-41000', 'M', '10.1016/0020-7381(75)87007-0', ''),
    ('3597', 'IN', ['H3Op', 'C2H3'], ['C2H4p', 'H2O'], 2.00e-09, -0.50, 0.0, '10-41000', 'L', '', ''),
    ('3664', 'IN', ['H', 'C2H3p'], ['C2H2p', 'H2'], 6.80e-11, 0.00, 0.0, '10-41000', 'M', '10.1086/306861', 'McEwan, M et al, ApJ, 513,287 (1999)'),
    ('3665', 'IN', ['H', 'C2H4p'], ['C2H3p', 'H2'], 3.00e-10, 0.00, 0.0, '10-41000', 'M', '10.1086/306861', 'McEwan, M et al, ApJ, 513,287 (1999)'),
    ('3666', 'IN', ['H', 'C2H5p'], ['C2H4p', 'H2'], 1.00e-11, 0.00, 0.0, '10-41000', 'M', '10.1086/306861', 'McEwan, M et al, ApJ, 513,287 (1999)'),
    ('3672', 'IN', ['H', 'CHp'], ['Cp', 'H2'], 9.06e-10, -0.37, 29.1, '10-1000', 'M', '10.1088/0004-637X/737/2/60', '06_0551D.notes'),
    ('3673', 'IN', ['H', 'CH2p'], ['CHp', 'H2'], 1.00e-09, 0.00, 7080.0, '236-300', 'L', '', ''),
    ('3674', 'IN', ['H', 'CH3p'], ['CH2p', 'H2'], 7.00e-10, 0.00, 10560.0, '352-41000', 'L', '', ''),
    ('3676', 'IN', ['H', 'CH4p'], ['CH3p', 'H2'], 1.00e-11, 0.00, 0.0, '10-41000', 'M', '10.1063/1.437823', ''),
    ('3677', 'IN', ['H', 'CH5p'], ['CH4p', 'H2'], 1.50e-10, 0.00, 0.0, '10-41000', 'M', '10.1086/306861', 'McEwan, M et al, ApJ, 513,287 (1999)'),
    ('4545', 'IN', ['Om', 'CH4'], ['OHm', 'CH3'], 1.00e-10, 0.00, 0.0, '10-41000', 'L', '10.1016/0092-640X(73)90017-X', 'rate06_blank_refs_IN.notes'),
    ('4584', 'IN', ['O', 'C2H4p'], ['CH3p', 'CHO'], 1.08e-10, 0.00, 0.0, '10-41000', 'M', '10.1063/1.481050', 'Scott et al JCP, 112, 4959 (2000)'),
    ('4622', 'IN', ['O', 'CH4p'], ['OH', 'CH3p'], 1.00e-09, 0.00, 0.0, '10-41000', 'L', '', ''),
    ('4624', 'IN', ['O', 'CH5p'], ['H3Op', 'CH2'], 2.20e-10, 0.00, 0.0, '10-41000', 'M', '10.1086/157766', 'Viggiano et al ApJ, 236, 492 (1980)'),
    ('4625', 'IN', ['O', 'CO2p'], ['O2p', 'CO'], 1.64e-10, 0.00, 0.0, '10-41000', 'M', '10.1029/RS007i001p00113', ''),
    ('6343', 'MN', ['Hm', 'Cp'], ['C', 'H'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6344', 'MN', ['Hm', 'C2H2p'], ['H', 'C2H2'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6345', 'MN', ['Hm', 'C2H3p'], ['H', 'C2H3'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6350', 'MN', ['Hm', 'CH3p'], ['H', 'CH3'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6353', 'MN', ['Hm', 'Hp'], ['H', 'H'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6354', 'MN', ['Hm', 'H2p'], ['H2', 'H'], 7.51e-08, -0.50, 0.0, '10-300', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6357', 'MN', ['Hm', 'H3p'], ['H', 'H2', 'H'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6358', 'MN', ['Hm', 'H3Op'], ['H', 'H', 'H2O'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6379', 'MN', ['Om', 'Cp'], ['C', 'O'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6380', 'MN', ['Om', 'C2H2p'], ['O', 'C2H2'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6381', 'MN', ['Om', 'C2H3p'], ['O', 'C2H3'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6386', 'MN', ['Om', 'CH3p'], ['O', 'CH3'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6389', 'MN', ['Om', 'Hp'], ['O', 'H'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6392', 'MN', ['Om', 'H3p'], ['O', 'H2', 'H'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6393', 'MN', ['Om', 'H3Op'], ['O', 'H', 'H2O'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6414', 'MN', ['O2m', 'Cp'], ['C', 'O2'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6415', 'MN', ['O2m', 'C2H2p'], ['O2', 'C2H2'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6416', 'MN', ['O2m', 'C2H3p'], ['O2', 'C2H3'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6421', 'MN', ['O2m', 'CH3p'], ['O2', 'CH3'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6424', 'MN', ['O2m', 'Hp'], ['O2', 'H'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6427', 'MN', ['O2m', 'H3p'], ['O2', 'H2', 'H'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6428', 'MN', ['O2m', 'H3Op'], ['O2', 'H', 'H2O'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6449', 'MN', ['OHm', 'Cp'], ['C', 'OH'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6450', 'MN', ['OHm', 'C2H2p'], ['OH', 'C2H2'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6451', 'MN', ['OHm', 'C2H3p'], ['OH', 'C2H3'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6456', 'MN', ['OHm', 'CH3p'], ['OH', 'CH3'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6459', 'MN', ['OHm', 'Hp'], ['OH', 'H'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6462', 'MN', ['OHm', 'H3p'], ['OH', 'H2', 'H'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
    ('6463', 'MN', ['OHm', 'H3Op'], ['OH', 'H', 'H2O'], 7.51e-08, -0.50, 0.0, '10-41000', 'E', '10.1086/590468', 'Harada N & Herbst E, ApJ, 685, 272 (2008)'),
]
UMIST_EXCLUDE = {
    "Om + O2 -> O2m + O": "endothermic by about 1.0 eV (electron affinities 1.46 and 0.45 eV); the UMIST fit with 890 K activation is not usable for thermal ions and Aerts 2012 omits it",
}
BG = ("CH4", "CO2")
for (uid, ut, R, P, al, be, ga, rng, acc, doi, ref) in UMIST:
    tmin, tmax = [float(x) for x in rng.split("-")]
    rxn = " + ".join(R) + " -> " + " + ".join(P)
    if tmax < 250 or tmin > 500:
        SKIPPED.append((rxn, "UMIST id " + uid, "validity range %s K does not cover 300-500 K" % rng))
        continue
    if rxn in UMIST_EXCLUDE:
        SKIPPED.append((rxn, "UMIST id " + uid, UMIST_EXCLUDE[rxn]))
        continue
    src = UMS % (uid, ut, rng, (ref + ", doi:" + doi) if doi else ref)
    nt = "UMIST accuracy class %s." % acc
    if tmax < 500:
        nt += " Used above its upper validity limit %g K." % tmax
    if ut == "DR":
        add(EL, rxn, al, b=be, C=ga, tv="Te", src=src,
            notes=nt + " Dissociative recombination fitted for 10-300 K electrons in UMIST; applied with Te, an extrapolation for Te of a few eV (notes.md C4).")
    elif ut in ("IN", "CE") and any(x in BG for x in R):
        add(IF, rxn, al, b=be, C=ga, tv="Tion", src=src, notes=nt)
    else:
        add(NN, rxn, al, b=be, C=ga, src=src, notes=nt + (" Generic mutual-neutralisation estimate of Harada and Herbst 2008." if acc == "E" and ut == "MN" else ""))


# ================================================================== 3. Aerts et al. 2012 CO2 ion chemistry (rows not in UMIST)
def aerts(typ, rxn, A, order, tab, num, cite, b=0.0, C=0.0, tv="Tg", third="", notes=""):
    if has(rxn):
        SKIPPED.append((rxn, "Aerts 2012 (%s)" % num, "already given by UMIST RATE22, which takes precedence (notes.md C6)"))
        return
    add(typ, rxn, A, order=order, b=b, C=C, tv=tv, third=third, src=AE % (tab, num, cite), notes=notes)


TE300 = 300.0 / EV   # 300 K in eV, for Te(eV)^n forms
aerts(EL, "electron + O2 + M -> O2m + M", 3e-30, 3, "6", "57", "Hokazono and Fujimoto 1987", tv="Te", third="M",
      notes="Constant in source. Three-body attachment with CO2 or CH4 as M is not measured separately (notes.md C9).")
aerts(EL, "electron + O + M -> Om + M", 1e-31, 3, "6", "59", "Hokazono and Fujimoto 1987", tv="Te", third="M")
aerts(EL, "electron + C2O4p -> CO2 + CO2", 2e-5 / 300.0 * TE300 ** -0.5, 2, "6", "55", "Beuthe and Chang 1997", b=-0.5, tv="Te",
      notes="SPECIAL_FORM: source k = 2e-5 Tg^-1 Te(eV)^-0.5 cm3/s; Tg folded in at 300 K (k scales as 300/Tg), Te(eV)^-0.5 rewritten as (Te/300)^-0.5.")
aerts(EL, "electron + CO4p -> CO2 + O2", 1.608e-7 * TE300 ** -0.5, 2, "6", "51", "Beuthe and Chang 1997", b=-0.5, tv="Te",
      notes="SPECIAL_FORM: source 1.608e-7 Te(eV)^-0.5 rewritten as (Te/300)^-0.5.")
aerts(IF, "CO2p + CO2 + M -> C2O4p + M", 3e-28, 3, "8", "87", "Cenian et al. 1994", tv="Tion", third="M",
      notes="At 1 atm and xCH4 = 0.5 this association is about 13 times faster than CO2p + CH4 charge transfer, see notes.md C7.")
aerts(IF, "C2O4p + M -> CO2p + CO2 + M", 1e-14, 2, "8", "116", "Cenian et al. 1994", tv="Tion", third="M")
aerts(IF, "O2p + CO2 + M -> CO4p + M", 2.3e-29, 3, "8", "78", "Cenian et al. 1994", tv="Tion", third="M")
aerts(IF, "Om + CO2 + M -> CO3m + M", 9e-29, 3, "8", "83", "Cenian et al. 1994", tv="Tion", third="M")
aerts(IF, "O2m + CO2 + M -> CO4m + M", 1e-29, 3, "8", "84", "Cenian et al. 1994", tv="Tion", third="M")
aerts(IF, "O3m + CO2 -> O2 + CO3m", 5.5e-10, 2, "8", "85", "Cenian et al. 1994", tv="Tion")
aerts(NN, "CO3m + CO -> CO2 + CO2 + electron", 5e-13, 2, "8", "90", "Cenian et al. 1994")
aerts(NN, "CO3m + CO2p -> CO2 + CO2 + O", 5e-7, 2, "8", "103", "Cenian et al. 1994")
aerts(NN, "CO4m + CO2p -> CO2 + CO2 + O2", 5e-7, 2, "8", "104", "Cenian et al. 1994")
aerts(NN, "CO3m + C2O4p -> CO2 + CO2 + CO2 + O", 5e-7, 2, "8", "117", "Cenian et al. 1994")
aerts(NN, "CO4m + C2O4p -> CO2 + CO2 + CO2 + O2", 5e-7, 2, "8", "118", "Cenian et al. 1994")
aerts(NN, "O2m + C2O4p -> CO2 + CO2 + O2", 6e-7, 2, "8", "119", "Cenian et al. 1994")
aerts(NN, "O + CO3m -> CO2 + O2m", 8e-11, 2, "8", "121", "Cenian et al. 1994")
aerts(NN, "O2p + CO4m -> CO2 + O2 + O2", 3e-7, 2, "8", "122", "Cenian et al. 1994")
aerts(NN, "O + CO4m -> CO3m + O2", 1.1e-10, 2, "8", "123", "Cenian et al. 1994")
aerts(NN, "O + CO4m -> CO2 + O2 + Om", 1.4e-11, 2, "8", "124", "Cenian et al. 1994")
aerts(NN, "O + CO4m -> CO2 + O3m", 1.4e-11, 2, "8", "125", "Cenian et al. 1994")
aerts(NN, "O3 + CO4m -> CO2 + O3m + O2", 1.3e-10, 2, "8", "126", "Cenian et al. 1994")
aerts(NN, "Om + O2 + M -> O3m + M", 3e-28, 3, "8", "133", "Eliasson et al. 1987", b=-1.0, third="M")
aerts(NN, "Om + O3 -> O3m + O", 8e-10, 2, "8", "134", "Eliasson et al. 1987")
aerts(NN, "Om + O3 -> O2 + O2 + electron", 3e-10, 2, "8", "135", "Eliasson et al. 1987")
aerts(NN, "O2m + O3 -> O3m + O2", 4e-10, 2, "8", "136", "Eliasson et al. 1987")
aerts(NN, "Om + O2 -> O3 + electron", 1e-12, 2, "8", "132", "Eliasson et al. 1987")
aerts(NN, "O2m + O -> O2 + Om", 3.3e-10, 2, "8", "141", "Eliasson et al. 1987")
aerts(NN, "O2m + O -> O3 + electron", 3.3e-10, 2, "8", "142", "Eliasson et al. 1987")
aerts(IF, "O2m + M -> O2 + M + electron", 2.7e-10, 2, "8", "155", "Eliasson et al. 1987", b=0.5, C=5590, tv="Tion", third="M",
      notes="Collisional detachment; reaction (154) O2m + O2 -> 2O2 + e, 2.18e-18, is this process with M = O2 and is not added twice.")
aerts(NN, "O2p + O2m -> O2 + O2", 2e-7, 2, "8", "151", "Eliasson et al. 1987")
aerts(NN, "O2p + O2m -> O2 + O + O", 4.2e-7, 2, "8", "152", "Eliasson et al. 1987")
aerts(NN, "O2p + Om -> O2 + O", 1e-7, 2, "8", "163", "Eliasson et al. 1987")
aerts(NN, "O2p + Om -> O + O + O", 2.6e-8, 2, "8", "164", "Eliasson et al. 1987")
aerts(NN, "O2p + O3m -> O2 + O3", 2e-7, 2, "8", "156", "Eliasson et al. 1987")
aerts(TB, "O2p + Om + M -> O3 + M", 2e-25, 3, "8", "165", "Eliasson et al. 1987", third="M",
      notes="The only three-body ion-ion row with a source read this session; at 1 atm it adds 4.9e-6 cm3/s, about 40 times the two-body O2p + Om total (notes.md C10).")
SKIPPED.append(("Om + M -> O + M + electron", "Aerts 2012 (166), 4e-12 cm3/s", "would detach O- in 10 ns at 1 atm for thermal ions; field-driven detachment not representable with Tion here (notes.md C8)"))
SKIPPED.append(("O2p + M -> Op + O2 + M", "Aerts 2012 (168)", "Op not a species"))

# ---- neutral carbon/oxygen reactions of Aerts Table 7 that GRI-Mech 3.0 lacks
aerts(NN, "C + CO2 -> CO + CO", 1e-15, 2, "7", "65", "Beuthe and Chang 1997")
aerts(TB, "O + C + M -> CO + M", 2.136e-29, 3, "7", "71", "Cenian et al. 1994", b=-3.08, C=-2114, third="M")
aerts(NN, "O + CO2 -> CO + O2", 2.8e-11, 2, "7", "64", "Beuthe and Chang 1997", C=26500)

# ================================================================== 4. IUPAC, NIST and Baulch (via Snoeckx 2013) neutral rows
add(QQ, "O1D + CO2 -> O + CO2", 7.40e-11, C=-1106 / 8.314462618, src=NIST % "review entry of Dunlea and Ravishankara 2004 PCCP 6 2152 (doi:10.1039/b400247a)",
    notes="Source form A exp(-Ea/RT) with Ea = -1106 J/mol; experiment 7.9e-11 exp(110/T), 220-370 K. The minor reactive channels to CO + O2 and CO3 were not opened (notes.md section 8).")
add(NN, "O1D + CH4 -> OH + CH3", 1.05e-10, src=IU2 % "O(1D) + CH4", notes="Branching 0.70 of 1.5e-10, 200-350 K.")
add(NN, "O1D + CH4 -> CH3O + H", 3.45e-11, src=IU2 % "O(1D) + CH4", notes="PRODUCT ASSUMPTION: IUPAC gives CH3O or CH2OH + H (branching 0.23); assigned to CH3O.")
add(NN, "O1D + CH4 -> CH2O + H2", 7.5e-12, src=IU2 % "O(1D) + CH4", notes="Branching 0.05.")
add(NN, "O1D + H2 -> OH + H", 1.1e-10, src=IU1 % "O(1D) + H2")
add(NN, "O1D + H2O -> OH + OH", 2.2e-10, src=IU1 % "O(1D) + H2O")
add(QQ, "O1D + O2 -> O + O2", 3.2e-11, C=-67, src=IU1 % "O(1D) + O2")
add(NN, "O1D + O3 -> O2 + O2", 1.2e-10, src=IU1 % "O(1D) + O3")
add(NN, "O1D + O3 -> O2 + O + O", 1.2e-10, src=IU1 % "O(1D) + O3")
add(TB, "O + O2 + M -> O3 + M", 5.6e-34, 3, b=-2.6, third="M", src=IU1 % "O + O2 + M (M = N2)",
    notes="IUPAC gives 6.0e-34 for M = O2 and 5.6e-34 for M = N2; no CO2 or CH4 value read. Aerts 2012 (76) used 1.81e-33 (T/300)^-1.2 (notes.md C11).")
add(NN, "O + O3 -> O2 + O2", 8.0e-12, C=2060, src=IU1 % "O + O3")
add(NN, "OH + O3 -> HO2 + O2", 1.7e-12, C=940, src=IU1 % "OH + O3")
iupac_falloff("CH3 + O2 -> CH3O2", 1.0e-30, -3.3, 1.8e-12, 1.1, 0.27, src=IU2 % "CH3 + O2 + M",
              notes="k0 for M = N2; CO2 and CH4 efficiencies not read.")
add(NN, "HO2 + CH3O2 -> CH3OOH + O2", 3.8e-13, C=-780, src=IU2 % "HO2 + CH3O2", notes="Treated as the single channel to CH3OOH + O2, as listed.")
add(NN, "CH3O2 + CH3O2 -> CH3O + CH3O + O2", 7.4e-13, C=520, src=IU2 % "CH3O2 + CH3O2, channel (a)")
_kb = 1.0e-13 * math.exp(365 / 298.0) - 7.4e-13 * math.exp(-520 / 298.0)
add(NN, "CH3O2 + CH3O2 -> CH3OH + CH2O + O2", _kb, src=IU2 % "CH3O2 + CH3O2; overall minus channel (a) at 298 K, difference taken here",
    notes="Constant equal to the overall 1.0e-13 exp(365/T) minus channel (a) 7.4e-13 exp(-520/T) at 298 K; the two IUPAC expressions cross near 400 K, so no T dependence is given. Minor channels not separated.")

SN3 = "3 (neutral)"
add(NN, "C2H5 + C2H5 -> C2H6 + C2H4", 2.41e-12, src=SN % (SN3, "Baulch et al. 1992"), notes="300 K constant as tabulated; T dependence not read.")
add(NN, "CH3 + C2H5 -> C2H4 + CH4", 1.91e-12, src=SN % (SN3, "Baulch et al. 1992"), notes="300 K constant.")
add(NN, "H + C2H5 -> CH3 + CH3", 5.99e-11, src=SN % (SN3, "Baulch et al. 1992"), notes="300 K constant. GRI-Mech 3.0 gives this only as the reverse of 2CH3 <=> H + C2H5.")
add(NN, "CH3 + C2H3 -> C2H2 + CH4", 6.51e-13, src=SN % (SN3, "Tsang and Hampson 1986"), notes="300 K constant.")
add(NN, "C2H3 + C2H3 -> C2H4 + C2H2", 1.9e-12, src=SN % (SN3, "as cited in Snoeckx 2013"), notes="300 K constant.")
add(NN, "CH2 + CO2 -> CH2O + CO", 3.9e-14, src=SN % (SN3, "as cited in Snoeckx 2013"), notes="300 K constant.")
add(NN, "CH + CO2 -> CHO + CO", 9.68e-13, src=SN % (SN3, "Baulch et al. 2005"), notes="300 K constant. GRI-Mech 3.0 has 1.9e14 exp(-15792 cal/mol / RT), 10 orders lower at 300 K (notes.md C12).")
add(NN, "CH + CO2 -> CO + CO + H", 9.68e-13, src=SN % (SN3, "Baulch et al. 2005"), notes="300 K constant.")
add(TB, "H + CO + M -> CHO + M", 1.54e-34, 3, third="M", src=SN % (SN3, "Baulch et al. 1994"), notes="300 K constant; GRI-Mech gives only the reverse HCO + M (notes.md C13).")

# ================================================================== 5. GRI-Mech 3.0 neutral chemistry (verbatim subset, all species in the full set)
GRI_TXT = """#1
2O+M<=>O2+M                              1.200E+17   -1.000        .00
H2/ 2.40/ H2O/15.40/ CH4/ 2.00/ CO/ 1.75/ CO2/ 3.60/ C2H6/ 3.00/ AR/  .83/
#2
O+H+M<=>OH+M                             5.000E+17   -1.000        .00
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#3
O+H2<=>H+OH                              3.870E+04    2.700    6260.00
#4
O+HO2<=>OH+O2                            2.000E+13     .000        .00
#5
O+H2O2<=>OH+HO2                          9.630E+06    2.000    4000.00
#6
O+CH<=>H+CO                              5.700E+13     .000        .00
#7
O+CH2<=>H+HCO                            8.000E+13     .000        .00
#10
O+CH3<=>H+CH2O                           5.060E+13     .000        .00
#11
O+CH4<=>OH+CH3                           1.020E+09    1.500    8600.00
#12
O+CO(+M)<=>CO2(+M)                       1.800E+10     .000    2385.00
   LOW/ 6.020E+14     .000    3000.00/
H2/2.00/ O2/6.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/3.50/ C2H6/3.00/ AR/ .50/
#13
O+HCO<=>OH+CO                            3.000E+13     .000        .00
#14
O+HCO<=>H+CO2                            3.000E+13     .000        .00
#15
O+CH2O<=>OH+HCO                          3.900E+13     .000    3540.00
#16
O+CH2OH<=>OH+CH2O                        1.000E+13     .000        .00
#17
O+CH3O<=>OH+CH2O                         1.000E+13     .000        .00
#18
O+CH3OH<=>OH+CH2OH                       3.880E+05    2.500    3100.00
#19
O+CH3OH<=>OH+CH3O                        1.300E+05    2.500    5000.00
#20
O+C2H<=>CH+CO                            5.000E+13     .000        .00
#22
O+C2H2<=>OH+C2H                          4.600E+19   -1.410   28950.00
#23
O+C2H2<=>CO+CH2                          6.940E+06    2.000    1900.00
#25
O+C2H4<=>CH3+HCO                         1.250E+07    1.830     220.00
#26
O+C2H5<=>CH3+CH2O                        2.240E+13     .000        .00
#27
O+C2H6<=>OH+C2H5                         8.980E+07    1.920    5690.00
#31
O2+CO<=>O+CO2                            2.500E+12     .000   47800.00
#32
O2+CH2O<=>HO2+HCO                        1.000E+14     .000   40000.00
#33
H+O2+M<=>HO2+M                           2.800E+18    -.860        .00
O2/ .00/ H2O/ .00/ CO/ .75/ CO2/1.50/ C2H6/1.50/ N2/ .00/ AR/ .00/
#34
H+2O2<=>HO2+O2                           2.080E+19   -1.240        .00
#35
H+O2+H2O<=>HO2+H2O                       11.26E+18    -.760        .00
#38
H+O2<=>O+OH                              2.650E+16    -.6707  17041.00
#39
2H+M<=>H2+M                              1.000E+18   -1.000        .00
H2/ .00/ H2O/ .00/ CH4/2.00/ CO2/ .00/ C2H6/3.00/ AR/ .63/
#40
2H+H2<=>2H2                              9.000E+16    -.600        .00
#41
2H+H2O<=>H2+H2O                          6.000E+19   -1.250        .00
#42
2H+CO2<=>H2+CO2                          5.500E+20   -2.000        .00
#43
H+OH+M<=>H2O+M                           2.200E+22   -2.000        .00
H2/ .73/ H2O/3.65/ CH4/2.00/ C2H6/3.00/ AR/ .38/
#44
H+HO2<=>O+H2O                            3.970E+12     .000     671.00
#45
H+HO2<=>O2+H2                            4.480E+13     .000    1068.00
#46
H+HO2<=>2OH                              0.840E+14     .000     635.00
#47
H+H2O2<=>HO2+H2                          1.210E+07    2.000    5200.00
#48
H+H2O2<=>OH+H2O                          1.000E+13     .000    3600.00
#49
H+CH<=>C+H2                              1.650E+14     .000        .00
#50
H+CH2(+M)<=>CH3(+M)                      6.000E+14     .000        .00
     LOW  /  1.040E+26   -2.760   1600.00/
     TROE/   .5620  91.00  5836.00  8552.00/
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#52
H+CH3(+M)<=>CH4(+M)                      13.90E+15    -.534     536.00
     LOW  /  2.620E+33   -4.760   2440.00/
     TROE/   .7830   74.00  2941.00  6964.00 /
H2/2.00/ H2O/6.00/ CH4/3.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#53
H+CH4<=>CH3+H2                           6.600E+08    1.620   10840.00
#54
H+HCO(+M)<=>CH2O(+M)                     1.090E+12     .480    -260.00
     LOW  /  2.470E+24   -2.570    425.00/
     TROE/   .7824  271.00  2755.00  6570.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#55
H+HCO<=>H2+CO                            7.340E+13     .000        .00
#56
H+CH2O(+M)<=>CH2OH(+M)                   5.400E+11     .454    3600.00
     LOW  /  1.270E+32   -4.820   6530.00/
     TROE/   .7187  103.00  1291.00  4160.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/
#57
H+CH2O(+M)<=>CH3O(+M)                    5.400E+11     .454    2600.00
     LOW  /  2.200E+30   -4.800   5560.00/
     TROE/   .7580   94.00  1555.00  4200.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/
#58
H+CH2O<=>HCO+H2                          5.740E+07    1.900    2742.00
#59
H+CH2OH(+M)<=>CH3OH(+M)                  1.055E+12     .500      86.00
     LOW  /  4.360E+31   -4.650   5080.00/
     TROE/   .600  100.00  90000.0  10000.0 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/
#60
H+CH2OH<=>H2+CH2O                        2.000E+13     .000        .00
#61
H+CH2OH<=>OH+CH3                         1.650E+11     .650    -284.00
#63
H+CH3O(+M)<=>CH3OH(+M)                   2.430E+12     .515      50.00
     LOW  /  4.660E+41   -7.440   14080.0/
     TROE/   .700  100.00  90000.0 10000.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/
#64
H+CH3O<=>H+CH2OH                         4.150E+07    1.630    1924.00
#65
H+CH3O<=>H2+CH2O                         2.000E+13     .000        .00
#66
H+CH3O<=>OH+CH3                          1.500E+12     .500    -110.00
#68
H+CH3OH<=>CH2OH+H2                       1.700E+07    2.100    4870.00
#69
H+CH3OH<=>CH3O+H2                        4.200E+06    2.100    4870.00
#70
H+C2H(+M)<=>C2H2(+M)                     1.000E+17   -1.000        .00
     LOW  /  3.750E+33   -4.800   1900.00/
     TROE/   .6464  132.00  1315.00  5566.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#71
H+C2H2(+M)<=>C2H3(+M)                    5.600E+12     .000    2400.00
     LOW  /  3.800E+40   -7.270   7220.00/
     TROE/   .7507   98.50  1302.00  4167.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#72
H+C2H3(+M)<=>C2H4(+M)                    6.080E+12     .270     280.00
     LOW  /  1.400E+30   -3.860   3320.00/
     TROE/   .7820  207.50  2663.00  6095.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#73
H+C2H3<=>H2+C2H2                         3.000E+13     .000        .00
#74
H+C2H4(+M)<=>C2H5(+M)                    0.540E+12     .454    1820.00
     LOW  /  0.600E+42   -7.620   6970.00/
     TROE/   .9753  210.00   984.00  4374.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#75
H+C2H4<=>C2H3+H2                         1.325E+06    2.530   12240.00
#76
H+C2H5(+M)<=>C2H6(+M)                    5.210E+17    -.990    1580.00
     LOW  /  1.990E+41   -7.080   6685.00/
     TROE/   .8422  125.00  2219.00  6882.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#77
H+C2H5<=>H2+C2H4                         2.000E+12     .000        .00
#78
H+C2H6<=>C2H5+H2                         1.150E+08    1.900    7530.00
#83
H2+CO(+M)<=>CH2O(+M)                     4.300E+07    1.500   79600.00
     LOW  /  5.070E+27   -3.420  84350.00/
     TROE/   .9320  197.00  1540.00 10300.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#84
OH+H2<=>H+H2O                            2.160E+08    1.510    3430.00
#85
2OH(+M)<=>H2O2(+M)                       7.400E+13    -.370        .00
     LOW  /  2.300E+18    -.900  -1700.00/
     TROE/   .7346   94.00  1756.00  5182.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#86
2OH<=>O+H2O                              3.570E+04    2.400   -2110.00
#87
OH+HO2<=>O2+H2O                          1.450E+13     .000    -500.00
 DUPLICATE
#88
OH+H2O2<=>HO2+H2O                        2.000E+12     .000     427.00
 DUPLICATE
#89
OH+H2O2<=>HO2+H2O                        1.700E+18     .000   29410.00
 DUPLICATE
#90
OH+C<=>H+CO                              5.000E+13     .000        .00
#91
OH+CH<=>H+HCO                            3.000E+13     .000        .00
#92
OH+CH2<=>H+CH2O                          2.000E+13     .000        .00
#93
OH+CH2<=>CH+H2O                          1.130E+07    2.000    3000.00
#95
OH+CH3(+M)<=>CH3OH(+M)                   2.790E+18   -1.430    1330.00
     LOW  /  4.000E+36   -5.920   3140.00/
     TROE/   .4120  195.0  5900.00  6394.00/
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/
#96
OH+CH3<=>CH2+H2O                         5.600E+07    1.600    5420.00
#98
OH+CH4<=>CH3+H2O                         1.000E+08    1.600    3120.00
#99
OH+CO<=>H+CO2                            4.760E+07    1.228      70.00
#100
OH+HCO<=>H2O+CO                          5.000E+13     .000        .00
#101
OH+CH2O<=>HCO+H2O                        3.430E+09    1.180    -447.00
#102
OH+CH2OH<=>H2O+CH2O                      5.000E+12     .000        .00
#103
OH+CH3O<=>H2O+CH2O                       5.000E+12     .000        .00
#104
OH+CH3OH<=>CH2OH+H2O                     1.440E+06    2.000    -840.00
#105
OH+CH3OH<=>CH3O+H2O                      6.300E+06    2.000    1500.00
#109
OH+C2H2<=>C2H+H2O                        3.370E+07    2.000   14000.00
#110
OH+C2H2<=>CH3+CO                         4.830E-04    4.000   -2000.00
#111
OH+C2H3<=>H2O+C2H2                       5.000E+12     .000        .00
#112
OH+C2H4<=>C2H3+H2O                       3.600E+06    2.000    2500.00
#113
OH+C2H6<=>C2H5+H2O                       3.540E+06    2.120     870.00
#115
2HO2<=>O2+H2O2                           1.300E+11     .000   -1630.00
 DUPLICATE
#116
2HO2<=>O2+H2O2                           4.200E+14     .000   12000.00
 DUPLICATE
#117
HO2+CH2<=>OH+CH2O                        2.000E+13     .000        .00
#118
HO2+CH3<=>O2+CH4                         1.000E+12     .000        .00
#119
HO2+CH3<=>OH+CH3O                        3.780E+13     .000        .00
#120
HO2+CO<=>OH+CO2                          1.500E+14     .000   23600.00
#121
HO2+CH2O<=>HCO+H2O2                      5.600E+06    2.000   12000.00
#122
C+O2<=>O+CO                              5.800E+13     .000     576.00
#123
C+CH2<=>H+C2H                            5.000E+13     .000        .00
#124
C+CH3<=>H+C2H2                           5.000E+13     .000        .00
#125
CH+O2<=>O+HCO                            6.710E+13     .000        .00
#126
CH+H2<=>H+CH2                            1.080E+14     .000    3110.00
#127
CH+H2O<=>H+CH2O                          5.710E+12     .000    -755.00
#128
CH+CH2<=>H+C2H2                          4.000E+13     .000        .00
#129
CH+CH3<=>H+C2H3                          3.000E+13     .000        .00
#130
CH+CH4<=>H+C2H4                          6.000E+13     .000        .00
#132
CH+CO2<=>HCO+CO                          1.900E+14     .000   15792.00
#135
CH2+O2=>OH+H+CO                          5.000E+12     .000    1500.00
#136
CH2+H2<=>H+CH3                           5.000E+05    2.000    7230.00
#137
2CH2<=>H2+C2H2                           1.600E+15     .000   11944.00
#138
CH2+CH3<=>H+C2H4                         4.000E+13     .000        .00
#139
CH2+CH4<=>2CH3                           2.460E+06    2.000    8270.00
#155
CH3+O2<=>O+CH3O                          3.560E+13     .000   30480.00
#156
CH3+O2<=>OH+CH2O                         2.310E+12     .000   20315.00
#157
CH3+H2O2<=>HO2+CH4                       2.450E+04    2.470    5180.00
#158
2CH3(+M)<=>C2H6(+M)                      6.770E+16   -1.180     654.00
     LOW  /  3.400E+41   -7.030   2762.00/
     TROE/   .6190  73.20  1180.00  9999.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#159
2CH3<=>H+C2H5                            6.840E+12     .100   10600.00
#160
CH3+HCO<=>CH4+CO                         2.648E+13     .000        .00
#161
CH3+CH2O<=>HCO+CH4                       3.320E+03    2.810    5860.00
#162
CH3+CH3OH<=>CH2OH+CH4                    3.000E+07    1.500    9940.00
#163
CH3+CH3OH<=>CH3O+CH4                     1.000E+07    1.500    9940.00
#164
CH3+C2H4<=>C2H3+CH4                      2.270E+05    2.000    9200.00
#165
CH3+C2H6<=>C2H5+CH4                      6.140E+06    1.740   10450.00
#166
HCO+H2O<=>H+CO+H2O                       1.500E+18   -1.000   17000.00
#167
HCO+M<=>H+CO+M                           1.870E+17   -1.000   17000.00
H2/2.00/ H2O/ .00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/
#168
HCO+O2<=>HO2+CO                          13.45E+12     .000     400.00
#169
CH2OH+O2<=>HO2+CH2O                      1.800E+13     .000     900.00
#170
CH3O+O2<=>HO2+CH2O                       4.280E-13    7.600   -3530.00
#171
C2H+O2<=>HCO+CO                          1.000E+13     .000    -755.00
#172
C2H+H2<=>H+C2H2                          5.680E+10    0.900    1993.00
#173
C2H3+O2<=>HCO+CH2O                       4.580E+16   -1.390    1015.00
#174
C2H4(+M)<=>H2+C2H2(+M)                   8.000E+12     .440   86770.00
     LOW  /  1.580E+51   -9.300  97800.00/
     TROE/   .7345  180.00  1035.00  5417.00 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#175
C2H5+O2<=>HO2+C2H4                       8.400E+11     .000    3875.00
#284
O+CH3=>H+H2+CO                           3.370E+13     .000        .00
#287
OH+HO2<=>O2+H2O                          0.500E+16     .000   17330.00
  DUPLICATE
#288
OH+CH3=>H2+CH2O                          8.000E+09     .500   -1755.00
#289
CH+H2(+M)<=>CH3(+M)                      1.970E+12     .430    -370.00
   LOW/ 4.820E+25  -2.80  590.0 /
   TROE/ .578  122.0  2535.0  9365.0 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#290
CH2+O2=>2H+CO2                           5.800E+12     .000    1500.00
#291
CH2+O2<=>O+CH2O                          2.400E+12     .000    1500.00
#292
CH2+CH2=>2H+C2H2                         2.000E+14     .000   10989.00
#295
C2H3+O2<=>HO2+C2H2                       1.337E+06    1.610    -384.00
#312
CH3+C2H5(+M)<=>C3H8(+M)                  .9430E+13     .000       .00
     LOW/ 2.710E+74  -16.82  13065.0 /
     TROE/ .1527  291.0  2742.0  7748.0 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#313
O+C3H8<=>OH+C3H7                         1.930E+05    2.680   3716.00
#314
H+C3H8<=>C3H7+H2                         1.320E+06    2.540   6756.00
#315
OH+C3H8<=>C3H7+H2O                       3.160E+07    1.800    934.00
#316
C3H7+H2O2<=>HO2+C3H8                     3.780E+02    2.720   1500.00
#317
CH3+C3H8<=>C3H7+CH4                      0.903E+00    3.650   7154.00
#318
CH3+C2H4(+M)<=>C3H7(+M)                  2.550E+06    1.600   5700.00
      LOW/ 3.00E+63  -14.6  18170./
      TROE/ .1894  277.0  8748.0  7891.0 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#319
O+C3H7<=>C2H5+CH2O                       9.640E+13     .000       .00
#320
H+C3H7(+M)<=>C3H8(+M)                    3.613E+13     .000       .00
      LOW/ 4.420E+61  -13.545  11357.0/
      TROE/ .315  369.0  3285.0  6667.0 /
H2/2.00/ H2O/6.00/ CH4/2.00/ CO/1.50/ CO2/2.00/ C2H6/3.00/ AR/ .70/
#321
H+C3H7<=>CH3+C2H5                        4.060E+06    2.190    890.00
#322
OH+C3H7<=>C2H5+CH2OH                     2.410E+13     .000       .00
#323
HO2+C3H7<=>O2+C3H8                       2.550E+10    0.255   -943.00
#324
HO2+C3H7=>OH+C2H5+CH2O                   2.410E+13     .000       .00
#325
CH3+C3H7<=>2C2H5                         1.927E+13   -0.320       .00"""
GRI_MAP = {"HCO": "CHO"}


def _gsp(s):
    s = s.replace("(+M)", "").replace("+M", "")
    out = []
    for t in s.split("+"):
        m = re.match(r"^(\d*)(.+)$", t.strip())
        out += [GRI_MAP.get(m.group(2), m.group(2))] * int(m.group(1) or 1)
    return out


def _effs(lines):
    e = {}
    for l in lines:
        if "/" in l and not l.strip().startswith(("LOW", "TROE")):
            parts = [p.strip() for p in l.split("/")]
            for i in range(0, len(parts) - 1, 2):
                if parts[i]:
                    e[parts[i]] = float(parts[i + 1])
    return e


def _dG(reac, prod, T):
    return sum(g_rt(s if s != "CHO" else "HCO", T) for s in prod) - sum(g_rt(s if s != "CHO" else "HCO", T) for s in reac)


gri_blocks = []
for ln in GRI_TXT.strip("\n").split("\n"):
    if ln.startswith("#"):
        gri_blocks.append([int(ln[1:])])
    else:
        gri_blocks[-1].append(ln)

for blk in gri_blocks:
    num, head, aux = blk[0], blk[1].split(), blk[2:]
    eq, A, b, E = head[0], float(head[1]), float(head[2]), float(head[3])
    rev = "<=>" in eq
    l, r = eq.split("<=>") if rev else eq.split("=>")
    reac, prod = _gsp(l), _gsp(r)
    fo, tb = "(+M)" in eq, ("+M" in eq and "(+M)" not in eq)
    eff = _effs(aux)
    order = len(reac) + (1 if tb else 0)
    tag = "reaction %d, %s" % (num, eq)
    src = GR % tag
    if fo:
        lo = [x for x in aux if x.strip().startswith("LOW")][0].split("/")[1].split()
        tr = [x for x in aux if x.strip().startswith("TROE")]
        troe = [float(x) for x in tr[0].split("/")[1].split()] if tr else None
        hi, low = (A, b, E), tuple(float(x) for x in lo)
        kf = lambda T, hi=hi, low=low, troe=troe, eff=eff, nr=len(reac): float(troe_gri(np.array([T]), hi, low, troe, eff, nr)[0])
        rxn = " + ".join(reac) + " -> " + " + ".join(prod)
        if has(rxn, skip_gri=True):
            SKIPPED.append((rxn, "GRI " + tag, "a row from an evaluated or plasma source was kept instead"))
        else:
            falloff(rxn, hi, low, troe, eff, src, eq, len(reac))
    else:
        e_m = eff_mix(eff) if tb else 1.0
        kf = lambda T, A=A, b=b, E=E, order=order, e_m=e_m: e_m * A * T ** b * math.exp(-E / (RCAL * T)) / NA ** (order - 1) * 1e-6 ** (order - 1)
        rxn = " + ".join(reac + (["M"] if tb else [])) + " -> " + " + ".join(prod + (["M"] if tb else []))
        if has(rxn, skip_gri=True):
            SKIPPED.append((rxn, "GRI " + tag, "a row from an evaluated or plasma source was kept instead"))
        else:
            Am, bb, C = gri(A, b, E, order)
            third = ""
            if tb:
                third = "M"
                nt = "Collider efficiency %.3g of the CH4/CO2 feed (xCH4 = %.2f) folded into A; GRI efficiencies %s." % (
                    e_m, XCH4, " ".join("%s/%g" % kv for kv in eff.items()))
            else:
                nt = ""
                if len(reac) == 3:
                    third = [s for s in reac if s in prod][0] if any(s in prod for s in reac) else ""
            add(TB if (tb or len(reac) == 3) else NN, rxn, Am * e_m, order=order, b=bb, C=C, third=third, src=src,
                notes=(nt + " GRI-Mech 3.0 is optimised for combustion above about 1000 K; use near 300 K is an extrapolation (notes.md C14).").strip())
    if rev and _dG(reac, prod, 400.0) > 0:
        rrxn = " + ".join(prod + (["M"] if tb else [])) + " -> " + " + ".join(reac + (["M"] if tb else []))
        if has(rrxn):
            SKIPPED.append((rrxn, "reverse of GRI " + tag, "a row from an evaluated or plasma source was kept instead"))
        else:
            reverse_gri(rrxn, reac, prod, kf, order, GR % tag, eq, third="M" if tb else "",
                        A_note="Added because the forward direction is endergonic at 400 K.")

# ================================================================== 6. ion-ion neutralisation for pairs without a source
CATIONS = ["CH5p", "CH4p", "CH3p", "CH2p", "CHp", "Cp", "C2H6p", "C2H5p", "C2H4p", "C2H3p", "C2H2p", "CO2p", "COp", "O2p",
           "Hp", "H2p", "H3p", "H3Op", "C2O4p", "CO4p"]
ANIONS = ["Om", "OHm", "O2m", "O3m", "CO3m", "CO4m", "Hm"]
NEUT = {"CH5p": "CH4 + H", "CH4p": "CH4", "CH3p": "CH3", "CH2p": "CH2", "CHp": "CH", "Cp": "C", "C2H6p": "C2H6", "C2H5p": "C2H5",
        "C2H4p": "C2H4", "C2H3p": "C2H3", "C2H2p": "C2H2", "CO2p": "CO2", "COp": "CO", "O2p": "O2", "Hp": "H", "H2p": "H2",
        "H3p": "H2 + H", "H3Op": "H2O + H", "C2O4p": "CO2 + CO2", "CO4p": "CO2 + O2", "Om": "O", "OHm": "OH", "O2m": "O2",
        "O3m": "O3", "CO3m": "CO2 + O", "CO4m": "CO2 + O2", "Hm": "H"}


def _pair_done(c, a):
    for r in rows:
        if r["type"] == T_:
            continue
        L = side(r["reaction"].split(" -> ")[0])
        if c in L and a in L:
            return True
    return False


for c in CATIONS:
    for a in ANIONS:
        if not _pair_done(c, a):
            add(NN, "%s + %s -> %s + %s" % (c, a, NEUT[c], NEUT[a]), 7.51e-8, b=-0.5, st="A",
                src="Rate assigned by analogy to the UMIST RATE22 generic mutual-neutralisation estimate (Harada and Herbst 2008, doi:10.1086/590468)",
                notes="UNVERIFIED: no measured or tabulated value read for this pair; products are the neutralised partners, with the cluster or protonated ion split into its parent molecules. Needed so that no ion pair is left without a loss (notes.md section 8).")


# ================================================================== 7. species sets
CORE = """electron CH4 CO2 CH5p CH4p CH3p CH2p C2H5p C2H4p C2H3p C2H2p CO2p C2O4p O2p H3Op Om OHm O2m CO3m CO4m
H H2 C CH3 CH2 CH C2H6 C2H5 C2H4 C2H3 C2H2 C3H8 C3H7 CO O O1D O2 O3 OH H2O HO2 CHO CH2O CH3O CH2OH CH3OH""".split()
EXTRA = "CHp Cp C2H6p COp Hp H2p H3p CO4p O3m Hm C2H H2O2 CH3O2 CH3OOH".split()
FULL = CORE + EXTRA
BACKGROUND = ("CH4", "CO2")

# GRI-Mech 3.0 transport.dat: well depth eps/k [K], collision diameter sigma [Angstrom]
TRAN_TXT = """C                  0    71.400     3.298     0.000     0.000     0.000
C2H                1   209.000     4.100     0.000     0.000     2.500
C2H2               1   209.000     4.100     0.000     0.000     2.500
C2H3               2   209.000     4.100     0.000     0.000     1.000
C2H4               2   280.800     3.971     0.000     0.000     1.500
C2H5               2   252.300     4.302     0.000     0.000     1.500
C2H6               2   252.300     4.302     0.000     0.000     1.500
C3H7               2   266.800     4.982     0.000     0.000     1.000
C3H8               2   266.800     4.982     0.000     0.000     1.000
CH                 1    80.000     2.750     0.000     0.000     0.000
CH2                1   144.000     3.800     0.000     0.000     0.000
CH2O               2   498.000     3.590     0.000     0.000     2.000
CH2OH              2   417.000     3.690     1.700     0.000     2.000
CH3                1   144.000     3.800     0.000     0.000     0.000
CH3O               2   417.000     3.690     1.700     0.000     2.000
CH3OH              2   481.800     3.626     0.000     0.000     1.000
CH4                2   141.400     3.746     0.000     2.600    13.000
CO                 1    98.100     3.650     0.000     1.950     1.800
CO2                1   244.000     3.763     0.000     2.650     2.100
H                  0   145.000     2.050     0.000     0.000     0.000
H2                 1    38.000     2.920     0.000     0.790   280.000
H2O                2   572.400     2.605     1.844     0.000     4.000
H2O2               2   107.400     3.458     0.000     0.000     3.800
HCO                2   498.000     3.590     0.000     0.000     0.000
HO2                2   107.400     3.458     0.000     0.000     1.000
O                  0    80.000     2.750     0.000     0.000     0.000
O2                 1   107.400     3.458     0.000     1.600     3.800
OH                 1    80.000     2.750     0.000     0.000     0.000"""
LJ = {}
for ln in TRAN_TXT.strip("\n").split("\n"):
    f = ln.split()
    LJ[GRI_MAP.get(f[0], f[0])] = (float(f[2]), float(f[3]))
LJ_ANALOG = {"O1D": "O", "O3": "HO2", "CH3O2": "CH3O", "CH3OOH": "CH3OH"}   # no LJ parameters read for these
# static polarisabilities [Angstrom^3], NIST CCCBDB experimental list (Olney et al. 1997)
POL = {"CH4": 2.448, "CO2": 2.507}
AMU = {"C": 12.011, "H": 1.008, "O": 15.999}
ME_AMU = 5.48579909e-4


def composition(name):
    if name == "electron":
        return {}, -1
    if name == "O1D":
        return {"O": 1}, 0
    q = 1 if name.endswith("p") else (-1 if name.endswith("m") else 0)
    base = name[:-1] if q else name
    comp = {}
    for el, n in re.findall(r"([CHO])(\d*)", base):
        comp[el] = comp.get(el, 0) + int(n or 1)
    assert "".join(re.findall(r"[CHO]\d*", base)) == base, name
    return comp, q


def mass(name):
    comp, q = composition(name)
    return sum(AMU[e] * n for e, n in comp.items()) - q * ME_AMU if name != "electron" else ME_AMU


def omega_d(Ts):
    """Neufeld et al. 1972 fit of the (1,1) collision integral, as quoted by De Bie et al. 2011."""
    return 1.06036 / Ts ** 0.15610 + 0.19300 / math.exp(0.47635 * Ts) + 1.03587 / math.exp(1.52996 * Ts) + 1.76474 / math.exp(3.89411 * Ts)


def d_binary(sp, gas, T=300.0, p=101325.0):
    e1, s1 = LJ[LJ_ANALOG.get(sp, sp)]
    e2, s2 = LJ[gas]
    eps, sig = math.sqrt(e1 * e2), 0.5 * (s1 + s2) * 1e-10
    mu = mass(sp) * mass(gas) / (mass(sp) + mass(gas)) * 1.66053907e-27
    return 3.0 / 16.0 * math.sqrt(2 * math.pi * KB * T / mu) * KB * T / (p * math.pi * sig ** 2 * omega_d(T / eps))


def k_langevin(sp, gas, T=300.0, p=101325.0):
    """Polarisation-limit mobility K0 = 13.876 / sqrt(alpha mu) cm2/(V s) at 273.15 K and 1 atm (McDaniel and Mason), scaled to N(T, p)."""
    mu = mass(sp) * mass(gas) / (mass(sp) + mass(gas))
    K0 = 13.876 / math.sqrt(POL[gas] * mu) * 1e-4
    return K0 * (101325.0 / (KB * 273.15)) / (p / (KB * T))


def blanc(f, sp):
    """Blanc's law in the CH4/CO2 parent gas at the reference composition."""
    return 1.0 / (XCH4 / f(sp, "CH4") + XCO2 / f(sp, "CO2")) if 0 < XCH4 < 1 else f(sp, "CH4" if XCH4 >= 1 else "CO2")


# ================================================================== 8. write files
FIELDS = ["id", "type", "reaction", "A_SI", "b", "C_K", "temperature_variable", "third_body", "energy_loss_eV", "lxcat_process",
          "branching", "source", "status", "notes"]


def species_of(rxn):
    return {s for part in rxn.split(" -> ") for s in side(part)}


def write(fname, keep):
    sel = [r for r in rows if species_of(r["reaction"]) <= set(keep)]
    with open(os.path.join(HERE, fname), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for i, r in enumerate(sel, 1):
            w.writerow(dict(r, id="R%03d" % i))
    used = set().union(*[species_of(r["reaction"]) for r in sel])
    missing = used - set(keep)
    unused = set(keep) - used
    from collections import Counter
    c = Counter(r["type"] for r in sel)
    s = Counter(r["status"] for r in sel)
    print("%s: %d reactions, %d species; types %s; status %s; unused species %s; missing %s"
          % (fname, len(sel), len(keep), dict(c), dict(s), sorted(unused), sorted(missing)))
    return sel


ALL_USED = set().union(*[species_of(r["reaction"]) for r in rows])
stray = ALL_USED - set(FULL)
print("rows generated: %d; species in rows outside FULL (rows dropped from both files): %s" % (len(rows), sorted(stray)))
write("mechanism_full.csv", FULL)
write("mechanism_core.csv", CORE)

with open(os.path.join(HERE, "species.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["name", "charge", "mass_amu", "composition", "role", "D_m2s", "mu_m2Vs", "source", "notes"])
    for sp in FULL:
        comp, q = composition(sp)
        cs = " ".join("%s:%d" % (e, comp[e]) for e in "CHO" if e in comp)
        role = "background" if sp in BACKGROUND else "solved"
        level = "core" if sp in CORE else "full only"
        D = mu = ""
        notes = level + "."
        if sp == "electron":
            src = "D and mu from the Boltzmann solver (BOLSIG+ or LoKI-B) with the LXCat sets of notes.md section 4"
        elif q == 0:
            D = "%.4e" % blanc(d_binary, sp)
            src = ("Chapman-Enskog with Neufeld collision integral; LJ parameters GRI-Mech 3.0 transport.dat%s; Blanc's law"
                   % (" (analog %s)" % LJ_ANALOG[sp] if sp in LJ_ANALOG else ""))
            if sp in LJ_ANALOG:
                notes += " LJ parameters of %s used by analogy, none read for %s." % (LJ_ANALOG[sp], sp)
            if sp in BACKGROUND:
                notes += " Background gas; D is the self- or binary diffusion in the 1:1 mixture and is not used for the parent gas itself."
        else:
            m = blanc(k_langevin, sp)
            mu = "%.4e" % m
            D = "%.4e" % (m * KB * 300.0 / 1.602176634e-19)
            src = "Langevin polarisation limit K0 = 13.876/sqrt(alpha mu) (McDaniel and Mason 1973), alpha from NIST CCCBDB; Blanc's law; D from Einstein relation at 300 K"
            notes += " Low-field estimate; measured mobilities of CH5+, CO2+ or O- in CH4/CO2 were not read."
        if 0 < XCH4 < 1:
            notes += " Parent gas CH4/CO2 with xCH4 = %.2f." % XCH4
        w.writerow([sp, q, "%.5g" % mass(sp), cs, role, D, mu, src, notes])

print("\nRows skipped in favour of a higher-priority source or for validity:")
for s in SKIPPED:
    print("  %s | %s | %s" % s)
