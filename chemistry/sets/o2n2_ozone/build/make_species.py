"""Build species.csv for the O2/N2 ozone mechanism.

Neutral diffusion coefficients: Chapman-Enskog first approximation (Hirschfelder, Curtiss & Bird),
D_AB = 3/16 sqrt(2 pi (kT)^3 / mu_AB) / (p pi sigma_AB^2 Omega11*(T*)), with the Neufeld et al. (1972)
fit for Omega11*, sigma_AB = (sigma_A + sigma_B)/2 and eps_AB = sqrt(eps_A eps_B).
Lennard-Jones parameters are those of the CHEMKIN transport database (Kee et al. 2000) as distributed in
LoKI-GM Input/Databases/lennardJonesDistance.txt and lennardJonesDepth.txt. Electronically excited states
take the parameters of their ground state, as in Dias et al. 2023. Evaluated at 300 K and 101325 Pa;
D_m2s is for the species in O2 (parent gas), the value in N2 is given in the notes.

Ion mobilities: Ellis et al. 1976 ADNDT 17 177 low-field reduced mobilities K0 (273.16 K, 1 atm) in O2 as
distributed in LoKI-GM Input/Databases/IonMobilities; converted to 300 K, 1 atm by mu = K0 (300/273.16).
"""
import csv, math, sys

kB = 1.380649e-23; amu = 1.66053907e-27; p = 101325.0; T = 300.0
LJ = {"O": (2.750, 80.0), "O2": (3.458, 107.4), "O3": (4.100, 180.0), "N": (3.298, 71.4), "N2": (3.621, 97.53),
      "NO": (3.621, 97.53), "NO2": (3.500, 200.0), "N2O": (3.828, 232.4)}
mass = {"O": 15.999, "N": 14.007}
me_amu = 5.48579909e-4


def omega11(Ts):
    return 1.06036 / Ts ** 0.15610 + 0.19300 / math.exp(0.47635 * Ts) + 1.03587 / math.exp(1.52996 * Ts) + 1.76474 / math.exp(3.89411 * Ts)


def D(a, ma, b, mb):
    sa, ea = LJ[a]; sb, eb = LJ[b]
    s = 0.5 * (sa + sb) * 1e-10; e = math.sqrt(ea * eb)
    mu = ma * mb / (ma + mb) * amu
    return 3.0 / 16.0 * math.sqrt(2 * math.pi * (kB * T) ** 3 / mu) / (p * math.pi * s ** 2 * omega11(T / e))


def parse(c):
    return {k: int(v) for k, v in (x.split(":") for x in c.split())} if c else {}


K0 = {"O2p": 2.23e-4, "O2m": 2.17e-4, "O3m": 2.56e-4, "Om": 3.20e-4}   # m2/(V s) at 273.16 K, 1 atm, in O2
# name, charge, composition, role, LJ proxy, notes
S = [
    ("O2", 0, "O:2", "background", "O2", "Parent gas; density = x(O2) N. Self-diffusion given. In O2-rich ozonisers O3 can reach several % and O2 depletion should then be accounted."),
    ("N2", 0, "N:2", "background", "N2", "Second background gas; density = (1 - x(O2)) N; zero in pure O2."),
    ("electron", -1, "", "solved", None, "Transport from the Boltzmann solver (LXCat set in lxcat/)."),
    ("O2p", 1, "O:2", "solved", None, ""),
    ("O4p", 1, "O:4", "solved", None, "Mobility not verified this session; leave to model default."),
    ("N2p", 1, "N:2", "solved", None, "Mobility not verified this session."),
    ("N4p", 1, "N:4", "solved", None, "Mobility not verified this session."),
    ("O2pN2", 1, "N:2 O:2", "solved", None, "Mobility not verified this session."),
    ("Om", -1, "O:1", "solved", None, ""),
    ("O2m", -1, "O:2", "solved", None, ""),
    ("O3m", -1, "O:3", "solved", None, ""),
    ("O4m", -1, "O:4", "solved", None, "Mobility not verified this session."),
    ("O", 0, "O:1", "solved", "O", "O(3P)."),
    ("O1D", 0, "O:1", "solved", "O", "O(1D); ground-state LJ parameters."),
    ("O2a", 0, "O:2", "solved", "O2", "O2(a1Delta_g); ground-state LJ parameters."),
    ("O2b", 0, "O:2", "solved", "O2", "O2(b1Sigma_g+); ground-state LJ parameters."),
    ("O3", 0, "O:3", "solved", "O3", "Ground-state ozone; vibrationally excited O3* lumped (notes.md sec. 3)."),
    ("N2A", 0, "N:2", "solved", "N2", "N2(A3Sigma_u+); ground-state LJ parameters."),
    ("N2B", 0, "N:2", "solved", "N2", "N2(B3Pi_g)."),
    ("N2ap", 0, "N:2", "solved", "N2", "N2(a'1Sigma_u-)."),
    ("N2C", 0, "N:2", "solved", "N2", "N2(C3Pi_u)."),
    ("N", 0, "N:1", "solved", "N", "N(4S)."),
    ("N2D", 0, "N:1", "solved", "N", "N(2D), N(2P) lumped."),
    ("NO", 0, "N:1 O:1", "solved", "NO", ""),
    ("NO2", 0, "N:1 O:2", "solved", "NO2", ""),
    ("NO3", 0, "N:1 O:3", "solved", None, "No LJ parameters in the CHEMKIN/LoKI database; D not given."),
    ("N2O", 0, "N:2 O:1", "solved", "N2O", ""),
    ("N2O5", 0, "N:2 O:5", "solved", None, "No LJ parameters in the CHEMKIN/LoKI database; D not given."),
]
out = sys.argv[1]
with open(out, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["name", "charge", "mass_amu", "composition", "role", "D_m2s", "mu_m2Vs", "source", "notes"])
    for name, q, comp, role, lj, note in S:
        m = sum(mass[k] * v for k, v in parse(comp).items()) - q * me_amu if name != "electron" else me_amu
        Dv = mu = ""; src = []
        if lj:
            mO2 = 2 * mass["O"]; mN2 = 2 * mass["N"]
            Dv = "%.3e" % D(lj, m, "O2", mO2)
            note = (note + " " if note else "") + "D in N2 = %.3e m2/s." % D(lj, m, "N2", mN2)
            src.append("D: Chapman-Enskog with CHEMKIN LJ parameters via LoKI-GM Databases")
        if name in K0:
            mu = "%.3e" % (K0[name] * T / 273.16)
            src.append("mu: Ellis et al. 1976 ADNDT 17 177 low-field K0 = %.2f cm2/Vs in O2, via LoKI-GM Databases/IonMobilities" % (K0[name] * 1e4))
            note = (note + " " if note else "") + "Mobility is for O2 parent gas; use Blanc's law for O2/N2 mixtures."
        w.writerow([name, q, "%.4f" % m, comp, role, Dv, mu, "; ".join(src), note])
print("species written:", len(S))
