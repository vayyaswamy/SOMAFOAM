"""make_tables.py TRANSPORT LXCAT: Boltzmann tables of the air_ozone_nox set from an electronBoltzmann (SOMAFOAM) transport file.

TRANSPORT  air_Phelps_transport.dat written by electronBoltzmann for dry air (N2 79 %, O2 21 %, Phelps set, two-term,
           ionization as an energy loss, Tg 300 K): columns E/N, mean energy, Te, muN, DN, muEpsN, DEpsN, k_0 ... k_n-1
           with one rate column per process of the LXCat file, in file order
LXCAT      the Phelps N2/O2 file the transport file was made from (lxcat/air_Phelps.txt)

Writes ../boltzmann/electrons.dat (E/N, mean energy, muN, DN) and ../boltzmann/rates/<id>.dat (E/N, mean energy, k) for
every electron_table row of ../mechanism.csv, with the branching of the row applied, and in addition
  R024  e + O3: 10 x the sum of the O2 dissociation rates (6.0, 8.4, 9.97 eV), Kossyi's estimate, because O3 is not in
        the Phelps file (as chemistry/conv_mech.py)
  R025  N2 energy loss: sum of k_j dE_j [eV m3/s] over every N2 excitation and partial ionization not represented by
        another row; the row's energy loss is then 1 eV
  R026  the same for O2
These are the tables chemistry/conv_mech.py of the DBD study wrote into each case (rate_<id>, rate_lossN2, rate_lossO2).
"""
import csv, os, re, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(H, "..")
sys.path.insert(0, os.path.join(H, "../../../../scripts")); from plasmachem import boltz2t as b
tr, lx = sys.argv[1], sys.argv[2]
P = b.read_lxcat(lx, ("N2", "O2")); T = np.loadtxt(tr); assert T.shape[1] - 7 == len(P), (T.shape, len(P))
T = T[np.argsort(T[:, 2], kind="stable")]; keep = [0]
for i in range(1, len(T)):
    if T[i, 2] > T[keep[-1], 2]*(1 + 1e-9): keep.append(i)
T = T[keep]; EN, mean = T[:, 0], T[:, 1]; k = lambda j: T[:, 7 + j]
norm = lambda s: re.sub(r"\s+", "", s)
def idx(label):
    m = [j for j, p in enumerate(P) if norm(p["process"]) == norm(label)]; assert len(m) == 1, (label, m); return m[0]
out = os.path.join(S, "boltzmann"); os.makedirs(out + "/rates", exist_ok=True)
hdr = "E/N[Td] mean_energy[eV] %s  (electronBoltzmann, dry air N2 0.79 O2 0.21, Phelps, Tg 300 K; " + os.path.basename(tr) + ")"
np.savetxt(out + "/electrons.dat", np.c_[EN, mean, T[:, 3], T[:, 4]], fmt="%.10e", header=hdr % "muN[1/(V m s)] DN[1/(m s)]")
def save(rid, v, unit="k[m3/s]"):
    np.savetxt(out + "/rates/%s.dat" % rid, np.c_[EN, mean, v], fmt="%.10e", header=hdr % unit)
rows = list(csv.DictReader(open(os.path.join(S, "mechanism.csv")))); explicit = set()
for r in rows:
    if r["type"] != "electron_table" or r["use"].startswith("omit") or r["use"] == "loss" or r["id"] == "R024": continue
    j = idx(r["lxcat_process"]); explicit.add(j); save(r["id"], float(r["branching"] or 1)*k(j))
diss = [idx("E + O2 -> E + O2(%s), Excitation" % e) for e in ("6.0eV", "8.4eV", "9.97eV")]
save("R024", 10*sum(k(j) for j in diss))
for rid, gas in (("R025", "N2"), ("R026", "O2")):
    js = [j for j, p in enumerate(P) if p["target"] == gas and j not in explicit and
          (p["type"] == "EXCITATION" or (p["type"] == "IONIZATION" and "B2" in p["process"].upper()))]
    print(rid, gas, "energy loss of:", "; ".join(P[j]["process"] for j in js))
    save(rid, sum(k(j)*P[j]["param"] for j in js), "k*dE[eV m3/s]")
print("wrote", out, len(EN), "points")
