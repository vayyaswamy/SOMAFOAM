"""make_tables.py: two-term EEDFs of pure CO2 at Tg = 210 K for the Wang et al. 2022 (Vacuum 203 111200) mechanism.

Settings, chosen to follow BOLSIG+ defaults because the paper states BOLSIG+ but not its settings (notes.md, section 5):
  cross sections   lxcat/IST-Lisbon_CO2.txt (the full IST-Lisbon CO2 set, 17 processes)
  gas              pure CO2, every process acting on the whole CO2 density (BOLSIG+ convention, no ground-state depletion)
  superelastic     (010) -> (000) only, the one process marked '<->', with the Boltzmann population of the (010) level at
                   Tg relative to CO2, x010 = 2 exp(-0.083 eV / kB Tg) = 0.0204 at 210 K
  growth           temporal, equal energy sharing in ionization
  grid             1000 uniform energy cells, upper energy chosen automatically by boltz2t.solve
  E/N              101 values from 0.3 to 3000 Td on a logarithmic grid

Output boltzmann/co2_T210.npz: EN [Td], mean [eV], muN, DN, nuN, Pel, the EEDF on its grid per point (u, F0) and the
rate coefficient [m3/s] of every IST-Lisbon CO, O2 process evaluated on these EEDFs as trace targets.
Run time about 2.5 min on one core.
"""
import os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import boltz2t as b

TG = 210.0
D = H + "/../lxcat/"
co2 = b.read_lxcat(D + "IST-Lisbon_CO2.txt")
x010 = 2*np.exp(-0.083/(b.KB*TG/b.QE))
pops = {("CO2", "CO2(v=010)"): x010}
trace = []
for f in ("IST-Lisbon_CO.txt", "IST-Lisbon_O2.txt"):
    trace += [p for p in b.read_lxcat(D + f) if p["type"] not in ("ELASTIC", "EFFECTIVE")]
EN = np.logspace(np.log10(0.3), np.log10(3000), 101)
res = dict(EN=EN, mean=[], muN=[], DN=[], nuN=[], Pel=[]); K = {}; U, F = [], []
for e in EN:
    s = b.solve(co2, {"CO2": 1.0}, e, Tg=TG, pops=pops, ncell=1000, growth=True, share=True)
    for k in ("mean", "muN", "DN", "nuN", "Pel"): res[k].append(s[k])
    for q in s["rates"]:
        K.setdefault("CO2|" + q["proc"]["process"] + ("|sup" if q["kind"] == "sup" else ""), []).append(q["k"])
    u, F0 = s["u"], s["F0"]; du = u[1] - u[0]
    for p in trace:
        sig = np.interp(u, p["E"], p["s"], left=0, right=p["s"][-1])
        K.setdefault(os.path.basename(p["file"]) + "|" + p["process"], []).append(b.GAM*np.sum(u*sig*F0)*du)
    U.append(u); F.append(F0)
    print("E/N %9.4g Td  mean %8.4f eV  muN %.4e" % (e, s["mean"], s["muN"]), flush=True)
out = H + "/../boltzmann/co2_T210.npz"
np.savez(out, **{k: np.array(v) for k, v in res.items()}, labels=np.array(list(K)), k=np.array([K[l] for l in K]),
         x010=x010, Tg=TG, u=np.array(U, dtype=object), F0=np.array(F, dtype=object))
print("wrote", out, len(K), "processes, x010 = %.5f" % x010)
