"""make_tables.py [Tv010=300] [out=boltzmann/co2_T300.npz]: EEDFs of pure CO2 with boltz2t.py (IST-Lisbon CO2 set,
growth on, equal sharing, (010) superelastic with a Boltzmann population of the bending level at Tv010) on a log grid of
E/N, and the rate coefficients of every process of the IST-Lisbon CO2, CO, O2 and O sets and of e + O3 evaluated with
those EEDFs (trace targets: CO, O2, O, O3 do not enter the EEDF).

Output npz: EN [Td], mean [eV], muN, DN [1/(m V s), 1/(m s)], nuN [m3/s], Pel [eV m3/s], Pfield, u_k (energy grid of each
EEDF is stored as u and F0 arrays per point), and k[label] for every process (labels '<file>|<PROCESS line>').
"""
import os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import boltz2t as b
D = H + "/../lxcat/"
opt = dict(kv.split("=", 1) for kv in sys.argv[1:])
Tv = float(opt.get("Tv010", "300")); out = opt.get("out", H + "/../boltzmann/co2_T%g.npz" % Tv)
co2 = b.read_lxcat(D + "IST-Lisbon_CO2.txt")
x010 = 2*np.exp(-0.083/(b.KB*Tv/b.QE)); x020 = 0  # population of CO2(010) relative to CO2 (g = 2), single level kept
pz = 1 + x010   # fraction of CO2 molecules in 000 and 010 (higher levels neglected in the EEDF)
# as LoKI-B: every non-elastic process of the file starts from CO2(000), whose fraction is 1/pz, and the superelastic of the
# (010) excitation acts with the population x010/pz; the elastic process acts on all CO2 (check/verify/compare_lokib.py)
for p in co2:
    if p["type"] not in ("ELASTIC", "EFFECTIVE"): p["target"] = "CO2_000"
pops = {("CO2_000", "CO2(v=010)"): x010}
fr = dict(CO2=1.0, CO2_000=1/pz)
trace = []
for f, tg in (("IST-Lisbon_CO.txt", None), ("IST-Lisbon_CO_extra.txt", None), ("IST-Lisbon_O2.txt", None), ("IST-Lisbon_O.txt", None),
              ("IST-Lisbon_CO2_extra.txt", None)):
    trace += [p for p in b.read_lxcat(D + f) if p["type"] not in ("ELASTIC", "EFFECTIVE")]
o3 = D + "../../ozone_O2N2/lxcat/IST-Lisbon_O3_extra.txt"
trace += [p for p in b.read_lxcat(o3) if p["type"] not in ("ELASTIC", "EFFECTIVE")]
EN = np.logspace(np.log10(0.3), np.log10(3000), 121)
res = dict(EN=EN, mean=[], muN=[], DN=[], nuN=[], Pel=[], Pfield=[], umax=[]); K = {}; U, F = [], []
for e in EN:
    s = b.solve(co2, fr, e, Tg=300.0, pops=pops, ncell=1000, growth=True, share=True)
    for k in ("mean", "muN", "DN", "nuN", "Pel", "Pfield", "umax"): res[k].append(s[k])
    for q in s["rates"]:
        lab = "CO2|" + q["proc"]["process"] + ("|sup" if q["kind"] == "sup" else "")
        K.setdefault(lab, []).append(q["k"])
    # trace targets with the same EEDF
    u, F0 = s["u"], s["F0"]; du = u[1] - u[0]
    for p in trace:
        sig = np.interp(u, p["E"], p["s"], left=0, right=p["s"][-1])
        K.setdefault(os.path.basename(p["file"]) + "|" + p["process"], []).append(b.GAM*np.sum(u*sig*F0)*du)
    U.append(u); F.append(F0)
    print("E/N %8.3g Td  mean %7.4f eV  muN %.4e  alpha_eff/N %.3e m2" % (e, s["mean"], s["muN"], s["nuN"]/(s["muN"]*e*1e-21)), flush=True)
np.savez(out, **{k: np.array(v) for k, v in res.items()}, labels=np.array(list(K)), k=np.array([K[l] for l in K]),
         x010=x010, Tv010=Tv, u=np.array(U, dtype=object), F0=np.array(F, dtype=object))
print("wrote", out, len(K), "processes")
