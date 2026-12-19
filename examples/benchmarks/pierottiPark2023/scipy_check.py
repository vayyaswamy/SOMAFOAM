"""Independent solution of the Park model with scipy (BDF), from chemistry/sets/sdbd_park/mechanism.csv in SI units,
with O, N2(A) and O2(a) fixed and N2(v > 12) from the formula of Pierotti et al. (eqs. 2-3) evaluated directly, not
from N2v.dat. Writes scipy.dat (t [s], O3, NO, NO2, N2O5 [cm-3]) and, with a run directory, prints the largest
difference of somaFoam from it relative to the peak of each species.  Usage: python3 scipy_check.py [CASE]"""
import csv, math, os, sys
import numpy as np
from scipy.integrate import solve_ivp

here = os.path.dirname(os.path.abspath(__file__))
mech = os.path.join(here, "..", "..", "..", "chemistry", "sets", "sdbd_park", "mechanism.csv")
Tg, N = 300.0, 102717/(1.380649e-23*300.0)
bg = {"N2": 0.790323*N, "O2": 0.209677*N}
fixed = {"O": 2.5e16, "N2A": 5e16, "O2a": 1e17}
Tv0, tau, E, kB = 4220.0, 7.8, 12*0.29, 8.617333262e-5
n2v = lambda t: bg["N2"]*math.exp(-E/(kB*(Tg + Tv0*(1 - math.exp(-t/tau)))))
rows = [r for r in csv.DictReader(open(mech)) if r["type"] == "neutral"]
sp = sorted({s for r in rows for s in r["reaction"].replace("->", "+").split(" + ")} - {"M", "N2", "O2", "N2v"} - set(fixed))
ix = {s: i for i, s in enumerate(sp)}
R = []
for r in rows:
    L, P = [[x.strip() for x in s.split(" + ")] for s in r["reaction"].split("->")]
    k = float(r["A_SI"])*(Tg/300)**float(r["b"] or 0)*math.exp(-float(r["C_K"] or 0)/Tg)
    if "M" in L:
        L.remove("M"); P.remove("M"); k *= N
    R.append((k, L, P))


def dens(y, t):
    d = dict(bg, **fixed); d["N2v"] = n2v(t)
    d.update({s: max(y[ix[s]], 0.0) for s in sp})
    return d


def f(t, y):
    d = dens(y, t); out = np.zeros(len(sp))
    for k, L, P in R:
        w = k*np.prod([d[s] for s in L])
        for s in L:
            if s in ix: out[ix[s]] -= w
        for s in P:
            if s in ix: out[ix[s]] += w
    return out


y0 = np.full(len(sp), 1e10)                    # as the case: every solved neutral starts at 1e10 m-3
tt = np.arange(0, 230.001, 0.5)
sol = solve_ivp(f, (0, 230), y0, method="BDF", t_eval=tt, rtol=1e-8, atol=1e4, first_step=1e-6)
keep = ("O3", "NO", "NO2", "N2O5")
with open("scipy.dat", "w") as fh:
    fh.write("# Park model, scipy BDF rtol 1e-8 (scipy_check.py); t [s], %s [cm-3]\n" % ", ".join(keep))
    for j, t in enumerate(sol.t):
        fh.write("%g %s\n" % (t, " ".join("%.6e" % (sol.y[ix[s], j]*1e-6) for s in keep)))
print("scipy: %s, %d points; O3 peak %.4g cm-3 at %g s" % (sol.message, len(sol.t), sol.y[ix["O3"]].max()*1e-6,
                                                           sol.t[sol.y[ix["O3"]].argmax()]))
if len(sys.argv) > 1:
    sys.argv = sys.argv[:2]
    src = open(os.path.join(here, "compare.py")).read()
    probe_src = src[src.index("def probe"):src.index("here = ")]
    exec(probe_src)
    for s in keep:
        a = probe(sys.argv[1], "N_" + s)
        m = np.interp(sol.t, a[:, 0], a[:, 1])
        ref = sol.y[ix[s]]
        print("%-5s somaFoam against scipy: largest difference %.2e of the peak %.4g cm-3" % (
            s, np.abs(m - ref).max()/ref.max(), ref.max()*1e-6))
