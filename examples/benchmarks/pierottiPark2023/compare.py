"""O3 and NO2 of a finished run (cellProbe) against the Park-model curves of Fig. 5 of Pierotti et al. (2023),
fig5_model.dat. Prints the peak of O3, the time O3 falls below 1e15 cm-3, NO2 at 150 s and 230 s, and the largest
difference over the run relative to the peak of each curve; writes compare.png if matplotlib is present.
Usage: python3 compare.py CASE"""
import os, sys
import numpy as np


def probe(case, field):
    base = os.path.join(case, "cellProbe")
    starts = sorted((d for d in (os.listdir(base) if os.path.isdir(base) else [])
                     if os.path.isfile(os.path.join(base, d, field))), key=float)
    rows = None
    for d in starts:
        a = np.loadtxt(os.path.join(base, d, field), comments="#", ndmin=2)
        rows = a if rows is None else np.vstack([rows[rows[:, 0] < float(d)], a])
    return rows


here = os.path.dirname(os.path.abspath(__file__))
case = sys.argv[1] if len(sys.argv) > 1 else "."
ref = np.loadtxt(os.path.join(here, "fig5_model.dat"))
t = ref[:, 0]
model = {}
for k, s in ((1, "O3"), (2, "NO2")):
    a = probe(case, "N_" + s)
    model[s] = np.interp(t, a[:, 0], a[:, 1]*1e-6)
    pk = ref[:, k].max()
    d = np.abs(model[s] - ref[:, k])
    print("%-4s largest difference %.3g cm-3 = %.1f %% of the paper's peak %.3g, at t = %g s"
          % (s, d.max(), 100*d.max()/pk, pk, t[d.argmax()]))
o3, o3r = model["O3"], ref[:, 1]
print("O3 peak: run %.3g cm-3 at %g s, paper %.3g cm-3 at %g s" % (o3.max(), t[o3.argmax()], o3r.max(), t[o3r.argmax()]))
below = lambda y: t[np.argmax((y < 1e15) & (t > t[y.argmax()]))]
print("O3 below 1e15 cm-3: run %g s, paper %g s" % (below(o3), below(o3r)))
for tt in (150, 230):
    i = np.argmin(abs(t - tt))
    print("NO2 at %g s: run %.3g cm-3, paper %.3g cm-3" % (tt, model["NO2"][i], ref[i, 2]))
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5, 3.4))
    for k, s, c in ((1, "O3", "#2a6fdb"), (2, "NO2", "#d9541a")):
        ax.plot(t, ref[:, k], color=c, lw=3, alpha=0.35, label="%s, Pierotti et al. Fig. 5" % s)
        ax.plot(t, model[s], color=c, lw=1.2, label="%s, somaFoam" % s)
    ax.set_xlabel("Time [s]"); ax.set_ylabel("n [cm$^{-3}$]"); ax.legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(case, "compare.png"), dpi=150)
    print("wrote", os.path.join(case, "compare.png"))
except ImportError:
    pass
