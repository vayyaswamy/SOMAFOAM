"""Gas densities of a finished run (cellProbe, over its restarts) at the last pulse against the values stated in the text of
Lietz and Kushner (2016), J. Phys. D 49 425204, base case after 5000 pulses. Usage: python3 compare.py CASE"""
import os, sys
import numpy as np


def probe(case, field):
    """History of cellProbe/<start>/<field> joined over the restarts of a run: each later start replaces what the
    earlier segments wrote from its start time on. Returns an array of rows (t, value) or None."""
    base = os.path.join(case, "cellProbe")
    starts = sorted((d for d in (os.listdir(base) if os.path.isdir(base) else [])
                     if os.path.isfile(os.path.join(base, d, field))), key=float)
    rows = None
    for d in starts:
        a = np.loadtxt(os.path.join(base, d, field), comments="#", ndmin=2)
        rows = a if rows is None else np.vstack([rows[rows[:, 0] < float(d)], a])
    return rows

# [cm-3] stated in the text: O3 p. 17 (base case without PG), NO2 and HNO2 p. 12, H2O2 and HO2NO2 p. 11-12
PAPER = {"O3": (1.7e17, "p. 17, maximum over time; Fig. 8 gives about 1e17 at 10 s"), "NO2": (1e14, "p. 12, maximum"), "HNO2": (1e14, "p. 12"),
         "H2O2": (3e13, "p. 11, soluble: no liquid sink here"), "HO2NO2": (2e14, "p. 12, soluble: no liquid sink here")}
case = sys.argv[1] if len(sys.argv) > 1 else "."
print("%-8s %12s %12s %8s  %s" % ("species", "model cm-3", "paper cm-3", "ratio", "source"))
for s, (ref, src) in PAPER.items():
    a = probe(case, "N_" + s)
    if a is None:
        print("%-8s %12s %12.3g %8s  %s" % (s, "not solved", ref, "", src)); continue
    v = a[-1, 1]*1e-6
    print("%-8s %12.3g %12.3g %8.2f  %s (t = %.4g s)" % (s, v, ref, v/ref, src, a[-1, 0]))
