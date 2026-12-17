"""Discharge regime of a 1D DBD run: current pulses in every half cycle and the two similarity numbers.

    python3 pulses.py RUN_DIR [--patch dielectric_1] [--mu 2.2e-4] [--gap 150um] [--frequency 10kHz]

Reads electrodeVI/<time>/<patch>.dat (t, gas voltage, conduction, displacement and total current, j_total) of the
interface patch, so that V is the voltage across the gas. The gap, the frequency and the pressure come from the
case.yaml of the run when they are not given.

For each half cycle it prints the number of conduction-current pulses (peaks above 5 % of the largest one), the
gas voltage at the first pulse (taken as the breakdown voltage Vb of that half cycle) and the charge per area that
the half cycle moved. Two numbers follow for the last full cycle:

    T/2 / tau_i          half period over the ion transit time tau_i = d^2/(mu_i Vb); below about eight the ions of
                         one half cycle survive into the next and the discharge tends to a radio-frequency glow
    E_sc / E_b           space-charge field of the largest pulse, q/eps0, over the breakdown field Vb/d; near or
                         above one the pulse forms a cathode fall, well below one it stays Townsend-like

mu_i is the ion mobility at the run pressure; the default 2.2e-4 m2/(V s) at 1 atm of the air sets is scaled by
1 atm/p.
"""
import argparse, glob, os, re, sys
import numpy as np

EPS0 = 8.8541878128e-12
# the SOMAFOAM tree, for somacase.units: the environment, else two levels above this file (examples/dbd)
ROOT = os.environ.get("WM_PROJECT_DIR") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")


def case_values(run):
    """gap [m], frequency [Hz], pressure [Pa] from the case.yaml of the run, through somacase."""
    y = os.path.join(run, "case.yaml")
    if not os.path.exists(y):
        return None, None, None
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    try:
        import yaml
        from somacase import units
    except ImportError:
        return None, None, None
    cfg = yaml.safe_load(open(y))
    g = cfg.get("geometry") or {}
    gap = sum(units.length(l["thickness"]) for l in g.get("layers", []) if l.get("material") == "plasma") or None
    f = None
    for p in (cfg.get("patches") or {}).values():
        d = (p or {}).get("drive") or {}
        if d.get("frequency"):
            f = units.frequency(d["frequency"])
    p = units.pressure((cfg.get("gas") or {}).get("pressure", "1atm"))
    return gap, f, p


def peaks(y, frac=0.05):
    """Maxima of y with a prominence of at least frac of its maximum (as in the regime map)."""
    try:
        from scipy.signal import find_peaks
        return list(find_peaks(y, prominence=frac*y.max(), distance=5)[0])
    except ImportError:
        k = np.where((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > frac*y.max()))[0] + 1
        return list(k)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--patch", default="dielectric_1")
    ap.add_argument("--mu", type=float, default=2.2e-4, help="ion mobility at 1 atm [m2/(V s)]")
    ap.add_argument("--gap"); ap.add_argument("--frequency")
    a = ap.parse_args()
    gap, f, p = case_values(a.run)
    if a.gap or a.frequency:
        sys.path.insert(0, os.path.join(ROOT, "scripts"))
        from somacase import units
        gap = units.length(a.gap) if a.gap else gap
        f = units.frequency(a.frequency) if a.frequency else f
    if not gap or not f:
        sys.exit("give --gap and --frequency (no case.yaml with a 1D geometry and a drive frequency in %s)" % a.run)
    p = p or 101325.0
    files = sorted(glob.glob(os.path.join(a.run, "electrodeVI", "*", a.patch + ".dat")),
                   key=lambda q: float(os.path.basename(os.path.dirname(q))))
    if not files:
        sys.exit("no electrodeVI/*/%s.dat in %s" % (a.patch, a.run))
    d = np.vstack([np.loadtxt(q, comments="#", ndmin=2) for q in files])
    d = d[np.argsort(d[:, 0], kind="stable")]
    _, keep = np.unique(d[:, 0], return_index=True)
    d = d[keep]
    t, V, Ic, It, jt = d[:, 0], d[:, 1], d[:, 2], d[:, 4], d[:, 5]
    nz = np.abs(jt) > 0
    A = np.median(It[nz]/jt[nz]) if nz.any() else 1e-6
    T = 1/f
    nhalf = int(np.floor(t[-1]/(T/2) + 1e-9))
    if nhalf < 2:
        sys.exit("the run holds less than one cycle (t = %g s, T = %g s)" % (t[-1], T))
    mu = a.mu*101325.0/p
    print("run %s: gap %g um, f %g Hz, p %g Pa, column area %.4g m2, %d half cycles" % (a.run, gap*1e6, f, p, A, nhalf))
    print("%5s %8s %12s %14s %14s" % ("half", "pulses", "Vb [V]", "q [C/m2]", "max |jc| [A/m2]"))
    last = []
    for h in range(nhalf):
        m = (t >= h*T/2) & (t < (h + 1)*T/2)
        if m.sum() < 5:
            continue
        tu = np.linspace(t[m][0], t[m][-1], 20000)
        y = np.abs(np.interp(tu, t[m], Ic[m]))
        if y.max() <= 0:
            continue
        pk = peaks(y)
        Vb = abs(np.interp(tu[pk[0]], t[m], V[m])) if pk else float("nan")
        q = abs(np.trapz(Ic[m], t[m]))/A
        print("%5d %8d %12.4g %14.4g %14.4g" % (h + 1, len(pk), Vb, q, y.max()/A))
        if h >= nhalf - 2:
            # largest single pulse: charge between the minima around the highest peak
            top = int(np.argmax(y)); lo, hi = top, top
            while lo > 0 and y[lo - 1] < y[lo] and y[lo - 1] > 0.02*y[top]: lo -= 1
            while hi < len(y) - 1 and y[hi + 1] < y[hi] and y[hi + 1] > 0.02*y[top]: hi += 1
            qp = np.trapz(y[lo:hi + 1], tu[lo:hi + 1])/A
            last.append((len(pk), Vb, qp))
    if last:
        Vb = np.nanmean([x[1] for x in last])
        qp = max(x[2] for x in last)
        tau = gap**2/(mu*Vb)
        print("last cycle: pulses per half cycle %s; Vb %.4g V; ion transit time %.4g s (mu_i %.3g m2/(V s))"
              % ("/".join(str(x[0]) for x in last), Vb, tau, mu))
        print("  T/2 / tau_i = %.3g   (below about 8: ions survive between half cycles, glow-like)" % (T/2/tau))
        print("  E_sc / E_b  = %.3g   (near or above 1: cathode fall; well below 1: Townsend-like pulse)"
              % ((qp/EPS0)/(Vb/gap)))


if __name__ == "__main__":
    main()
