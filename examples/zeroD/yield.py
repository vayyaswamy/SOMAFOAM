"""Products of a pulsed 0D run against specific energy: density, mole fraction, conversion and energy yield.

    python3 yield.py RUN_DIR SPECIES [SPECIES ...] [--every 1]

Reads cellProbe/<start>/N_<species>, joined over restarts, of a 0D case written by somacase with drive: pulses (the energy per pulse and the
pulse frequency come from its case.yaml). The specific energy at time t is the energy deposited per gas volume,
E_pulse x (pulses started by t), in J/L. For each species it prints the density [cm-3], the mole fraction, and the
energy yield, molecules per 100 eV (G value) and g/kWh, of what was made since the start. The table is printed
at the end of every pulse period (or every --every periods).
"""
import argparse, os, sys
import numpy as np

KB, NA, QE = 1.380649e-23, 6.02214076e23, 1.602176634e-19
ROOT = os.environ.get("WM_PROJECT_DIR") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
MASS = {"O3": 48.0, "NO": 30.0, "NO2": 46.0, "N2O": 44.0, "NO3": 62.0, "N2O5": 108.0, "CO": 28.0, "O2": 32.0,
        "H2O2": 34.0, "HNO2": 47.0, "HNO3": 63.0, "O": 16.0, "H2": 2.0, "NH3": 17.0}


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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run"); ap.add_argument("species", nargs="+"); ap.add_argument("--every", type=int, default=0)
    a = ap.parse_args()
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    import yaml
    from somacase import units
    cfg = yaml.safe_load(open(os.path.join(a.run, "case.yaml")))
    pu = ((cfg.get("drive") or {}).get("pulses")) or sys.exit("case.yaml has no drive: pulses")
    E = units.energy_density(pu["energy"]); f = units.frequency(pu["frequency"]); T = 1/f
    g = cfg.get("gas") or {}
    N = units.pressure(g.get("pressure", "1atm"))/(KB*units.temperature(g.get("temperature", "300K")))
    data = {}
    for s in a.species:
        d = probe(a.run, "N_" + s)
        if d is None:
            sys.exit("no cellProbe/*/N_%s in %s (is %s a solved species of the run?)" % (s, a.run, s))
        data[s] = (d[:, 0], d[:, 1])
    t_end = min(v[0][-1] for v in data.values())
    n = int(np.floor(t_end/T + 1e-9))
    step = a.every or max(1, n//20)
    hdr = "%9s %10s" % ("t [s]", "SIE [J/L]") + "".join(" | %-38s" % ("%s: cm-3, x, G/100eV, g/kWh" % s) for s in a.species)
    print("pulses: %g J/m3 at %g Hz; gas density %.4g m-3" % (E, f, N)); print(hdr)
    for k in list(range(step, n + 1, step)) + ([n] if n % step else []):
        t = k*T*(1 - 1e-9)
        sie = E*k                                   # J/m3 deposited by the k pulses before t
        row = "%9.4g %10.4g" % (t, sie*1e-3)
        for s in a.species:
            tt, y = data[s]
            v = np.interp(t, tt, y); made = v - y[0]
            G = made/(sie/(100*QE)) if sie > 0 else 0.0           # molecules per 100 eV
            gkwh = made/NA*MASS.get(s, float("nan"))/(sie/3.6e6) if sie > 0 else 0.0
            row += " | %9.3g %9.3g %8.3g %9.3g" % (v*1e-6, v/N, G, gkwh)
        print(row)


if __name__ == "__main__":
    main()
