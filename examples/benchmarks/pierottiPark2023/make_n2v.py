"""Writes N2v.dat, the density of N2(v > 12) of the Park model as Pierotti et al. (2023) used it for their Fig. 5:
n = n(N2) exp(-12 x 0.29 eV/(kB Tv)) with Tv = Tg + Tv0 (1 - exp(-t/tau_v)) (their eqs. 2 and 3), Tg 300 K, Tv0 4220 K,
tau_v 7.8 s, n(N2) 1.96e19 cm-3. The rows are spaced so that ln n changes by at most 0.02 between them, which keeps the
linear interpolation of the solver within 0.01 % of the formula. Usage: python3 make_n2v.py [Tv0 tau_v end]"""
import math, sys
Tv0, tau, end = (float(x) for x in (sys.argv[1:4] if len(sys.argv) > 3 else (4220, 7.8, 230)))
Tg, nN2, E, kB = 300.0, 1.96e25, 12*0.29, 8.617333262e-5
n = lambda t: nN2*math.exp(-E/(kB*(Tg + Tv0*(1 - math.exp(-t/tau)))))
rows, t = [(0.0, n(0.0))], 0.0
while t < end:
    h = min(1.0, end - t)
    while h > 1e-4 and abs(math.log(max(n(t + h), 1e-300)/max(n(t), 1e-300))) > 0.02 and n(t + h) > 1.0:
        h /= 2
    t += h
    rows.append((t, n(t)))
with open("N2v.dat", "w") as f:
    f.write("# N2(v > 12) [m-3] of the Park model, Tv0 %g K, tau_v %g s (make_n2v.py)\n" % (Tv0, tau))
    f.writelines("%.6g %.6e\n" % r for r in rows)
print("N2v.dat: %d rows to %g s, n(end) %.4g m-3" % (len(rows), end, rows[-1][1]))
