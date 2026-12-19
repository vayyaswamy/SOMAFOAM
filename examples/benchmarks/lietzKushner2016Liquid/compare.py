"""Gas densities at the last write against the text of Lietz and Kushner (2016) (as ../lietzKushner2016Gas/compare.py,
now with the liquid sink), and the dissolved concentrations [M] and pH of the liquid. Usage: python3 compare.py CASE"""
import os, re, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]] + sys.argv[1:]
exec(open(os.path.join(here, "..", "lietzKushner2016Gas", "compare.py")).read())
import math
info = open(os.path.join(case, "CASE_INFO")).read()
ratio = float(re.search(r"V_g/V_l ([\d.eE+-]+)", info).group(1))
print("%-10s %12s" % ("liquid", "M"))
for s in ("H3Opaq", "NO3maq", "NO2maq", "H2O2aq", "O3aq", "HNO2aq", "ONOOHaq", "O2NO2maq"):
    a = probe(case, "N_" + s)
    if a is not None:
        c = a[-1, 1]*ratio/6.02214076e26
        print("%-10s %12.3g%s" % (s, c, "   pH %.2f" % -math.log10(c) if s == "H3Opaq" and c > 0 else ""))
