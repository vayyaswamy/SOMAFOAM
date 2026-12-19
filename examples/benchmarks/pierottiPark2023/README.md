# Park model of Pierotti et al. (2023), Fig. 5

This 0D case runs the parametric afterglow model of Park et al. (2018) with the inputs that Pierotti et al. (2023,
Plasma Sources Sci. Technol. 32 064005) gave in Table 2 and in the caption of their Fig. 5. Dry air at 300 K reacts
through 36 neutral reactions (chemistry set `sdbd_park`), while O, N2(A) and O2(a) are held at their fitted densities
with `gas: fixed` and N2(v > 12) follows their eqs. (2) and (3) through the table `N2v.dat` written by `make_n2v.py`.
The case needs no electron-impact data and runs to 230 s in about two minutes on one core.

## How to run

`./Allrun` runs the case to 40 s and compares it with the stored reference, and `./Allrun store` writes a new
reference. For the full comparison, set the case up with `somafoam setup case.yaml --out run`, run it to 230 s, then
call `python3 compare.py run` for the comparison with Fig. 5, which also writes `compare.png`, and
`python3 scipy_check.py run` for the comparison with an independent scipy solution of the same equations.

## Status on 2026-12-19

The solver was verified on this case, since somaFoam agreed with the independent BDF solution of `scipy_check.py`,
which reads `mechanism.csv` and evaluates the N2(v) formula directly, to within 1.1 % of the peak for O3 and within
2.2 % for NO, NO2 and N2O5 over the whole 230 s. The run did not yet reproduce Fig. 5 of the paper. The O3 peak was
2.03e16 cm-3 at 32 s against 1.89e16 cm-3 at 26 s in the paper, and the switch from O3 to NO2 came about 50 s late,
with O3 falling below 1e15 cm-3 at 156 s against 104 s in the paper, although the final NO2 density of 6.6e15 cm-3
matched. Because scipy gave the same result as somaFoam, the difference lies in the inputs as printed and not in the
solver. The likely places are the three rows of Table 2 with printed typos (4b, 26b and 38b, see
`chemistry/sets/sdbd_park/notes.md`), the N2(v > 12) formula of eqs. (2) and (3), and the rate of O + N2(v > 12),
which together set how fast NO consumes O3. Finding the cause is an open task, and no input should be tuned to close
the gap unless a source for the change is found.
