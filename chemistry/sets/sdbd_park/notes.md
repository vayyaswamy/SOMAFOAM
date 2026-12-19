# Park et al. parametric SDBD afterglow model

The set holds the 36 neutral reactions that Pierotti et al. (2023, Plasma Sources Sci. Technol. 32 064005) marked
with P in their Table 2 as the model of Park, Choe and Jo (2018). Rates were converted from the printed cm3 s-1 and
cm6 s-1 to SI, with (298/Tgas)^n written as (298/300)^n (Tgas/300)^-n. Two printed rows were read as follows. Row 4b
printed (-300/Tgas)^1.6, which was read as (300/Tgas)^1.6, and row 38b printed the products NO2 + NO2 + O, which do
not balance, so O2 was used as in row 102 of their Table 1. Row 26b printed (-Tgas/298), which was read as
(Tgas/298); at 300 K neither reading changes the rate by more than 1 %.

The model keeps O, N2(A) and O2(a) at constant fitted densities and prescribes N2(v > 12) as
n(N2) exp(-12 x 0.29 eV/(kB Tv)) with Tv = Tg + Tv0 (1 - exp(-t/tau_v)) (Pierotti eqs. 2 and 3). In a somaFoam case
these four species are held with `gas: fixed`, and the electron with N2+ and one recombination row only satisfy the
solver's need for an electron and an ion; at the seed density they make nothing.
