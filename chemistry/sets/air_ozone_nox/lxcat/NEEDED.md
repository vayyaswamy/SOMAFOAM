# Cross sections of air_ozone_nox

`air_Phelps.txt` is the Phelps N2 and O2 set from LXCat (retrieved 22 Oct 2026), and `air_Phelps_transport.dat` is the
SOMAFOAM electronBoltzmann output for dry air (N2 0.79, O2 0.21, two-term, Tg 300 K) made from it; both are the files of
the DBD study's 1D template (`scan1d/template/constant/crossSections` on Pinnacles), with the SHA-256 sums in
`SHA256SUMS`. `../build/make_tables.py air_Phelps_transport.dat air_Phelps.txt` rebuilds `../boltzmann/` from them.
Neither file is kept in git, because LXCat data may not be redistributed.
