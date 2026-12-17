# Plasma chemistry database

This folder holds the plasma chemistries used with SOMAFOAM (somaFoam, dbdFoam) and with the OpenFOAM-10 plasma solvers
(plasmaFoam_HB_log). Each chemistry is kept once, as data, in `sets/<name>/`, and the Python package
`scripts/plasmachem` writes it into a case in the format of either code. Cases should therefore never carry a hand-edited
`reactions` or `chemistryProperties` file: they are made from a set, and a change of the chemistry is made in the set.

## Sets

| Set | Gas | Variants | Species / reactions | Status | Origin |
|---|---|---|---|---|---|
| `air_ozone_nox` | dry air, O3 and NOx | default | 28 / 198 used (201 rows) | runnable | DBD study, Kossyi 1992 + Phelps |
| `air_reduced` | dry air, minimal | default | 10 / 30 | runnable | default chemistry of `dbd new1d` |
| `o2n2_ozone` | O2/N2 ozonizer, any O2 fraction | default | 28 / 213 | tables for pure O2; other fractions with `tables` | DBD study |
| `humid_air_nfix` | humid air, HNOx, extends `air_ozone_nox` | default, fallback | 48 / 358 | needs H2O cross sections; `fallback` uses analytic e + H2O rates | DBD study |
| `co2_splitting` | CO2 | novib, vib | 20 / 114, 45 / 1400 | runnable | CO2 study, Kozak and Bogaerts |
| `co2_mars` | CO2 at 600 Pa and 210 K | default | 26 / 333 | runnable | Wang et al. 2022 |
| `n2h2_ammonia` | N2/H2 | core, full | 20 / 93, 30 / 181 | needs H2 cross sections | van 't Veer 2020, Hong 2017 |
| `ch4co2_reforming` | CH4/CO2 | core, full | 46 / 389, 60 / 625 | needs CH4, CO2, CO and H2 cross sections | Aerts 2012, GRI-Mech 3.0 |
| `argon` | Ar | default | 4 / 7 | runnable | SOMAFOAM argon examples |
| `argon_gec` | Ar | default | 4 / 8 | runnable | Lymberopoulos and Economou 1993, OpenFOAM-10 GEC tutorial |
| `ar_o2` | Ar/O2 | default | 10 / 48 | runnable | Kim 2006, Gudmundsson 2004, OpenFOAM-10 CCP |
| `helium` | He | default | 6 / 12 | runnable (SOMAFOAM; 5 rows have no OpenFOAM-10 form) | SOMAFOAM sinusoidal-helium example |
| `cf4_o2` | CF4/O2 | default | 29 / 125 | runnable, 0D (no transport data) | SOMAFOAM CF4O2 example, Kimura and Noto 2006 |

`python3 -m plasmachem list` prints the current list and status, and `python3 -m plasmachem info SET` the species and
reactions of one set.

## What a set contains

| File | Content |
|---|---|
| `set.json` | title, default gas composition, background gases, variants (mechanism files), Boltzmann tables, reference densities of the mobilities and diffusion coefficients, ion temperature law, status, validity, provenance |
| `species.csv` | name, charge, mass_amu, composition (for the balance check), role (background or solved), D_m2s, mu_m2Vs, source, notes |
| `mechanism*.csv` | one row per reaction, columns below |
| `boltzmann/` | `electrons.dat` (E/N, mean energy, muN, DN) and `rates/<id>.dat` (E/N, mean energy, k) of the electron-impact rows |
| `tables/` | k(Tg) tables of vibrational-kinetics rows |
| `lxcat/` | `SHA256SUMS` and `NEEDED.md` of the cross sections; the LXCat files themselves are not kept in git |
| `notes.md` | literature, choices and limits of the set |
| `build/` | the scripts that made the CSV files and tables, kept for provenance |

### Mechanism columns

`id, type, reaction, A_SI, b, C_K, temperature_variable, third_body, energy_loss_eV, lxcat_process, branching, source,
status, notes, use, b_Tg, C_Tg, T_max, table, heat_eV, bTe`

The rate of a row is k = A_SI (T/300)^b exp(−C_K/T) × (Tg/300)^b_Tg exp(−C_Tg/Tg), where T is the temperature named in
`temperature_variable` (Te, Tion or Tg) and A_SI is in m^(3(n−1)) s^−1 for n reactant molecules, M counted as one. The
second factor is used only by Te rows, for the Kossyi attachment rates that depend on both temperatures. The types are
`electron_table` (rate from the Boltzmann table of the row), `electron_arrhenius_Te`, `electron_Te` (k = A_SI Te[eV]^bTe
(Tg/300)^b, used by the CO2 sets), `ion_field`, `neutral`, `three_body`, `quench`, `radiative`, `vib_table` (k(Tg) from
the `table` file) and `wall` (surface reaction, skipped by the volume writers).

The `use` column is empty for a normal row. `omit: reason` keeps a row in the file but out of the model, `loss` marks an
energy-loss-only row whose table holds the sum of k dE over the processes no other row uses (eV m³/s, energy loss 1 eV),
and `option:NAME` loads the row only when the option is asked for. `T_max` caps the temperature of a fit that diverges
above its range; the OpenFOAM-10 writer applies it, and SOMAFOAM, which has no such cap, notes it in the reaction comment.
`third_body` = `M folded in` means that the rate already holds M at 1 atm and 300 K, and the writers scale it with p.

Rate tables carry the branching of their row. The `table` column of an electron row, when given, names its table file;
otherwise the table is `boltzmann/rates/<id>.dat` of the set's current Boltzmann tables (`boltzmann.default` in
`set.json`).

## Writing a case

```
cd SOMAFOAM/scripts
python3 -m plasmachem somafoam  ../run/myCase air_ozone_nox --p 1atm --Tg 300
python3 -m plasmachem of10      ../run/myHBCase co2_splitting --variant novib --p 100Torr --gas-heating
```

or from Python, `plasmachem.somafoam.write(case, plasmachem.load("air_ozone_nox"), p=101325, Tg=300)`.

The SOMAFOAM writer needs a case with `constant/plasmaProperties` (electron block, energyModel and the solver settings),
`constant/thermoProperties` and the 0/ fields of the electron and of one ion and one neutral, which are the templates of
the new fields. It writes `constant/reactions`, `constant/rate_<id>`, `mu_electron` and `D_electron`, the species entries
of `thermoProperties` and `plasmaProperties`, and the 0/ fields of new species. Background gases are fixed: M and
background third bodies are folded in with their densities, and background reactants are folded while more than two
reactants remain, each folded density carrying (Tg/300)^−1 at constant pressure.

The OpenFOAM-10 writer writes `constant/chemistryProperties` (background densities and every reaction),
`constant/rates/<id>`, `rates/electrons` and `rates/ion_<name>`, the species blocks of `physicalProperties`, the 0/ fields
of new species and, with `--gas-heating`, `constant/gasHeatingRates`. Background gases stay in the reactions as fixed
densities, and M is written as the background gas, or as one reaction per background gas when there are several. The
harmonic-balance settings (`HBProperties`, neutral stage, controller) are not chemistry and are left to the case setup;
`plasmachem.of10.lifetimes()` gives the neutral lifetimes against the background that choose the mean-only species.

## Pressure, gas temperature and composition

A set holds no pressure. Its rates are in SI units, k = A_SI (T/300)^b exp(−C_K/T) with A_SI in
m^(3(n−1)) s^−1 for n reactants, its electron tables are functions of the mean energy (or E/N),
and its mobilities and diffusion coefficients are given at the reference densities `mu_density`
and `D_density` of `set.json`. The pressure p, the gas temperature Tg and the gas fractions x_g
(`--p`, `--Tg`, `--gas`, default `gas` of `set.json`) enter only when a set is written into a
case, through the gas density N = p/(kB Tg) and the background densities N_g = x_g N:

| Where p enters | SOMAFOAM writer | OpenFOAM-10 writer |
|---|---|---|
| background gases | 0/<gas> fields set to N_g | `background { gas { density N_g; } }` in chemistryProperties; `P` in physicalProperties |
| third body M | folded into the rate, A × N | written as the background gas (one reaction per gas if several), the solver multiplies by N_g |
| background third body or third reactant | folded, A × N_g, so that each reaction has at most two reactants | kept in the reaction, the solver multiplies by N_g |
| folded densities and Tg | each folded density carries (Tg/300)^−1, the density change at constant p | not needed |
| rates marked `M folded in` (fall-off rates given at 1 atm) | A × p/1 atm | k × p/1 atm |
| ion mobility, neutral diffusion | mu = mu_ref × mu_density/N, D = D_ref × D_density/N | ion tables in N mu (the solver divides by N); D = D_ref × D_density/N |
| electron transport | tables of N mu and N D against Te; the solver divides by N | `rates/electrons` in N mu and N D against the mean energy |
| electron-impact tables, two-body rates | unchanged | unchanged |

The electron-impact rates depend on the pressure only through E/N, which the solver computes, so
one set of Boltzmann tables serves every pressure for a given gas composition and Tg; a new
composition, such as another O2 fraction, needs its own tables (`plasmachem tables`). Two limits
follow from this. The p/1 atm scaling of `M folded in` rates is the low-pressure limit of a
fall-off rate and holds only near 1 atm, and the Boltzmann tables leave out stepwise and
superelastic collisions on excited states whose populations change with pressure. Gas-temperature
rates are evaluated at Tg by OpenFOAM-10 (constant k) unless `--gas-heating` writes their Tg laws,
while SOMAFOAM evaluates them with its own gas temperature.

## Boltzmann tables

The air tables were made by SOMAFOAM electronBoltzmann (dry air, Phelps set, two-term, Tg 300 K) and converted by
`sets/air_ozone_nox/build/make_tables.py`. The CO2 tables were made by the two-term solver with growth and superelastic
collisions, `scripts/plasmachem/boltz2t.py` (Hagelaar and Pitchford 2005). For the other sets,

```
python3 -m plasmachem tables o2n2_ozone --gas O2=0.9,N2=0.1
```

solves the EEDF of the gases in `boltzmann.build.lxcat` of `set.json` on 121 E/N values from 0.3 to 3000 Td, evaluates
every electron row whose `lxcat_process` names a PROCESS line of those files or of the trace files, builds the energy-loss
tables, writes `boltzmann/<tag>/` and makes it the default of the set. Rows whose process is in no file are listed and get
no table. It runs for a few minutes, so run it on the cluster.

## Cross sections

LXCat data may not be redistributed, so the cross-section files are not committed (`.gitignore`). Each set's
`lxcat/SHA256SUMS` lists the files its tables were made from, and `lxcat/NEEDED.md` lists what still has to be downloaded
by hand from https://nl.lxcat.net (the site blocks scripted downloads). After a download, put the file under the name that
`set.json` gives, check it against `SHA256SUMS` if it is listed there, and build the tables.

## Adding a set

Make `sets/<name>/` with `species.csv`, `mechanism.csv` in the columns above and `set.json` (copy one of the existing
ones), then run `python3 -m plasmachem check <name>`, which checks the charge and element balance of every reaction, that
every species is defined, and which rows have no table. Record the sources of every rate in the `source` column and in
`notes.md`.

## Imported sets

`air_reduced`, `argon`, `helium` and `cf4_o2` were imported from SOMAFOAM cases with `python3 -m plasmachem
import-somafoam`, and `argon_gec` and `ar_o2` from the OpenFOAM-10 sources by `sets/argon_gec/build/make_set.py`. Their
electron tables are tabulated in Te (the E/N column is nan). Two SOMAFOAM-only forms are kept: `electron_elastic_table`
(electronImpactElasticTabularReaction) and `somafoam_native` (a block such as irreversiblethirdBodyArrheniusReaction or
metastableTwoImpactArrheniusReaction, kept verbatim in the `native` column). The OpenFOAM-10 writer skips both with a
warning, so the helium set in OpenFOAM-10 lacks its three-body and metastable-pooling rows and the argon and CF4/O2 sets
their elastic rows. The sinusoidal-helium example set its He field to 6.022e26 m^-3, while the writer sets the background
to p/(kB Tg).

## Verification

`plasmachem.somafoam` reproduced, on the 1D air DBD template, every reaction, rate table, species block and electron
transport table that `chemistry/conv_mech.py` of the DBD study wrote, to the printed digits. The single difference is
the energy loss of R024 (e + O3), which is now the 6.0 eV of the mechanism file where `conv_mech.py` wrote 0.
`plasmachem.of10` reproduced, on a seed case of `dbd hb new`, the chemistryProperties, every rate table, the electron and
ion transport tables, the species blocks, the gas-heating laws and heats and the secondary-emission ion lists that
`mechanisms/co2_splitting/tools/conv_hb_co2.py` wrote for `co2_splitting` (novib); only the initial ion profiles
differ, since the writer starts from uniform values. Each imported set, written back into its source case, reproduced
the source reactions and tables to the printed digits; in `air_reduced` the two `scale: N` association rates carry the
density factor (Tg/300)^-1 explicitly, which gives the same rate at 300 K. `tables` with O2 0.21 and N2 0.79 reproduced
the electronBoltzmann air rates within about 2 % above 100 Td.
