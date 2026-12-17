# Methane-reforming plasma chemistry for SOMAFOAM

This document describes a plasma chemistry set for atmospheric-pressure dielectric barrier discharges in CH4/CO2 mixtures at gas temperatures between 300 and 500 K, covering dry reforming of methane, DRM, and the limits of pure CH4 and pure CO2. It was written to the conventions of the dry-air mechanism in `chemistry/`, and it records the literature survey, the construction of the files, the reduction from the full to the core set, the cross-section data still to be downloaded, the conflicts between sources and the experimental and modelling benchmarks against which results should be compared.

## 1. Files and how to read them

The folder holds `make_mechanism.py`, which writes `mechanism_full.csv`, `mechanism_core.csv` and `species.csv`, together with `check_balance.py`, this document and `lxcat/NEEDED.md`. The generator is run as `python3 make_mechanism.py 0.5`, where the argument is the CH4 mole fraction of the feed, and it should be run again with 1.0 or 0.0 for the pure CH4 or pure CO2 limit because that fraction enters the collider efficiencies folded into the pressure-dependent rows and the Blanc's-law transport coefficients. The files in this folder were generated with the default value of 0.5, which corresponds to the 1:1 feed used in most DRM studies.

The CSV columns are those of the air mechanism, and the rate is k = A_SI (T/300)^b exp(−C_K/T), with T equal to Tg, Te or Tion as given in `temperature_variable`, and A_SI is in m3/s for two-body rows, m6/s for three-body rows and s−1 for unimolecular rows, while a negative C_K denotes a rate that rises as the temperature falls. Rows of type `electron_table` take their rates from the Boltzmann solution with the LXCat process named in `lxcat_process`, and rows marked ENERGY LOSS ONLY change no species and serve only to remove electron energy. The keywords FALLOFF, SPECIAL_FORM, PRODUCT MAPPING, PRODUCT ASSUMPTION and REVERSE in the notes column mark rows whose printed form differs from the source form, and each such note gives the source parameters. The status V means that the value was read in the cited source during this work, and the status A means that the rate was assigned by analogy and is not verified, as listed in section 8. Species names follow the air mechanism, with `p` for a positive and `m` for a negative charge, `O1D` for O(1D) and `CHO` for the formyl radical HCO.

All rates were entered in the units of their sources and converted inside `make_mechanism.py`. GRI-Mech 3.0 rows were embedded verbatim as CHEMKIN text and converted with A_SI = A 300^b / NA^(n−1) × 10^(−6(n−1)) and C_K = Ea/R, and the UMIST RATE22 rows were embedded as the colon-separated records of the database. Fall-off reactions were evaluated at N = 2.446e25 m−3, which corresponds to 1 atm and 300 K as in the air mechanism, with the Troe or Lindemann parameters of the source and a collider efficiency of xCH4 times the CH4 efficiency plus xCO2 times the CO2 efficiency. The resulting two-body rate was then fitted to the three-parameter form over 300–500 K, and every fit reproduced the folded rate within 0.6%. Reverse rates were added for reversible GRI-Mech reactions whose forward direction is endergonic at 400 K, using equilibrium constants from the GRI-Mech 3.0 NASA polynomials, and they were fitted in the same way.

## 2. Literature survey

The DRM plasma chemistry of the Antwerp group formed the starting point of the survey, beginning with De Bie et al. (2011), who modelled a pure CH4 DBD in 1D with 36 species and 367 reactions and omitted negative ions because CH4 is strongly electropositive and anion densities were an order of magnitude below cation densities. De Bie, van Dijk and Bogaerts (2015) extended this to CH4/O2 and CH4/CO2 in a 1D fluid model with 75 species and 1019 reactions, including O3, C2H5OH, peroxides and a large set of minor ions, with all rates taken as constants at 1 atm and 300 K. Snoeckx et al. (2013) reduced that set for 0D DRM simulations to 121 electron-impact, 87 ion and 290 neutral reactions, keeping 17 molecules, 15 ions and 19 radicals, and they treated electronically and vibrationally excited species only as electron energy losses. Their supplementary tables were read in full and were the source for the 300 K constants credited to Baulch, Tsang and Snoeckx in the CSV files.

For CO2, Aerts, Martens and Bogaerts (2012) built a 0D DBD model with CO2 ion clusters, negative ions and lumped vibrational kinetics, and their Tables 6 to 8 supplied the C2O4+, CO4+, CO3− and CO4− chemistry. Koelman et al. (2017) published a more comprehensive CO2 model, but its rate tables are in a supplement that was not obtained. Snoeckx and Bogaerts (2017) reviewed plasma CO2 conversion and DRM across discharge types, and their compilation of DBD performance figures was used for the benchmarks of section 9.

Neutral chemistry was taken from evaluated combustion and atmospheric sources, in which GRI-Mech 3.0 supplied 157 reactions among the species of the full set, IUPAC Volumes I and II supplied the O(1D), ozone and CH3O2 chemistry, and the NIST Chemical Kinetics Database supplied the O(1D) quenching by CO2. Ion–molecule reactions, dissociative recombination and mutual neutralisation were taken from the UMIST RATE22 astrochemistry database, which gives temperature dependences and primary references for each row.

## 3. Species sets and reduction

The core set holds 46 species and 389 reactions, and the full set holds 60 species and 625 reactions. The core set was built for 1D fluid runs, in which every species costs a transport equation, and it keeps the background gases CH4 and CO2, the electron, the cations CH5+, CH4+, CH3+, CH2+, C2H5+, C2H4+, C2H3+, C2H2+, CO2+, C2O4+, O2+ and H3O+, the anions O−, OH−, O2−, CO3− and CO4−, and the neutrals H, H2, C, CH3, CH2, CH, C2H6, C2H5, C2H4, C2H3, C2H2, C3H8, C3H7, CO, O, O(1D), O2, O3, OH, H2O, HO2, CHO, CH2O, CH3O, CH2OH and CH3OH. The full set adds the cations CH+, C+, C2H6+, CO+, H+, H2+, H3+ and CO4+, the anions O3− and H−, and the neutrals C2H, H2O2, CH3O2 and CH3OOH, and it is intended for 0D runs and for checking that the omissions of the core set do not change the main products.

The reduction followed the arguments of the Antwerp models, and the CH4 ionization channels to H+, C+, CH+ and H2+ have thresholds above 21 eV and were therefore negligible at the mean energies of 2–3 eV that Aerts et al. (2012) reported for DBD conditions, and the same reasoning removed ionization of H2, CO and C2H6 from the core set. Dissociative attachment to CH4 was left out of the core set because De Bie et al. (2011) found anion densities an order of magnitude below cation densities in pure CH4, so that CH4 contributes little electron loss compared with dissociative attachment to CO2 in the mixture. The species C2H, H2O2, CH3O2 and CH3OOH were placed in the full set only, because C2H is formed mainly from C2H2, which Snoeckx et al. (2013) found to be a minor C2 product, and because the peroxides require O2, which is itself only a minor product in DRM. Snoeckx et al. (2013) had already removed most of the larger oxygenates of De Bie et al. (2015), and the present core set goes further by also omitting C3H6, C4H2, CH3CHO, CH2CO and their radicals, for which no rates were read during this work. Excited states of CO2, CO, O2, H2 and the hydrocarbons are not tracked, in line with Snoeckx et al. (2013), with the single exception of O(1D), which is formed directly by the 7 eV dissociation of CO2 and reacts with CH4 to give OH and CH3 at close to the collision rate.

The singlet CH2 state was not kept, and CH2 formed by electron impact on CH4 was assigned to the triplet ground state as a product mapping. The 75% of CH2+ recombination that leads to C in UMIST RATE22, and the C atoms formed by CO and CH dissociation, made it necessary to keep atomic carbon in the core set, where it is removed mainly by O2, CO2 and O.

## 4. Electron-impact cross sections

No cross sections were downloaded, because LXCat releases data only after the user accepts its terms of use, and `lxcat/NEEDED.md` therefore lists the exact databases, targets and process labels to download. For CH4 the Community database set of Song and Bouwman was preferred because it labels the neutral dissociation channels with their products, which the Morgan set and the older Hayashi set do not. The IST-Lisbon CO2 set was chosen because it separates the dissociative part of the 7 eV electronic loss into CO + O(1D) and keeps the remainder as a non-dissociative loss, and the IST-Lisbon CO and H2 sets were chosen for consistency with it. The Phelps O2 set of the air mechanism was retained for O2, which forms in the plasma from O-atom recombination. The Hayashi C2H6, C2H4 and C2H2 sets give only ionization and unlabelled excitation, so electron-impact dissociation of the C2 hydrocarbons is missing from both sets, whereas Snoeckx et al. (2013) used the Janev and Reiter (2004) channels for this purpose, which were not read here. Ionization of the CH3, CH2 and CH radicals was taken from the Morgan sets for the full set only.

## 5. CO2 vibrational kinetics

The vibrational levels of CO2 were included only as electron energy losses, and no vibrational species or vibrational–translational relaxation was added. Aerts et al. (2012) showed that at the reduced fields of a DBD, near 200 Td with mean electron energies of 2–3 eV, at most 12% of the electron energy went into CO2 vibration, against about 79% into electronic excitation, and that vibrationally excited CO2 accounted for about 6% of the CO2 splitting, with the remainder coming from the ground state through electron-impact dissociation. They found the vibrational share to rise only for interpulse times below about 1 µs, when vibrational excitation can accumulate, and they contrasted this with microwave discharges at 20–40 Td, where up to 97% of the energy enters vibration. The CH4 vibrational levels were treated in the same way, following De Bie et al. (2011) and Snoeckx et al. (2013). The IST-Lisbon CO2 set contains the superelastic partner of the bending mode, which should be kept in the Boltzmann solution because it changes the EEDF at low reduced field.

## 6. Source priority

When two sources gave the same reactants and products, one value was kept according to a fixed order. For ion chemistry UMIST RATE22 was preferred to Aerts et al. (2012), because it gives temperature dependences and primary references, and the Aerts tables were used only for the cluster ions and the CO3− and CO4− chemistry that UMIST lacks. For neutral chemistry, values from IUPAC, NIST and the Baulch evaluations cited by Snoeckx et al. (2013) were preferred to GRI-Mech 3.0, which was used for every remaining reaction among the full-set species. All rows dropped in this way are printed by `make_mechanism.py`, and the list for the files in this folder was the one below.

| Reaction | Source dropped | Reason |
|---|---|---|
| Hm + H → H2 + electron | UMIST id 74 | fit valid only for 10–100 K |
| Om + O2 → O2m + O | UMIST id 678 | endothermic by about 1.0 eV, see C18 |
| Om + M → O + M + electron | Aerts (166) | unphysical for thermal ions, see C8 |
| O2p + M → Op + O2 + M | Aerts (168) | O+ not a species |
| CH + CO2 → CHO + CO | GRI 132 | replaced by Baulch 2005, see C12 |
| H + C2H5 → 2CH3 | reverse of GRI 159 | replaced by Baulch 1992 |
| H + CO + M → CHO + M | reverse of GRI 167 | replaced by Baulch 1994, see C13 |

GRI-Mech 3.0 gives some reactions, such as OH + H2O2, HO2 + HO2 and OH + HO2, as pairs of DUPLICATE expressions whose rates add, and both halves of every such pair were kept.

## 7. Conflicts between sources

| No. | Topic | Values | Choice |
|---|---|---|---|
| C1 | e + CO2+ → CO + O | Aerts 2e-5 Tg^−1 Te(eV)^−0.5, UMIST 3.8e-7 (Te/300)^−0.5, Snoeckx 2.71e-7 at 300 K | UMIST; the three agree within a factor of two at 300 K and Te of 3 eV |
| C2 | e + O2+ → O + O | Snoeckx SI lists 1.94e-20, UMIST 1.95e-7 (Te/300)^−0.7, Aerts 6e-7 Tg^−0.5 Te^−0.5 | UMIST; the Snoeckx entry was taken as a typographical error |
| C3 | e + CH4 dissociation products | Song-Bouwman gives CH2 + H2, IST-Lisbon gives CH2 + 2H; neither specifies the CH2 spin state | Song-Bouwman products, CH2 mapped to the triplet |
| C4 | Dissociative recombination at high Te | UMIST fits apply to 10–300 K electrons | used with Te as the fit variable, an extrapolation of one order of magnitude in temperature |
| C5 | O− + CO → CO2 + e | UMIST 6.5e-10, Aerts 5.5e-10 | UMIST |
| C6 | Overlap of UMIST and Aerts ion rows | small differences in several charge-transfer rates | UMIST kept, Aerts rows skipped |
| C7 | Fate of CO2+ in the mixture | Snoeckx et al. (2013) found that CO2+ + CH4 charge transfer gave 99% of CO2 re-formation, but their set had no CO2+ + CO2 + M association, while Aerts gives 3e-28 cm6/s | both kept; at 1 atm and xCH4 = 0.5 the association is about 13 times faster than the charge transfer, so most CO2+ forms C2O4+ and the CO2 re-formation path of Snoeckx et al. (2013) is weakened |
| C8 | O− + M → O + M + e | Aerts lists 4e-12 cm3/s without field dependence | left out, because it would detach O− within about 10 ns at 1 atm |
| C9 | e + O2 + M and e + O + M | Aerts constants without collider dependence | kept with M as the total density |
| C10 | Three-body ion–ion recombination | only O2+ + O− + M, 2e-25 cm6/s, was read; at 1 atm it exceeds the two-body O2+ + O− total by about 40 | the other pairs use two-body rates, which underestimate ion–ion loss at 1 atm |
| C11 | O + O2 + M → O3 + M | IUPAC 5.6e-34 for M = N2, Aerts 1.81e-33 (T/300)^−1.2 | IUPAC; CO2 as collider is probably more efficient than N2 |
| C12 | CH + CO2 | GRI-Mech 3.0 activation of 15.8 kcal/mol against 9.68e-13 for each of two channels from Baulch 2005 | Baulch, since GRI was ten orders of magnitude lower at 300 K |
| C13 | H + CO + M → HCO + M | Snoeckx 1.54e-34 from Baulch 1994; GRI gives only the reverse | Baulch |
| C14 | Validity of GRI-Mech 3.0 | optimised for combustion above about 1000 K | used throughout 300–500 K, which is an extrapolation for the activated rows |
| C15 | O(1D) + CO2 quenching | NIST review 7.40e-11 exp(133/T), experiment 7.90e-11 exp(110/T) | review value |
| C16 | Misprints in Aerts et al. (2012) | reaction (66) is printed as O + CO2 + M → CO2 + M, and reactions (93) and (102) are not balanced | (66) replaced by the GRI fall-off O + CO; (93) and (102) left out |
| C17 | CO2 Lennard-Jones parameters | GRI-Mech 244 K and 3.763 Å, Svehla 195.2 K and 3.941 Å | GRI for consistency with the other species |
| C18 | O− + O2 → O2− + O | UMIST gives 7.3e-10 exp(−890/T), but the reaction is endothermic by about 1.0 eV | left out; the air mechanism keeps a field-dependent Kossyi form of this reaction, which could be copied if O− densities matter |

## 8. Unverified rows and known gaps

The 102 rows of status A in the full set, of which 40 are in the core set, are ion–ion neutralisation reactions for which no source value was read. They were assigned the generic UMIST estimate of 7.51e-8 (T/300)^−0.5 cm3/s for mutual neutralisation and were added because otherwise those cation–anion pairs would have had no loss, and their products, in which protonated and cluster ions were split into their parent molecules, are as much an assumption as their rates.

No values were invented to fill the remaining gaps, so electron-impact dissociation of C2H6, C2H4 and C2H2 and dissociative ionization of CO2 was not included, because the available LXCat sets do not label those products and the Janev and Reiter (2004) fits were not read. The reactive channels of O(1D) + CO2 to CO + O2 and to CO3, the three-body attachment to O3, the vibrational–translational relaxation of CO2 and the electron-impact reactions of H2O were also left out. The Lennard-Jones parameters of O(1D), O3, CH3O2 and CH3OOH were borrowed from O, HO2, CH3O and CH3OH respectively, and the ion mobilities in `species.csv` are Langevin polarisation-limit estimates with CCCBDB polarisabilities of 2.448 Å3 for CH4 and 2.507 Å3 for CO2, which are not measured mobilities. The 300 K constants taken from Snoeckx et al. (2013) carry no temperature dependence, and the rates of Hokazono and Fujimoto, Cenian et al., Beuthe and Chang and Eliasson et al. were read as cited by Aerts et al. (2012) and not in the primary papers.

## 9. Benchmarks

Snoeckx et al. (2013) compared their 0D model with experiments at a specific energy input, SEI, of 18 J/cm3 in a 50/50 CH4/CO2 DBD. The model gave 16% CH4 conversion and 8% CO2 conversion with selectivities of 55% to H2, 48% to CO, 6% to C2 hydrocarbons, 30% to C3 hydrocarbons, 13% to CH2O and 3% to CH3OH, while Tu and Whitehead (2012) measured 15% and 6% conversion with 22% H2 and 35% CO selectivity and Gallon (2010) measured 10% and 8% with 23% H2 and 42% CO selectivity. In a second comparison at the same SEI the model gave 11% CH4 and 6% CO2 conversion, an overall conversion of 8.5%, an energy cost of 49 eV per converted molecule and an energy efficiency of 5.2%, and matching the experiments required assuming that half of the electrical power was coupled into the plasma., compared with a thermodynamic minimum cost of 2.56 eV per molecule for DRM.

Snoeckx and Bogaerts (2017) found that most DBD studies of DRM reported energy costs above 20 eV per converted molecule at conversions below 60%, with empty reactors reaching about 60% conversion and packed beds about 80% at 20–100 eV per molecule, and with H2 and CO as the main products followed by C2H6, C3H8, C2H4 and C2H2. For pure CO2 in DBDs they reported energy efficiencies mostly below 15% at conversions below 40%, the highest conversion being 42% in a packed bed and the highest efficiency 23% in a pulsed DBD. Ozkan et al. (2016) measured CO2 conversion rising linearly with power to 28% at 100 W in a flowing DBD with a 2 mm gap and a flow of 200 mLn/min, which corresponds to an SEI of about 30 J/cm3, while the energy efficiency fell from 12.5% to 11%. Aerts et al. (2012) obtained a CO2 splitting that was dominated by electron-impact dissociation, with 52% from dissociation, 29% from ionization, 16% from dissociative ionization and 23% from attachment, offset by −22% from ion recombination and 2% from neutral reactions.

For a first test of the present set, a 0D run at 18 J/cm3 with xCH4 = 0.5 should give CH4 conversion near 10–16%, CO2 conversion near 6–8% and H2 and CO as the dominant products, and a pure CO2 run near 30 J/cm3 should approach the 28% conversion of Ozkan et al. (2016), with the power coupling efficiency treated as a free parameter as in Snoeckx et al. (2013).

## 10. Balance check

`python3 check_balance.py` read the compositions and charges from `species.csv` and checked every row of both files, and for the files in this folder it reported no unbalanced row and no unknown species, with the output reproduced below.

```
mechanism_core.csv: bad 0, unknown species [], 46 species used: C C2H2 C2H2p C2H3 C2H3p C2H4 C2H4p C2H5 C2H5p C2H6 C2O4p C3H7 C3H8 CH CH2 CH2O CH2OH CH2p CH3 CH3O CH3OH CH3p CH4 CH4p CH5p CHO CO CO2 CO2p CO3m CO4m H H2 H2O H3Op HO2 O O1D O2 O2m O2p O3 OH OHm Om electron
mechanism_full.csv: bad 0, unknown species [], 60 species used: C C2H C2H2 C2H2p C2H3 C2H3p C2H4 C2H4p C2H5 C2H5p C2H6 C2H6p C2O4p C3H7 C3H8 CH CH2 CH2O CH2OH CH2p CH3 CH3O CH3O2 CH3OH CH3OOH CH3p CH4 CH4p CH5p CHO CHp CO CO2 CO2p CO3m CO4m CO4p COp Cp H H2 H2O H2O2 H2p H3Op H3p HO2 Hm Hp O O1D O2 O2m O2p O3 O3m OH OHm Om electron
```

## 11. Conclusions

The aim of this work was a plasma chemistry set for atmospheric-pressure DBDs in CH4/CO2 mixtures between 300 and 500 K that follows the format and verification standard of the existing air mechanism. A core set of 46 species and 389 reactions was produced for 1D fluid runs and a full set of 60 species and 625 reactions for 0D runs, both balanced in elements and charge, with 349 and 523 rows respectively read directly in UMIST RATE22, GRI-Mech 3.0, IUPAC, NIST, Aerts et al. (2012) or Snoeckx et al. (2013), and with every pressure-dependent rate folded at 1 atm by a generator that can be rerun for any CH4 fraction. The survey showed that CO2 vibrational excitation accounts for only about 6% of CO2 splitting at DBD reduced fields, which justified treating it as an energy loss only, and it identified the competition between CO2+ clustering and charge transfer to CH4, the extrapolation of recombination rates to high electron temperature and the missing electron-impact dissociation of the C2 hydrocarbons as the main uncertainties. The 102 ion–ion neutralisation rows assigned by analogy and the cross sections that still have to be downloaded from LXCat are the remaining steps before the set can be tested against the conversion, selectivity and energy-efficiency benchmarks of section 9.

## References

1. Aerts R, Martens T and Bogaerts A 2012 J. Phys. Chem. C 116 23257, doi:10.1021/jp307525t. Read in full, including Tables 3 and 6–9.
2. Atkinson R et al. 2004 Atmos. Chem. Phys. 4 1461, doi:10.5194/acp-4-1461-2004, IUPAC Volume I. Table 1 read.
3. Atkinson R et al. 2006 Atmos. Chem. Phys. 6 3625, doi:10.5194/acp-6-3625-2006, IUPAC Volume II. Summary table read.
4. Bouwman D et al. 2021 Plasma Sources Sci. Technol. 30 075012, doi:10.1088/1361-6595/ac0b2b. Not read, cited through LXCat.
5. De Bie C et al. 2011 Plasma Process. Polym. 8 1033. Read in full.
6. De Bie C, van Dijk J and Bogaerts A 2015 J. Phys. Chem. C 119 22331. Author version read, supplement not read.
7. Dunlea E J and Ravishankara A R 2004 Phys. Chem. Chem. Phys. 6 2152, doi:10.1039/b400247a. Read through the NIST Kinetics Database entry.
8. Grofulovic M, Alves L L and Guerra V 2016 J. Phys. D 49 395207. Not read, cited through LXCat.
9. Harada N and Herbst E 2008 Astrophys. J. 685 272, doi:10.1086/590468. Not read, cited through UMIST.
10. Millar T J et al. 2024 Astron. Astrophys. 682 A109, doi:10.1051/0004-6361/202346908, UMIST RATE22. Rate file read.
11. Ogloblina P et al. 2020 Plasma Sources Sci. Technol. 29 015002. Not read, cited through LXCat.
12. Ozkan A et al. 2016 Plasma Sources Sci. Technol. 25 025013, doi:10.1088/0963-0252/25/2/025013. Read through arXiv 1604.08755.
13. Smith G P et al. 1999 GRI-Mech 3.0, combustion.berkeley.edu/gri-mech. Mechanism, thermochemistry and transport files read.
14. Snoeckx R et al. 2013 J. Phys. Chem. C 117 4957, doi:10.1021/jp311912b. Read in full, including the supplement.
15. Snoeckx R and Bogaerts A 2017 Chem. Soc. Rev. 46 5805, doi:10.1039/C6CS00066E. Read in full.
16. Song M-Y et al. 2015 J. Phys. Chem. Ref. Data 44 023101, doi:10.1063/1.4918630. Not read, cited through LXCat.
17. Svehla R A 1962 NASA Technical Report R-132. Table I read for comparison.
18. NIST Computational Chemistry Comparison and Benchmark Database, Release 22, experimental polarisabilities. Read.
