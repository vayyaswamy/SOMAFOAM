# Ozone mechanism for O2 and O2/N2 dielectric barrier discharges

Compiled on 2026-12-03 for atmospheric-pressure DBDs in pure O2, in dry air and in any O2/N2 mixture between them, at gas temperatures of 300–500 K. The set holds 214 reactions among 26 solved species and the two background gases O2 and N2, and every rate in it was read during this session in the source named in its row, so all 214 rows carry status V.

## 1. Files and how to read them

`mechanism.csv` follows the format of `chemistry/mechanism.csv` column for column, so a parser written for the dry-air set reads it unchanged. Rate coefficients follow k = A_SI (T/300)^b exp(−C_K/T), where T is the gas temperature Tg, the electron temperature Te = 2⟨ε⟩/3k or the effective ion temperature Tion named in `temperature_variable`. A_SI is in m3 s−1 for two-body rows, in m6 s−1 for three-body rows and in s−1 for radiative and unimolecular rows, and a negative C_K denotes a rate that rises as the temperature falls. The `third_body` column names the collider whose density multiplies the rate, with M standing for the total density, so the O2:N2 ratio enters the three-body rows through the background densities and needs no change to the file.

The `branching` column multiplies the Boltzmann-solver rate only on `electron_table` rows, and on all other rows it has been folded into A_SI and is repeated for traceability. Rows that need more than the A, b, C form carry SPECIAL_FORM, FALLOFF or ENERGY LOSS ONLY in the notes column, as in the dry-air set, and four new keywords were added. TRACE TARGET marks electron-impact rows on O3, O2(a) and O2(b) whose rates should be taken from the EEDF without adding these minority targets to the electron energy balance, MIXTURE_DEPENDENT marks the two rows whose branching depends on the O2 fraction, PRODUCT MAPPING marks product assignments that are modelling choices, and WALL_OPTIONAL marks the four rows of type `wall`.

The four `wall` rows describe surface loss of O, O(1D), O2(a) and O2(b) by a loss probability γ that is given in the notes column, and A_SI, b and C_K are left blank on these rows. SOMAFOAM treats wall reactions in its boundary conditions rather than in the volume chemistry, so these rows must be filtered out by type before the volume set is read. The O-atom row is written as O + O → O2 so that it balances, and it means that each O atom lost at the wall returns half an O2 molecule.

`make_mechanism.py` holds every rate in the units of its source and converts it to SI, and it also performs the least-squares fits that turn the IUPAC fall-off parameters, the Kossyi expression for N4+ + N2 and the LoKI expression for O + O2 + O3 into the A, b, C form, so every fitted number can be regenerated. The script takes the O2 mole fraction of the background as `--xO2`, and the shipped `mechanism.csv` was generated for pure O2 with `python make_mechanism.py mechanism.csv`. Dry air is obtained with `--xO2 0.21`, which changes only the branching of rows R006 and R007, and Section 4 explains why these two rows depend on the mixture.

`species.csv` lists every species with its charge, mass, elemental composition and role, and `make_species.py` generates it. The neutral diffusion coefficients were computed for 300 K and 101325 Pa from the Chapman–Enskog first approximation with the Neufeld collision-integral fit, using the Lennard-Jones parameters of the CHEMKIN transport database as distributed with LoKI-GM [9]. D_m2s refers to the species in O2, the value in N2 is given in the notes column, and electronically excited states were given the parameters of their ground state, as in Dias et al. [7]. The ion mobilities are the low-field reduced mobilities of Ellis et al. in O2, as distributed with LoKI-GM, which were converted to 300 K and 1 atm, and Blanc's law should be used for mixtures. Mobilities for O4+, O4−, N2+, N4+ and O2+N2 and diffusion coefficients for NO3 and N2O5 could not be verified in this session and were left blank, as was the electron transport, which comes from the Boltzmann solver.

`check_balance.py` reads the composition of every species from `species.csv` and tests the element and charge balance of each row. Its output is stored in `check_balance_output.txt`, and it found all 214 rows balanced, with no unknown species and no listed species left unused, both for the pure-O2 file and for a dry-air regeneration.

## 2. Literature survey and what was read

The Kossyi et al. scheme [1] was read from the journal PDF, and because the scan has poor optical character recognition, pages 208–217 were rendered as images and every Kossyi equation used in the file was read on those images. The IUPAC evaluation of Atkinson et al. [2] was read from the open ACP PDF, including Table 1 and the datasheets on O2* + O3 and on O2(v) relaxation. The JPL 19-5 evaluation [3] could not be reached through its old host, but it was downloaded from science.jpl.nasa.gov, and its bimolecular entries for Ox, O(1D), O2(a), O2(b) and NOx and its termolecular entry for O + O2 + M were read.

Herron [4], Sakiyama et al. [5] and Pancheshnyi [6] were read from their PDFs, and their table rows used here were checked against the text. The oxygen scheme of Dias et al. [7] was read both from the arXiv version of the paper and from the LoKI-GM input files [9], and the nitrogen scheme of Guerra et al. [8] was read from the same repository, whose LoKI-B and LoKI-GM addresses both resolved to commit b93c971 of 2026-11-25. The LoKI rate-function definitions were read so that each expression could be converted correctly, and they showed that `arrheniusGasTemp` means a exp(b/Tg), that `expGasTemp` means a exp(Tg/b) and that `powerElectronTemp` takes Te in eV.

Eliasson, Hirth and Kogelschatz [10] was read from the journal PDF, and its sections 10–11 were read on rendered page images. This paper gives the O + O3 rate used by the ABB group, discusses the unknown electron-impact dissociation of O3 and shows in its figure 15 which processes destroy ozone at the saturation concentration in pure O2. Lopaev, Malykhin and Zyryanov [11, 12] were read for the O-atom loss probability on quartz and for surface production of ozone at 5–50 Torr.

The benchmark survey was carried out by a separate search during the same session, and its central table, Table 1 of Tabata, Yagi and Tanaka [13], was checked here against the rendered page. The other benchmark values in Section 7 were read by that search from full texts or from figures, and those read from figures are marked as approximate.

Several sources named in the request could not be read, and none of their values entered the file. The Eliasson and Kogelschatz IEEE paper of 1991 [14] and the Kogelschatz review of 2003 [15] returned only abstract pages, and the IUPAC Pure and Applied Chemistry papers of the ABB group returned HTTP 403. The Itikawa review [16] sat behind a browser challenge, although its DOI was confirmed by redirect. The Gordiets et al. paper of 1995 and the Braginsky et al. papers of 2005 were not accessed, so their values enter only through the LoKI files, where the rows name them as the original source. The global O2 models of Lee and co-workers and the 1D fluid O2 DBD models of the Zhang, Wang and Ostrikov groups were searched for, but no full text with a rate table or with an experimental yield comparison was reached, and no value from them was used.

## 3. Species and the choice not to track O2(v) and O3*

The pure-O2 subset consists of electron, O2+, O4+, O−, O2−, O3−, O4−, O, O(1D), O2(a), O2(b) and O3 with O2 as background, and 92 of the 214 rows involve only these species, so a pure-O2 run leaves all nitrogen species at zero without any change to the file. For O2/N2 mixtures the set adds N2+, N4+, O2+N2, N2(A), N2(B), N2(a′), N2(C), N, N(2D), NO, NO2, NO3, N2O and N2O5 with N2 as second background gas, which are exactly the species of the dry-air set. O+, O(1S) and the Herzberg states were not tracked, and their production was mapped onto retained species as described in Sections 4 and 6.

Vibrationally excited O2 was not tracked as a species, for three reasons found in the literature read this session. Dias et al. [7] found that none of the dominant reactions in their O2 mechanism involved O2(v) and that the relative populations of v = 1 and 2 stayed near 10−2 and 10−3, although they kept the vibrational kinetics because it contributes to gas heating. Eliasson et al. [10] listed O2(v) + O3 → O2 + O3* among the processes that destroy ozone, but their figure 15 shows that it competes with O(1D), O2(b) and O2(A) + O3 only at the saturation concentration of several percent of O3. IUPAC [2] made no recommendation for O2* + O3, because the only measurement, 2.8 × 10−15 cm3 s−1 by Arnold and Comes, was made for highly excited O2 formed in O(1D) + O3. A rate for O2(v) + O3 that is valid for the low levels excited by electrons was therefore not available, and adding O2(v) would have introduced an unverified rate. The electron energy spent on O2 vibration is still counted through the energy-loss-only row of the Boltzmann table, which also leaves the gas-heating channel available to the energy equation.

Vibrationally excited ozone O3* was also left out, although Dias et al. [7] form it in 67% of O + O2 + O2 events and it reacts with O through 8 × 10−12 exp(−507/T) cm3 s−1, which is about 180 times faster than ground-state O3 at 300 K. At 1 atm O3* is relaxed by O2 at 3 × 10−15 cm3 s−1 in the LoKI file, giving a frequency of 7 × 10^4 s−1, so O + O3* competes only where the O-atom density exceeds about 5 × 10^16 cm−3, which is reached only inside strong filaments. A sensitivity run with O3* added is advisable before the model is used near the saturation concentration.

## 4. Electron-impact processes and LXCat data

All EEDF-dependent rates come from Boltzmann-solver tables, and the `lxcat_process` column gives the exact process label. The Phelps file `lxcat/air_Phelps.txt` holds N2 and O2 in one set and was chosen as primary because it covers any O2/N2 ratio and is the file the existing model already reads. The IST-Lisbon O2 set uses the Phelps cross sections for O2(X) apart from dissociative ionization, according to Dias et al. [7], so the two sets differ mainly in labels, in the 12.1 eV ionization threshold and in an extra 14.7 eV energy loss. The IST-Lisbon files supply the cross sections for O3, O2(a) and O2(b), which Phelps does not provide. The LXCat site could not be scripted, and `lxcat/NEEDED.md` lists the Itikawa, Biagi and current IST-Lisbon sets that the user should download, together with the origin and checksum of each file already copied into `lxcat/`.

| Process label | Threshold, eV | Products | Basis |
|---|---|---|---|
| E + O2 -> E + E + O2+ | 12.06 | O2+ | total ionization |
| E + O2 -> O-+O | 0 | O− + O | dissociative attachment |
| E + O2 -> E + O2(a1) | 0.977 | O2(a) | Kossyi eq. (5) |
| E + O2 -> E + O2(b1) | 1.627 | O2(b) | Kossyi eq. (6) |
| E + O2 -> E + O2(4.5eV) | 4.5 | O2(a) and O2(b), mixture dependent | Vasiljeva via LoKI [9], Kossyi eq. (133) |
| E + O2 -> E + O2(6.0eV) | 6.0 | O + O | Kossyi eq. (13), IST-Lisbon label |
| E + O2 -> E + O2(8.4eV) | 8.4 | O + O(1D) | Kossyi eq. (14), IST-Lisbon label |
| E + O2 -> E + O2(9.97eV) | 9.97 | 0.69 O + O, 0.31 O + O(1D) | Kossyi eqs. (15), (153)–(154) |
| N2 triplet, singlet and sum states | 6.17–13.0 | N2(A), N2(B), N2(a′), N2(C), N + N(2D) | Kossyi eqs. (1)–(4), (8) |
| IST-Lisbon O3(X) -> O2(X) + O(3P) | 6.0 | O + O2 | Gousset et al. [17] |
| IST-Lisbon O2(a) and O2(b) dissociation, attachment and ionization | 4.37–11.2 | O, O(1D), O−, O2+ | Tashiro and Morokuma, Burrow, Gousset |
| vibrational and rotational N2 and O2 | 0.02–2.35 | none | energy loss only |

The Herzberg states excited at 4.5 eV live for about 0.2 µs at 1 atm, and their products depend on the collider. Dias et al. [7] send 81% of the O2 quenching to O2(a), 9% to O2(b) and 10% to ground-state O2 with a total of 2.3 × 10−13 cm3 s−1, whereas Kossyi et al. [1] send N2 quenching to O2(b) at 3 × 10−13 cm3 s−1. The fraction quenched by O2 was therefore computed in `make_mechanism.py` from the O2 fraction, and the branching of rows R006 and R007 was set to 0.809 and 1.000 in pure O2 and to 0.137 and 0.846 in dry air.

The three-body attachment rows keep the analytic forms of Kossyi et al. [1] for O2 and N2 third bodies, and the Phelps three-body table must not be added to them. Electron impact on O3 matters in pure O2 at high ozone concentration, and Huang attributed the fall of yield above about 30 g/Nm3 partly to it, but no measured dissociation cross section exists, as Eliasson et al. [10] stated. The file uses the Gousset cross section, while conflict C9 lists the ratios proposed in the literature.

## 5. Reactions that control ozone in O2 and in O2/N2 mixtures

The values in this section were evaluated from `mechanism.csv` at a constant pressure of 1 atm, so the gas density fell with temperature. In pure O2 the conversion of O atoms into ozone through O + O2 + O2 ran at 3.6 × 10^5 s−1 at 300 K, 1.8 × 10^5 s−1 at 350 K, 9.6 × 10^4 s−1 at 400 K and 3.4 × 10^4 s−1 at 500 K, which gave O-atom lifetimes of 2.8, 5.7, 10.5 and 29 µs. In dry air the same frequencies were five times lower, because only the O2 partial density enters twice and the N2 efficiency is close to that of O2.

The rate coefficient of O + O3 rose from 8.3 × 10−15 cm3 s−1 at 300 K to 4.6 × 10−14 at 400 K and 1.3 × 10−13 at 500 K. The ozone mole fraction at which O + O3 removes O atoms as fast as O + O2 + O2 converts them was therefore well above unity at 300 K, 11% at 400 K and 1.8% at 500 K in pure O2, and five times lower in air. Because industrial O2-fed generators reach several percent of ozone, this comparison shows why their concentration saturates and why the saturation level falls so steeply with gas temperature, as figure 14 of Eliasson et al. [10] shows for 278–400 K.

O2(a) + O3 rose from 4.0 × 10−15 to 4.3 × 10−14 and 1.8 × 10−13 cm3 s−1 between 300, 400 and 500 K, while O2(b) + O3 stayed near 2.2–2.7 × 10−11 cm3 s−1 over the same range and is limited mainly by the O2(b) density. Thermal decomposition of O3 reached 3 × 10−3 s−1 at 400 K and 0.7 s−1 at 500 K at 1 atm, so it matters only for gas held above about 450 K for seconds, as in an uncooled generator.

In O2/N2 mixtures, nitrogen raises the O-atom production per unit energy, because N2(A), N2(B), N2(a′) and N2(C) dissociate O2 on quenching, and it lowers the ozone yield through two separate routes. The first route is direct destruction of ozone by N2(A) + O3 at 4.2 × 10−11 cm3 s−1 and by N2+ + O3, and the second route is NOx poisoning. NO is formed mainly by N + O2, N(2D) + O2, N2(A) + O and N2(A) + O3, and NO then removes O3 through NO + O3, while NO2 removes O atoms through NO2 + O → NO + O2 and NO2 + O + M → NO3 + M. Loss of O atoms to NO2 equalled their conversion into ozone at about 1200 ppm of NO2 in pure O2 and 240 ppm in air at 300 K, and at 260 ppm in O2 and 50 ppm in air at 500 K. These figures show that poisoning appears at a far lower NOx level in air than in O2 with a small N2 admixture, and that heating lowers the threshold further.

## 6. Conflicts between sources and how they were resolved

| No. | Reaction | Values found | Choice and reason |
|---|---|---|---|
| C1 | O + O2 + M → O3 + M | IUPAC 6.0e-34 for O2 and 5.6e-34 for N2, both times (T/300)^−2.6, valid 100–300 K [2]; JPL 6.1e-34 (T/298)^−2.4 for air [3]; Kossyi 6.9e-34 (300/T)^1.25 for O2 and 6.2e-34 (300/T)^2 for N2 [1]; Eliasson via Dias 6.4e-35 exp(663/T) [7] | IUPAC, as the evaluated value with separate O2 and N2 efficiencies. The forms agree within 15% at 300 K, but at 500 K the Kossyi O2 form is 2.3 times the IUPAC value, so the high-temperature yield should be tested with the Kossyi form. |
| C2 | O + O3 → 2 O2 | IUPAC and JPL 8.0e-12 exp(−2060/T) [2, 3]; Eliasson 1.8e-11 exp(−2300/T) [10], split 0.5/0.33/0.17 to O2/O2(a)/O2(b) in LoKI [9]; Kossyi 2e-11 exp(−2300/T) [1] | IUPAC and JPL, which agree with each other and rest on direct measurements up to 409 K. The ABB form is 39% higher at 500 K, and the LoKI singlet branching was not adopted because no evaluation supports it. |
| C3 | Products of the 4.5 eV Herzberg excitation | Kossyi O2(A,c,C) + O2 → 2 O2(b) and + N2 → O2(b) [1]; Dias/Vasiljeva 81% O2(a), 9% O2(b), 10% O2 for O2 quenching [7, 9] | Mixture-dependent branching, with LoKI for the O2 collider and Kossyi for N2. The dry-air set used O2(b) alone, which is recovered as the O2 fraction tends to zero. |
| C4 | Products of the 9.97 eV Phelps loss | Kossyi O(3P) + O(1S) [1]; IST-Lisbon and LoKI treat it as energy loss only | Kossyi, with O(1S) mapped to O and O(1D) in the ratio 0.69 to 0.31, as in the dry-air set. |
| C5 | O2(a) + O3 | IUPAC and JPL 5.2e-11 exp(−2840/T) [2, 3]; Kossyi 9.7e-13 exp(−1564/T) [1] | IUPAC and JPL. The Kossyi form is four times lower at 500 K. |
| C6 | O3 + M → O + O2 + M | Sakiyama 3.92e-10 exp(−11400/T) cm3 s−1, citing Jeong et al. [5]; no IUPAC or JPL value | Sakiyama. The primary source was not read, and JPL gives no equilibrium constant for O + O2 ⇌ O3 from which the rate could be derived by detailed balance. |
| C7 | O + O + M → O2 + M | Kossyi 2.45e-31 T^−0.63 for O2 [1]; LoKI 3.81e-30 T^−1 exp(−170/T) split to O2, O2(a) and O2(b) [9]; Herron and Green 3.2e-35 exp(900/T) [5] | Kossyi, as in the dry-air set. The reaction is minor because O stays below about 10−3 of the gas. |
| C8 | O2(a) + O | Kossyi 7e-16 [1], also in LoKI; JPL upper limit below 2e-16 [3] | Kossyi kept for consistency with LoKI, although it exceeds the JPL limit. The effect on O3 is negligible. |
| C9 | e + O3 → e + O + O2 | IST-Lisbon cross section from Gousset et al. [17]; Kossyi 10 times the O2 dissociation rate [1]; ratio of O3 to O2 dissociation rates of 5, 12 and 15–30 quoted by Eliasson et al., who used 8 [10] | Gousset cross section. A sensitivity run with the Eliasson ratio of 8 should accompany any result above about 1% O3. |
| C10 | e + O2+ | Dias 2.2e-8 Te[eV]^−0.5 with 0.36:0.64 to O + O and O + O(1D) [7]; Kossyi 2e-7 (300/Te) to O + O [1] | Dias et al. |
| C11 | O− detachment | O− + O from 1.4e-10 [5] through 5e-10 [1] to 1.3e-9 [9]; O− + O2 → O3 + e 5e-15 in Kossyi and 1e-12 in LoKI and Sakiyama | Kossyi for the whole negative-ion block, as in the dry-air set. |
| C12 | Ion–ion recombination at 1 atm | Kossyi 2e-7 (300/T)^0.5 plus a three-body term for simple ions and 1e-7 for cluster ions [1] | Kossyi as published, with a sensitivity case recommended because O4+ dominates in pure O2. |
| C13 | NO + O3 | IUPAC 1.4e-12 exp(−1310/T), valid 195–308 K [2]; JPL 3.0e-12 exp(−1500/T), data 195–443 K [3] | JPL, because it covers hot-gas conditions. The two agree within 10% at 300 K, and this is the only rate changed from the dry-air set. |
| C14 | O2(b) + O3 | IUPAC 2.2e-11 without temperature dependence [2]; JPL 3.5e-11 exp(−135/T) [3]; Kossyi 1.8e-11 [1]; LoKI 1.5e-11 [9] | JPL, which equals IUPAC at 298 K and adds the temperature dependence that the request asked for. This is also a change from the dry-air set. |
| C15 | O2− detachment in O2 | Kossyi 2.7e-10 (T/300)^0.5 exp(−5590/T) with Tion [1]; Pancheshnyi 1.24e-11 exp(−(259/(14.6 + E/N))^2) for pure O2 [6] | Kossyi with Tion in the file, with the Pancheshnyi oxygen fit given in the notes column as the preferred E/N form for O2-rich gas. |

## 7. Benchmark data for validation

Specific energy is given in J/L, yield in g/kWh, and the conversions used are 1 mg/(W min) = 60 g/kWh, 1 W min/L = 60 J/L and an energy cost per O3 molecule of 1791/Y eV for a yield Y in g/kWh. The thermodynamic limit of about 1200 g/kWh, quoted by Homola et al. [18] and by Huang [19], is not a realistic target, and the most useful data are the low-concentration yields and the concentration curves below.

The best single set for the dependence on N2 fraction is Table 1 of Tabata, Yagi and Tanaka [13], which was checked against the rendered page. Their coaxial reactor had a 1.2 mm gap and 160 cm2 of discharge area, ran at 760 Torr and 1.5 kHz with both electrodes cooled to 0 °C, and the tabulated value is the initial slope of ozone output against power at low concentration, for specific energies of roughly 40–160 J/L.

| O2 fraction x | Initial yield, mg/(W min) | Initial yield, g/kWh | eV per O3 |
|---|---|---|---|
| 1.0 | 3.68 | 220.8 | 8.1 |
| 0.9 | 3.20 | 192.0 | 9.3 |
| 0.8 | 2.96 | 177.6 | 10.1 |
| 0.6 | 2.52 | 151.2 | 11.8 |
| 0.4 | 2.02 | 121.2 | 14.8 |
| 0.2 | 1.44 | 86.4 | 20.7 |
| 0.1 | 1.14 | 68.4 | 26.2 |
| 0.05 | 0.98 | 58.8 | 30.5 |
| 0.02 | 0.68 | 40.8 | 43.9 |
| 0.01 | 0.50 | 30.0 | 59.7 |

Tabata et al. [13] reported that dry air fell on the x = 0.2 point and that their fit gave O2 dissociation by excited N2 at about 0.3 times the rate of direct electron-impact dissociation. They also stated that in air-fed ozonisers at high concentration the ozone level drops abruptly to zero above a certain discharge power, but the threshold was given only in a 1975 conference paper that was not accessed.

The dependence of air yield on specific energy and wall temperature comes from Tabata and Yagi [20], who used a coaxial reactor with a 1.5 mm gap at 760 Torr and found that yield depended only on specific energy for power densities up to 0.3 W/cm2. The values in the next table were read from their figure 4 and are approximate.

| Specific energy, J/L | Yield, g/kWh | Derived O3, g/m3 |
|---|---|---|
| 216 | 77 | 4.6 |
| 432 | 74 | 8.9 |
| 816 | 67 | 15 |
| about 2500 | 44–49 | about 32 |
| about 5900 | 27 | about 44 |
| about 9800 | 18 | about 49 |
| about 23000 | about 9 | about 60 |

No collapse of ozone appeared in this air data set up to about 23 kJ/L, which shows that strong cooling at 0 °C and a power density below 0.3 W/cm2 suppressed poisoning. Their figure 8 showed that raising the wall temperature from −15 to 40 °C lowered the air yield from about 77 to 68 g/kWh at 300 J/L and from about 43 to 35 g/kWh at 3 kJ/L, so the temperature effect grew with specific energy.

For pure O2 at high concentration, Tabata, Tanaka and Yagi [21] used a 1.2 mm gap at 1 atm with the wall at 0 °C, and the following values were read approximately from their figure 4. They measured about 22 g/m3 at 390 J/L, corresponding to roughly 200 g/kWh, and about 30 g/m3 at 600 J/L. At 0.8 W/cm2 the concentration rose to a maximum of about 135 g/m3 near 7.5 kJ/L, while at 2.0 W/cm2 it saturated near 80 g/m3 and fell slowly to 70 g/m3 at 20 kJ/L, which shows the effect of gas heating at higher power density. Their figure 5 gave yields at 0.9 kJ/L of about 210, 190 and 155 g/kWh for gaps of 0.5, 1.2 and 2.6 mm.

Huang [19] measured O2-fed plate and cylindrical reactors at 1 bar with full specification of gap, dielectric, voltage, frequency and cooling. In the uncooled plate reactor with a 0.5 mm gap at 5.5 kV and 3 kHz, raising the specific energy from 1.96 to 4.9 kJ/L raised the concentration from 60.5 to 87.7 g/Nm3 and lowered the yield from 100.5 to 57.9 g/kWh. In the water-cooled cylindrical reactor with a 0.3 mm gap and water at 15 °C, 122 g/Nm3 was reached at 101.9 g/kWh, and at 90 g/Nm3 the cooled reactor gave about 150 g/kWh against about 62 g/kWh in the uncooled one. Short bursts of 40 ms at 5 kHz, which avoided heating, gave 165 g/kWh at 1 bar and 217 g/kWh at 2 bar with a 0.5 mm gap.

Homola et al. [18] measured 413.9 ± 58.7 g/kWh in O2 and 205.5 ± 29.1 g/kWh in synthetic air in a multi-hollow surface DBD at very low concentration, corresponding to 4.3 and 8.7 eV per molecule. They warned that current-probe power integration underestimates power and inflates yields, so these values bound the yield from above. Šimek, Pekárek and Prukner reported a highest surface-DBD yield of 170 g/kWh in O2 and about 90 g/kWh in dry air [22, 23], and they found the air yield independent of frequency and of specific energy over 0.36–36 J/L. The ratio of air to O2 yield at low specific energy was 0.39 in Tabata et al. [13] and about 0.5 in the surface discharges, which gives a simple consistency test for the N2 chemistry of the model.

The following validation targets are recommended in the order of how completely their experimental conditions are specified, and the first is the Tabata et al. [13] yield against O2 fraction at low concentration, and the second is the Tabata and Yagi [20] air curve to 23 kJ/L together with its wall-temperature series. The third is the Tabata et al. [21] O2 concentration curve to 20 kJ/L at several power densities and gaps, and the fourth is the Huang [19] pair of cooled and uncooled O2 reactors at the same specific energy, which isolates the effect of gas temperature. No accessible source gave a measured specific energy for the collapse of ozone in air, so the poisoning threshold of the model cannot yet be validated against a number.

## 8. What could not be verified

No row was marked as unverified, because every value that could not be read was left out, and the following items were therefore omitted or remain uncertain. The rate of O2(v) + O3 for low vibrational levels and the relaxation of O3* by N2 were not found in an evaluated source. The O-atom loss probability on a dielectric at 1 atm was not found, and the wall row gives the 5–8 × 10−4 measured on clean quartz at low pressure and the 0.01–0.03 modelled by Lopaev et al. [11] at 5–50 Torr. N + O3, for which Kossyi gives only an upper limit of 2 × 10−16 cm3 s−1, was omitted. The primary sources behind the thermal O3 decomposition rate, the O2(a) + O + O2 quenching, the O + O2 + O3 recombination and the O− + O3 detachment were not read, and these rows rest on the compilations named in their source column, and the mobilities for O4+, O4−, N2+, N4+ and O2+N2 were not verified.

## 9. References

1. Kossyi I A, Kostinsky A Yu, Matveyev A A and Silakov V P 1992 Plasma Sources Sci. Technol. 1 207–220, doi:10.1088/0963-0252/1/3/011.
2. Atkinson R et al. 2004 Atmos. Chem. Phys. 4 1461–1738, doi:10.5194/acp-4-1461-2004.
3. Burkholder J B, Abbatt J P D, Barnes I, Cappa C, Dibble T S, Kolb C E, Orkin V L, Percival C J, Wilmouth D M and Wine P H 2019 Chemical Kinetics and Photochemical Data for Use in Atmospheric Studies, Evaluation No. 19, JPL Publication 19-5, read from science.jpl.nasa.gov/documents/1487/NASA-JPL_Evaluation_19-5.pdf.
4. Herron J T 1999 J. Phys. Chem. Ref. Data 28 1453–1483, doi:10.1063/1.556043.
5. Sakiyama Y, Graves D B, Chang H-W, Shimizu T and Morfill G E 2012 J. Phys. D 45 425201, doi:10.1088/0022-3727/45/42/425201.
6. Pancheshnyi S 2013 J. Phys. D 46 155201, doi:10.1088/0022-3727/46/15/155201.
7. Dias T C, Fromentin C, Alves L L, Tejero-del-Caz A, Silva T and Guerra V 2023 Plasma Sources Sci. Technol. 32 084003, doi:10.1088/1361-6595/aceaa4, read as arXiv:2305.03674.
8. Guerra V, Tejero-del-Caz A, Pintassilgo C D and Alves L L 2019 Plasma Sources Sci. Technol. 28 073001, doi:10.1088/1361-6595/ab252c.
9. LoKI-GM and LoKI-B, https://github.com/LoKI-Suite, commit b93c971, files Code/Input/Oxygen/oxygen_novib.chem, Code/Input/Nitrogen/nitrogen_mod.chem, Code/Input/Databases and Code/RateCoeffFunctions/General.
10. Eliasson B, Hirth M and Kogelschatz U 1987 J. Phys. D 20 1421–1437, doi:10.1088/0022-3727/20/11/010.
11. Lopaev D V, Malykhin E M and Zyryanov S M 2011 J. Phys. D 44 015201, doi:10.1088/0022-3727/44/1/015201.
12. Lopaev D V, Malykhin E M and Zyryanov S M 2011 J. Phys. D 44 015202, doi:10.1088/0022-3727/44/1/015202.
13. Tabata N, Yagi S and Tanaka M 1978 Trans. IEE Japan B 98 123–130, doi:10.1541/ieejpes1972.98.123.
14. Eliasson B and Kogelschatz U 1991 IEEE Trans. Plasma Sci. 19 309–323, doi:10.1109/27.106829, abstract only.
15. Kogelschatz U 2003 Plasma Chem. Plasma Process. 23 1–46, doi:10.1023/A:1022470901385, abstract only.
16. Itikawa Y 2009 J. Phys. Chem. Ref. Data 38 1–20, doi:10.1063/1.3025886, not accessed.
17. Gousset G, Ferreira C M, Pinheiro M, Sá P A, Touzeau M, Vialle M and Loureiro J 1991 J. Phys. D 24 290–300, doi:10.1088/0022-3727/24/3/010, cross section used through the IST-Lisbon file.
18. Homola T, Prukner V, Hoffer P and Šimek M 2020 Plasma Sources Sci. Technol. 29 095014, doi:10.1088/1361-6595/aba987.
19. Huang G 2016 Dielectric barrier discharges for ozone generation, PhD thesis, University of Strathclyde, https://stax.strath.ac.uk/downloads/4t64gn45n.
20. Tabata N and Yagi S 1976 Trans. IEE Japan B 96 43–50, J-STAGE full text.
21. Tabata N, Tanaka M and Yagi S 1977 Trans. IEE Japan B 97 100–106, J-STAGE full text.
22. Šimek M, Pekárek S and Prukner V 2010 Plasma Chem. Plasma Process. 30 607, doi:10.1007/s11090-010-9245-4, abstract only.
23. Šimek M, Pekárek S and Prukner V 2012 Plasma Chem. Plasma Process. 32 743, doi:10.1007/s11090-012-9382-z, abstract only.
