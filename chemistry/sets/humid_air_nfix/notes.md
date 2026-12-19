# Humid-air nitrogen fixation add-on with gas–liquid transfer

This set was compiled on 2026-12-03 as an extension of the dry-air ozone and NOx mechanism in `chemistry/mechanism.csv`, which holds 201 reactions among 26 species. The add-on covered humid air with 0–3% H2O at atmospheric pressure, the formation of HNO2 and HNO3 in the gas, and the transfer of the oxidised nitrogen and the reactive oxygen species into a water electrode, as needed for plasma agriculture and plasma-activated water (PAW).

## 1. Files and how to read them

| File | Content |
|---|---|
| `mechanism_humid_addon.csv` | 171 new gas-phase rows H001–H171 in exactly the format of `chemistry/mechanism.csv` |
| `mechanism_humid_addon_eH2O_fallback.csv` | 5 analytic e + H2O rates HF001–HF005, to be used only until H2O cross sections are loaded |
| `existing_rows_humid_changes.csv` | the 17 items of the dry mechanism that change in humid air |
| `species.csv` | the 21 new species with charge, mass, composition, diffusion coefficient and mobility |
| `liquid_transfer.csv` | Henry constants, their temperature coefficients and uptake coefficients for 18 species |
| `liquid_reactions.csv` | 44 aqueous reactions for nitrite, nitrate, H2O2 and peroxynitrous acid |
| `make_mechanism.py`, `make_liquid.py` | generators that hold every rate in the units of its source together with the conversion to SI |
| `check_balance.py` | element and charge balance of any of the reaction files |
| `build_output.txt` | the recorded output of the three scripts |
| `lxcat/NEEDED.md` | the H2O cross sections that still have to be downloaded by hand |

The conventions of the dry file were kept unchanged, so that the two files can be concatenated. Rate coefficients follow k = A_SI (T/300)^b exp(−C_K/T), where T is the variable named in `temperature_variable`, and A_SI is in m3 s−1 for two-body rows, in m6 s−1 for three-body rows and in s−1 for unimolecular rows. Rows of type `ion_field` used the ion temperature Tion, as the dry file did for ion conversion and clustering, so that the water clusters break up in high-field regions and reduce to the source values at zero field. The pressure-dependent reactions were folded in at the same fixed density of 2.446 × 10^25 m−3 as the dry fall-off rows, fitted over 300–500 K with a largest deviation of 1.3%, and they carry the keyword FALLOFF and the Troe parameters in the notes column.

Status V was given only to rows whose value was read this session in the cited source or in a compilation that was itself read. Status L was given to the seven electron-impact rows on H2O, whose products are defined but whose rate has to come from the Boltzmann solver once the LXCat cross sections described in Section 6 are available. Three reaction strings appear twice on purpose, namely the two dissociative-attachment channels that both end in OHm + H, the two H2O3p + H2O channels and the two water-enhancement terms of HO2 + HO2, and in each case the rows describe different physical channels that must be summed.

Eleven rows carry the keyword OPTIONAL_NH in the notes column, and they describe N(2D) + H2O → NH + OH and the main NH reactions, and they should be loaded only together with the species NH, because the reaction removes N(2D) that would otherwise form NO with O2. The generator was run with `python3 make_mechanism.py mechanism_humid_addon.csv mechanism_humid_addon_eH2O_fallback.csv`, followed by `python3 make_liquid.py` and by `python3 check_balance.py species.csv mechanism_humid_addon.csv mechanism_humid_addon_eH2O_fallback.csv liquid_reactions.csv`, which found all 220 rows balanced in elements and charge, as recorded in `build_output.txt`.

## 2. Literature survey and what was read

The neutral HOx and HOx–NOx rates were taken from Table 1 and the data sheets of the IUPAC evaluation by Atkinson et al. [1], which was read from the open ACP PDF. The data sheets supplied the water enhancement of HO2 + HO2, the three-parameter form of OH + HNO3 and the high-pressure limit of H + O2 + M, which Table 1 does not give, and in total thirty-eight rows came from this source.

The table of Sakiyama et al. [2] was read in full from the journal PDF, and it supplied the H-atom and HNO reactions that are not in IUPAC Table 1, the N2(A) + H2O quenching, the OH− detachment reactions, the e + NO+ recombination and the diffusion coefficients of Table 3. Sakiyama et al. carried no protonated water clusters, so the water-ion chemistry was taken from the He/H2O global model of Liu et al. [3], whose Table A1 gives explicit clustering and declustering rates up to H15O7+ taken from Sieck, Herron and Green [4], together with cluster recombination rates.

The appendix tables of Van Gaens and Bogaerts [5] were read in full, and they supplied the charge transfer from N2+, N4+ and O4+ to H2O and to NO, the conversion of H2O3+, the quenching of N2(a′) by H2O and the NH reactions. Van Gaens and Bogaerts gave the clustering rates of Sieck et al. [4] only by reference, and their termolecular neutral rates are low-pressure limits, so the IUPAC fall-off expressions were preferred wherever both were available.

The liquid chemistry was read from Table 2 of Lietz and Kushner [6] and from the 2017 corrigendum [7], which removed three incorrect water-equilibrium reactions and corrected one product. Table 1 of the same paper gave the dimensionless Henry constants that were compared with the compilation of Sander [8]. The Sander values and the mass accommodation coefficients of the IUPAC evaluation of uptake on liquid surfaces by Ammann et al. [9] were read from the open ACP PDFs.

The questions on NO formation, energy cost and PAW composition were answered from the reviews of Bogaerts and Neyts [10], Rouwenhorst et al. [11] and Kelly and Bogaerts [12], from the DBD studies of Abdelaziz and Kim [13], Shimizu et al. [14] and Pavlovich et al. [15], from the gliding-arc study of Vervloessem et al. [16], from the glow-discharge study of Pei et al. [17], and from the PAW measurements of Traylor et al. [18], Lukes et al. [19], Judée et al. [20] and Liu et al. [21].

Several of the sources that were sought could not be read this session, and none of their values entered the files. The JPL 19-5 evaluation [22] again failed to resolve, the Springer pages for Sieck et al. [4] and for Herron and Green [23] returned HTML instead of the article, and the NIST reprint of Herron [24] could not be located. The Itikawa and Mason review [25] returned an HTML page from AIP, the reviews of Cherkasov et al. and of Patil et al. and the measurement of Pei et al. 2019 were behind publisher access, and the ACS page of Davidovits et al. returned an access error.

## 3. Species and lumping

The new species were H2O, H, OH, HO2, H2O2, H2, HNO, HNO2, HNO3, HO2NO2, N2O3, N2O4, H2Op, H3Op, H5O2p, H7O3p, H9O4p, H2O3p, NOp and OHm, together with NH for the optional block. N2O3 and N2O4 were added although they were absent from the dry set, because they set the NO–NO2 hydrolysis route into water. Water was treated as a third background gas whose mole fraction scales the N2 and O2 densities, and saturation over water at 300 K corresponds to about 3.5% at 1 atm.

Protonated water clusters were lumped into three explicit ions and one terminal ion, so that H3O+ was clustered to H5O2+, H7O3+ and then to H9O4p, which stood for every H3O+(H2O)n with n ≥ 3, because Liu et al. [3] kept clusters up to H13O6+ in their high-water reduced model and their recombination coefficients for n = 3–6 differ by only 11%. With the Liu et al. rates, the equilibrium ratio of H11O5+ to H9O4+ was about 130 at 1% H2O and 400 at 3% H2O at 300 K, so the lumped ion represents mostly the larger clusters, which recombine at 4 × 10−6 cm3 s−1 rather than the 3.6 × 10−6 cm3 s−1 used here. The higher clusters can be restored from Liu et al. [3] reactions 250–255 if their mobility is needed.

H4O2+ was not carried, because it is converted into H5O2+ + OH within about a nanosecond, and the channel H2O3+ + H2O → H4O2+ + O2 was mapped onto H3O+ + OH + O2. H− was not carried either, because it converts into OH− within about a nanosecond at 1% H2O, and the dissociative attachment to H− + OH was mapped onto OH− + H, which conserves charge and elements but omits the net H2 and OH. Dissociative ionization of H2O into OH+, H+ and O+ was mapped onto H2O+, because those ions react with H2O at gas-kinetic rates.

NO+ was added, because the dry file showed that it becomes the terminal positive ion once NO exceeds about 100 ppm. NO2+ and the anions NO2− and NO3− were not added, and the hydration of NO+ that converts it to H3O+ clusters and HNO2 was left out, because the rates of Sieck et al. [4] could not be read. Anion hydration, for example O2−(H2O)n and OH−(H2O)n, was also not included, which is a known simplification for 1–3% H2O.

Diffusion coefficients were taken from Table 3 of Sakiyama et al. [2], and ion mobilities were derived from them with the Einstein relation at 300 K, which is how Sakiyama et al. had obtained their ion coefficients. No value was read for the clusters, for H2O3+, for HO2NO2 or for NH, and the `source` column of `species.csv` marks the surrogate that was used, which was O4+ for the cluster ions, N2O3 for HO2NO2 and OH for NH.

## 4. Reaction groups

The seven electron-impact rows on H2O cover total ionization, neutral dissociation into OH + H and into O + 2H, dissociative attachment into OH−, H− and O−, and the energy loss of rotational and vibrational excitation. The fallback file holds the BOLSIG+ fits of Sakiyama et al. [2] for 79/20/1 N2/O2/H2O, converted from their mean-energy form A ε^B exp(−C/ε) to the Te form of the model with ε = 3kTe/2e. These fits are only valid for humid air near 1% H2O and should replace rows H001, H002, H004, H005 and H006 only while no H2O cross sections are loaded.

The electron–ion recombination rows used the Liu et al. [3] coefficients for H2O+, H3O+, H2O3+ and the clusters, converted from Te in eV to the (Te/300 K)^b form, and the Sakiyama et al. [2] coefficients for NO+, whose sum equals the Kossyi value. The ion–molecule block converts N2+, N4+, O2+ and O4+ into H2O+ or H2O3+ and then into H3O+ and its clusters. At 1% H2O and 300 K, O2+ + H2O + M ran at 1.6 × 10^9 s−1 against about 4.6 × 10^8 s−1 for the three dry clustering rows R082–R084, so most of the O2+ that is formed ends up in protonated water clusters.

Ion–ion recombination followed the convention of the dry file, which is 2 × 10−7 (300/T)^0.5 cm3 s−1 for pairs of simple ions with an added three-body term of 2 × 10−25 (300/T)^2.5 cm6 s−1 for O−, O2− and OH−, and 1 × 10−7 cm3 s−1 for any pair that includes a cluster ion. The neutral products were chosen as in Van Gaens and Bogaerts [5], so that H3O+ gives H + H2O and the clusters give H + nH2O. The 51 recombination rows therefore inherit the uncertainty discussed as conflict C11 of the dry notes.

The neutral block contains the full IUPAC HOx cycle, the formation of HNO2 by OH + NO + M, of HNO3 by OH + NO2 + M and of HO2NO2 by HO2 + NO2 + M, the NO2–NO2 and NO–NO2 association to N2O4 and N2O3, and the hydrolysis of N2O5 by one and two water molecules. At 300 K and 1 atm the effective rate coefficients were 9.6 × 10−12 cm3 s−1 for OH + NO and 1.14 × 10−11 cm3 s−1 for OH + NO2, so that 1 ppm of OH converts NO and NO2 into HNO2 and HNO3 with a time constant of about 4 ms. HO2 + HO2 was written as four rows, which reproduce the IUPAC two-term expression and its water enhancement factor 1 + 1.4 × 10−21 [H2O] exp(2200/T), and this factor reached 2.5 at 3% H2O and 300 K.

## 5. NO formation channels at DBD conditions

The literature that was read agreed that NO in a DBD is formed mainly through electronically excited nitrogen and atomic nitrogen rather than through vibrationally excited N2. Bogaerts and Neyts [10] stated that DBDs, with reduced fields above 100–200 Td, are less efficient in N2 vibrational excitation and that NOx synthesis in a DBD involves charged and electronically excited species, while they attributed the vibrational window of 5–100 Td to gliding arcs and microwave plasmas. Rouwenhorst et al. [11] explained the poor energy efficiency of DBDs by the same high reduced field, which drives electronic excitation instead of the vibrationally induced Zeldovich mechanism.

Abdelaziz and Kim [13] concluded for a nanosecond-pulsed DBD in N2/O2 with 0.1–12.5% H2O that N2(A) and N(2D) play the dominant roles, with N2(A) + O → NO + N(2D) singled out, while ground-state N contributes only at very high temperature. They also listed water-derived NO channels through OH, HO2 and NH, namely N + OH → NO + H at 4.7 × 10−11 cm3 s−1, N + HO2 → NO + OH at 2.2 × 10−11 cm3 s−1, NH + O → NO + H at 6.6 × 10−11 cm3 s−1 and N(2D) + H2O → NH + OH at 2.5 × 10−10 cm3 s−1. Lietz and Kushner [6] found that NO in a humid-air DBD over water formed first by N + O2 and in later pulses mainly by N2(A) + N2O, which is row R153 of the dry file, and Jayanarasimhan et al. [26] reported for a humid N2 glow that N + OH formed NO at both low and high humidity while N2(A) became negligible as humidity rose.

The evidence for the vibrational route came from surface DBDs operated above about 0.1 W cm−2. Shimizu et al. [14] attributed the ozone collapse at that power to NO formed by N2(v > 12) + O, fitted a rate of 1.0 × 10−17 m3 s−1 with a vibrational temperature of 4700 K, and reported about 3000 K from optical emission. Pavlovich et al. [15] repeated this interpretation for the transition between the ozone mode below about 0.20 W cm−2 and the NOx mode above about 0.25 W cm−2. Sakiyama et al. [2] stated that their low-power model assumed no role for vibrationally excited molecules.

On this evidence, N + OH → NO + H and N + HO2 → NO + OH were added as regular rows, N(2D) + H2O was added only as an optional row, and no N2(v) row was added. The Zeldovich step N2(v) + O requires a vibrational kinetics model of N2 that the present species set does not have, and the only DBD rate found was a two-parameter fit to a single experiment over minutes of operation, which lies far beyond the millisecond horizon of the 1D model. N2(A) + O → NO + N(2D), which is row R146 of the dry file, was confirmed as the key DBD channel by Abdelaziz and Kim [13] and remains the first target of any sensitivity test.

## 6. LXCat datasets needed

The Itikawa set, based on the evaluation of Itikawa and Mason [25], was the primary set that the model needs, and the Triniti and Hayashi sets were requested as cross-checks. The download was attempted but could not be scripted, because every page of lxcat.net, including the download page, was protected by a Cloudflare Turnstile challenge. The LoKI-B repository was also checked and was found to ship no H2O set, so no cross-section data were written, and `lxcat/NEEDED.md` lists the files, the process labels that rows H001–H007 expect, and the treatment of partial and total ionization.

The local copy of `air_Phelps.txt` named in the request was not found under `scan1d/template/constant/crossSections/` on this machine, so the label format of the new rows was matched to the `lxcat_process` column of the dry mechanism rather than to the file itself. The rotational cross section of H2O dominates the momentum and energy loss of slow electrons, so the Boltzmann tables of the dry rows R001–R027 have to be recomputed for every water fraction that is simulated.

## 7. Gas–liquid transfer data

`liquid_transfer.csv` gives, for each species, the dimensionless Henry constant Hcc = c_liquid/c_gas at 300 K, the value printed in Table 1 of Lietz and Kushner [6] in the column henry_lietz2016, which was added by hand after `make_liquid.py` and must be kept if that script is run again, and the temperature coefficient B = d ln Hcp/d(1/T) in kelvin and the mass accommodation or uptake coefficient γ. Hcc was computed as Hcp R T from the first-listed value in Table 6 of Sander [8], after correcting Hcp from 298.15 K to 300 K with B, and the notes column records the Sander type code, the original reference and the Lietz and Kushner value. The γ values are the αb or γ of the IUPAC evaluation [9] for pure water surfaces, and lower bounds were kept as lower bounds.

The Sander values agreed with Table 1 of Lietz and Kushner [6] within a factor of 1.3 for O3, NO, NO2, N2O4, N2O5, HNO2, H2O2, N2O, H2, O2 and N2. For HNO3, HO2, N2O3, NO3 and HO2NO2 the two disagreed by factors of 2.2 to 370, because Lietz and Kushner used a value further down the Sander list, and the H-atom value of 6.48 × 10^3 in their Table 1 was almost certainly an exponent error for 6.48 × 10−3. The Sander first-listed value was used in every case and the alternative is given in the notes column.

HNO3, HNO2 and HO2 are acids, and the tabulated Henry constants are intrinsic values for the undissociated form, so the effective uptake is larger whenever the liquid pH exceeds the pKa. The acid–base pairs in `liquid_reactions.csv` handle this explicitly, and a model that does not carry the liquid ions should use an effective constant Hcc(1 + Ka/[H+]).

`liquid_reactions.csv` holds 44 reactions from Lietz and Kushner [6, 7], given both in their published cm3 units and in molar units, and it covers the acid–base equilibria of water, HNO2, HNO3, HO2, ONOOH and HO2NO2, the hydrolysis of NO2, N2O3, N2O4 and N2O5, the formation and decay of ONOOH and ONOO−, the oxidation of nitrite by O3 and by H2O2 in acid, and the OH–H2O2 cycle. The rate of H2O2 + NO2− + H3O+ → ONOOH, 3.04 × 10−39 cm6 s−1, corresponded to 1.10 × 10^3 M−2 s−1, which agreed with the value of 1.1 × 10^3 M−2 s−1 that Lukes et al. [19] fitted to their measurements.

## 8. Conflicts between sources

| No. | Item | Values found | Choice and reason |
|---|---|---|---|
| N1 | N + OH → NO + H | 4.7e-11 in Van Gaens and Bogaerts [5] and in Abdelaziz and Kim [13]; 7.5e-11 in Sakiyama et al. [2] from Capitelli et al. | 4.7e-11. No evaluated value was read because JPL 19-5 was not accessible, so this is the first NO-channel sensitivity case in humid air. |
| N2 | N2(A) + H2O | 5e-14 to N2 + OH + H in Sakiyama et al. [2]; 6e-14 to the same products plus a physical quenching of 2.1e-10 in Van Gaens and Bogaerts [5] | Sakiyama. The 2.1e-10 value appears in a block of identical 2.1e-10 entries for several partners and was not supported elsewhere. |
| N3 | N(2D) + H2O → NH + OH | 2.5e-10 in Van Gaens and Bogaerts [5] and Abdelaziz and Kim [13]; absent from Sakiyama et al. [2] | Optional row. At 3% H2O it removes N(2D) about seven times faster than N(2D) + O2 does. |
| N4 | e + H3O+ | Liu et al. [3] 1.6e-7 Te[eV]^−0.5 in total; Van Gaens and Bogaerts [5] 1.0e-7 Te^−0.7 in total; Sakiyama et al. [2] 5.46e-12 Te[K]^−0.5 m3 s−1 | Liu et al. At 2 eV these give 1.1e-7, 6e-8 and 3.6e-8 cm3 s−1, so the spread is a factor of three. |
| N5 | H2O3+ + H2O → H3O+ + OH + O2 | 1.3e-9 in Van Gaens and Bogaerts [5] from Sieck et al.; 3e-10 in Liu et al. [3] | Van Gaens and Bogaerts, because Sieck et al. is a humid-air evaluation. |
| N6 | OH− + O3 | 9e-10 to O3− + OH in Sakiyama et al. [2]; 1.08e-11 to O2− + HO2 in Van Gaens and Bogaerts [5] | Sakiyama. |
| N7 | OH− + O → HO2 + e | 2e-10 in Sakiyama et al. [2]; 4e-10 (T/300)^0.5 in Van Gaens and Bogaerts [5] | Sakiyama. |
| N8 | H + NO + M → HNO + M | 2.7e-32 cm6 s−1 at 300 K in Sakiyama et al. [2]; 6.0e-32 in Van Gaens and Bogaerts [5] | Sakiyama. |
| N9 | N + HO2 → NO + OH | 1.7e-11 exp(−1000/T) in Sakiyama et al. [2], 6.1e-13 at 300 K; 2.2e-11 in Abdelaziz and Kim [13] | Sakiyama, whose value is 36 times lower; this channel deserves a sensitivity case. |
| N10 | NH + O → NO + H | 1.16e-10 in Van Gaens and Bogaerts [5]; 6.6e-11 in Abdelaziz and Kim [13] | Van Gaens and Bogaerts, in the optional block. |
| N11 | HO2 + NO3 | IUPAC total 4.0e-12 with OH + NO2 + O2 as the main channel; Sakiyama et al. 4.8e-12 and 9.2e-13 to OH + NO2 + O2 and HNO3 + O2 | IUPAC with a branching of one. |
| N12 | H + O3 | 2.8e-11 (T/300)^0.75 to OH + O2 in Sakiyama et al. [2]; 2.71e-11 (T/300)^0.75 plus 7.5e-13 to HO2 + O in Van Gaens and Bogaerts [5] | Sakiyama. |
| N13 | e + H2O3+ products | H2O + O2 in Liu et al. [3]; H + OH + O2 at the same rate in Van Gaens and Bogaerts [5] | Liu et al. |
| N14 | Henry constants | Sander [8] and Lietz and Kushner [6] differ by 2.2 to 370 for HNO3, HO2, N2O3, NO3 and HO2NO2, and the H-atom value in Lietz and Kushner carries an exponent error | Sander first-listed values; alternatives in the notes column. |
| N15 | Lietz and Kushner Table 2 | H3O+ + NO2− printed with the products H + HO2 + H2O, which are not nitrogen-balanced; NO + NO + O2 listed twice at 6.28e-36 and 7.7e-36; NO + HO2 listed both to HNO3 and to ONOOH at 5.33e-12; O2− + NO2− + H2O → NO2 + 2OH− not oxygen-balanced | Products of the first corrected to HNO2 + H2O, because the rate with the forward dissociation gives pKa 3.39; the 6.28e-36 entry kept; both NO + HO2 channels kept with a note; the unbalanced row omitted. |
| N16 | Lietz and Kushner corrigendum [7] | The two new water rows are printed with the unit s−1 | Read as cm3 s−1, which is the table convention and reproduces Kw = 10−14. |
| N17 | IUPAC reaction 64 | Table 1 prints N2O5 + 2H2O → HNO3 + H2O | The data sheet gives 2HNO3 + H2O, which was used. |
| N18 | NO formation route | Electronic and atomic channels in Bogaerts and Neyts [10], Rouwenhorst et al. [11] and Abdelaziz and Kim [13]; N2(v) + O in surface DBDs above 0.1 W cm−2 in Shimizu et al. [14] | No N2(v) row, for the reasons given in Section 5. |

## 9. Unverified items

No rate was read for NO+ + H2O + M and the following steps that turn NO+ into H3O+(H2O)n and HNO2, for O2+N2 + H2O, for three-body attachment e + O2 + H2O, or for H2O as a third body in O + O2 + M and in the fall-off reactions, and all of these were left out. Van Gaens and Bogaerts [5] used an estimated factor of five relative to O2 for H2O as the third body in O + O2 + M, which was not adopted. The gas-phase hydrolysis rates of N2O3 and N2O4 given by Van Gaens and Bogaerts [5], 6.29 × 10−11 exp(−4471/T) and 4.18 × 10−10 exp(−5830/T) cm3 s−1, were also left out, because no evaluated gas-phase value was read and Lietz and Kushner [6] treated the same hydrolysis steps in the liquid.

The mobilities of the cluster ions, of H2O3+ and the diffusion coefficients of HO2NO2 and NH are surrogates, and the H2O cross sections are still missing. The extrapolation of the IUPAC expressions above their stated ranges, which end at 300–400 K for most of the HOx rows and at 300 K for HO2NO2 decomposition, remains a source of uncertainty for a hot filament. The Pei et al. 2019 DBD energy cost of 56–140 MJ/mol N in Table 2 could not be confirmed in the original, because Rouwenhorst et al. [11] attributed it to a DBD while Kelly and Bogaerts [12] gave the same numbers for a combined row of DBD, spark, glow and propeller arc.

## 10. Benchmark data

The energy cost of NOx formation is the main figure of merit for nitrogen fixation, and the reference values and the reported plasma results that were read this session are listed below in MJ per mole of fixed nitrogen.

| Process or discharge | Gas and product | Energy cost, MJ/mol N | Source |
|---|---|---|---|
| Haber–Bosch, best available | NH3 | 0.48 to 0.6, with a theoretical minimum of 0.35 | [10], [11] Table 1 |
| Birkeland–Eyde arc | 1–2% NO | 2.4 to 3.1 | [10], [11] |
| Non-thermal plasma, vibrationally promoted Zeldovich only | NO | 0.2 theoretical | [11], [16] citing Rusanov, Fridman and Sholin 1981 |
| Gliding arc plasmatron | 1.5% NOx | 3.6 measured, 0.5 modelled potential | [16] |
| Microwave plasma | about 3.8% NOx in air | about 2 | [12] |
| Pulsed microwave, low pressure | 6% NO | 0.60 | [10] Table 2 |
| DC glow, pin to pin | NO 3117, NO2 213, HONO 47 ppm | 2.8 to 3.5 at best | [17] |
| Packed-bed DBD with γ-Al2O3 | 0.5% NOx | 18 | [10] Table 2, [11] Table 2 |
| DBD in air | 0.6% NOx | 56 to 140 | [11] Table 2, see Section 9 |
| Corona | NOx | up to 1638 | [10] Table 2 |

These numbers showed that a plain DBD cost one to two orders of magnitude more energy per fixed nitrogen than Haber–Bosch or a gliding arc, which is consistent with the electronic rather than vibrational NO route described in Section 5. A DBD model built with this mechanism should therefore be judged against costs of order 20–150 MJ/mol N rather than against the vibrational limit.

Measured PAW compositions from air DBDs and related discharges are listed below, with concentrations in mM unless stated otherwise.

| Source | Discharge and treatment | pH | H2O2 | NO2− | NO3− |
|---|---|---|---|---|---|
| Traylor et al. 2011 [18] | indirect surface DBD in air, 5 W, 10 mL distilled water, 20 min | about 2.7 | about 0.1 | 1.2, falling to 2 µM in 2 days | 1.2, rising to 3 |
| Lukes et al. 2014 [19] | pulsed discharge over 900 mL water, N2/O2 with 20% O2, pH 6.9 buffer | 6.9 | 0.21 | 0.10 | 0.14 |
| Lukes et al. 2014 [19] | the same discharge with a pH 3.3 buffer | 3.3 | 0.20 | 0.09 | 0.13 |
| Pavlovich et al. 2013 [15], via [19] Table 5 | surface DBD, 150 µL PBS, 0.02–0.4 W cm−2, up to 300 s | 6.5 | 0.08 | 3.5 | 3.0 |
| Oehmigen et al. 2010, via [19] Table 5 | DBD over saline or deionised water | 3.0 or 2.7 | 0.07 | 0.03 | 0.8 |
| Judée et al. 2018 [20] | rod-array DBD over 50 mL tap water, 12 kV, 500 Hz, 30 min | 7.8 to 7.6 | up to 1.85 | 0.175 at 10 min, 0.126 at 30 min | 3.55 |
| Liu Z C et al. 2015 [21] | surface micro-discharge, 0.05 W cm−2, 1 cm water, 100 s, model validated by experiment | 4.7 | 2.66 µM | 2.21 nM | 23 µM |
| Lietz and Kushner 2016 [6] | model of a humid-air DBD over a thin water layer, 5000 pulses and 5 min afterglow | 4.1 | figures only | figures only | HNO3 is the main acid |

The data showed that unbuffered water treated by an air DBD acidified to pH 2.7–4.7, that nitrate always accumulated, and that nitrite survived only in buffered or tap water, because in acid it is converted to nitrate through ONOOH. These observations matched the liquid mechanism, in which H2O2 + NO2− + H3O+ and O3 + NO2− are the main nitrite sinks, and they make the nitrate-to-nitrite ratio and the final pH the most useful checks of a coupled gas–liquid model.

## 11. Proposed representation of the water surface in a 0D or 1D model

The water surface should be treated as a boundary at which each soluble species i leaves the gas with a net flux that is limited both by interfacial kinetics and by the approach to Henry equilibrium. A suitable form is Γ_i = k_i (n_i,g − n_i,l / Hcc_i), in which n_i,g is the gas density next to the surface, n_i,l is the liquid density just below it and Hcc_i is the dimensionless Henry constant of `liquid_transfer.csv`. The transfer velocity k_i combines a kinetic and a diffusive resistance as 1/k_i = 4/(γ_i v̄_i) + δ/D_i, where v̄_i = (8 k_B T/π m_i)^½ is the mean thermal speed, γ_i is the uptake coefficient, D_i is the gas diffusion coefficient of `species.csv` and δ is the distance between the surface and the first gas-phase node in a 1D model or the diffusion length Λ in a 0D model.

In a 1D fluid model the same expression should be imposed as a flux boundary condition, −D_i ∂n_i/∂x = Γ_i, so that the gas-side diffusion resistance is resolved by the mesh and δ is then set to zero in k_i. The flux is positive into the water while n_i,l < Hcc_i n_i,g, and it reverses when the liquid becomes oversaturated, which reproduces the sticking-coefficient model of Lietz and Kushner [6], in which S_i = (h_i n_i,g − n_i,l)/(h_i n_i,g) multiplies the diffusion flux. Species with Hcc of order 10^6, namely HNO3 and H2O2, and the strongly reactive radicals OH and HO2, never approach saturation and can be treated as fully absorbed, whereas O3, NO and NO2, whose Hcc is below unity, can approach saturation in a thin liquid layer and are then limited by the liquid reactions that remove them.

On the liquid side, the simplest consistent choice is a well-mixed volume V_l with interface area A_l, so that dn_i,l/dt = Γ_i A_l/V_l plus the liquid reactions, which is the approach of Lietz and Kushner [6]. A thin liquid boundary layer of a few tens of micrometres becomes necessary when the treatment time is shorter than the diffusion time across the liquid depth, because short-lived species such as ONOOH and N2O3 then react before they mix. The acid–base reactions of `liquid_reactions.csv` should be kept in the liquid, because they set the pH and therefore the effective solubility of HNO2 and HO2.

Evaporation should be represented as a source of H2O at the surface with the flux Γ_H2O = k_H2O (n_sat(T_l) − n_H2O,g), where n_sat is the saturated vapour density at the liquid temperature, which corresponds to a mole fraction of about 3.5% at 300 K and 1 atm. Lietz and Kushner [6] used the same driving difference with a diffusion-limited coefficient D/Λ^2 scaled by the plasma volume to surface ratio, and they neglected the resulting loss of liquid mass, which is a reasonable approximation for millisecond to minute time scales. In the 1D model, a Dirichlet condition n_H2O = n_sat at the water surface is equivalent when the evaporation coefficient is large, and it keeps the water profile consistent with the H2O background used for the Boltzmann tables.

## 12. References

1. Atkinson R, Baulch D L, Cox R A, Crowley J N, Hampson R F, Hynes R G, Jenkin M E, Rossi M J and Troe J 2004 Evaluated kinetic and photochemical data for atmospheric chemistry, Volume I. Atmos. Chem. Phys. 4 1461–1738. doi:10.5194/acp-4-1461-2004. Table 1 and data sheets read.
2. Sakiyama Y, Graves D B, Chang H-W, Shimizu T and Morfill G E 2012 Plasma chemistry model of surface microdischarge in humid air and dynamics of reactive neutral species. J. Phys. D: Appl. Phys. 45 425201. doi:10.1088/0022-3727/45/42/425201. Tables 1–3 read.
3. Liu D X, Bruggeman P, Iza F, Rong M Z and Kong M G 2010 Global model of low-temperature atmospheric-pressure He + H2O plasmas. Plasma Sources Sci. Technol. 19 025018. doi:10.1088/0963-0252/19/2/025018. Tables 1 and A1 read.
4. Sieck L W, Herron J T and Green D S 2000 Chemical kinetics database and predictive schemes for humid air plasma chemistry. Part I. Plasma Chem. Plasma Process. 20 235–258. doi:10.1023/A:1007021207704. Not read, values used through [3] and [5].
5. Van Gaens W and Bogaerts A 2013 Kinetic modelling for an atmospheric pressure argon plasma jet in humid air. J. Phys. D: Appl. Phys. 46 275201. doi:10.1088/0022-3727/46/27/275201. Appendix tables read.
6. Lietz A M and Kushner M J 2016 Air plasma treatment of liquid covered tissue, long timescale chemistry. J. Phys. D: Appl. Phys. 49 425204. doi:10.1088/0022-3727/49/42/425204. Tables 1 and 2 and Section 2 read.
7. Lietz A M and Kushner M J 2017 Corrigendum. J. Phys. D: Appl. Phys. 50 119501. doi:10.1088/1361-6463/aa5c2e. Read.
8. Sander R 2015 Compilation of Henry's law constants (version 4.0) for water as solvent. Atmos. Chem. Phys. 15 4399–4981. doi:10.5194/acp-15-4399-2015. Table 6 read.
9. Ammann M, Cox R A, Crowley J N, Jenkin M E, Mellouki A, Rossi M J, Troe J and Wallington T J 2013 Evaluated kinetic and photochemical data for atmospheric chemistry, Volume VI, heterogeneous reactions with liquid substrates. Atmos. Chem. Phys. 13 8045–8228. doi:10.5194/acp-13-8045-2013. Summary of Appendix A1 and data sheets read.
10. Bogaerts A and Neyts E C 2018 Plasma technology, an emerging technology for energy storage. ACS Energy Lett. 3 1013–1027. doi:10.1021/acsenergylett.8b00184.
11. Rouwenhorst K H R, Jardali F, Bogaerts A and Lefferts L 2021 From the Birkeland–Eyde process towards energy-efficient plasma-based NOX synthesis, a techno-economic analysis. Energy Environ. Sci. 14 2520–2534. doi:10.1039/d0ee03763j.
12. Kelly S and Bogaerts A 2021 Nitrogen fixation in an electrode-free microwave plasma. Joule 5 3006–3030. doi:10.1016/j.joule.2021.09.009.
13. Abdelaziz A A and Kim H-H 2020 Temperature-dependent behavior of nitrogen fixation in nanopulsed dielectric barrier discharge operated at different humidity levels and oxygen contents. J. Phys. D: Appl. Phys. 53 114001. doi:10.1088/1361-6463/ab5c78.
14. Shimizu T, Sakiyama Y, Graves D B, Zimmermann J L and Morfill G E 2012 The dynamics of ozone generation and mode transition in air surface micro-discharge plasma at atmospheric pressure. New J. Phys. 14 103028. doi:10.1088/1367-2630/14/10/103028.
15. Pavlovich M J, Chang H-W, Sakiyama Y, Clark D S and Graves D B 2013 Ozone correlates with antibacterial effects from indirect air dielectric barrier discharge treatment of water. J. Phys. D: Appl. Phys. 46 145202. doi:10.1088/0022-3727/46/14/145202.
16. Vervloessem E, Aghaei M, Jardali F, Hafezkhiabani N and Bogaerts A 2020 Plasma-based N2 fixation into NOx, insights from modeling toward optimum yields and energy costs in a gliding arc plasmatron. ACS Sustainable Chem. Eng. 8 9711–9720. doi:10.1021/acssuschemeng.0c01815.
17. Pei X, Gidon D and Graves D B 2020 Specific energy cost for nitrogen fixation as NOx using DC glow discharge in air. J. Phys. D: Appl. Phys. 53 044002. doi:10.1088/1361-6463/ab5095.
18. Traylor M J, Pavlovich M J, Karim S, Hait P, Sakiyama Y, Clark D S and Graves D B 2011 Long-term antibacterial efficacy of air plasma-activated water. J. Phys. D: Appl. Phys. 44 472001. doi:10.1088/0022-3727/44/47/472001.
19. Lukes P, Dolezalova E, Sisrova I and Clupek M 2014 Aqueous-phase chemistry and bactericidal effects from an air discharge plasma in contact with water, evidence for the formation of peroxynitrite through a pseudo-second-order post-discharge reaction of H2O2 and HNO2. Plasma Sources Sci. Technol. 23 015019. doi:10.1088/0963-0252/23/1/015019.
20. Judée F, Simon S, Bailly C and Dufour T 2018 Plasma-activation of tap water using DBD for agronomy applications, identification and quantification of long lifetime chemical species and production/consumption mechanisms. Water Res. 133 47–59. doi:10.1016/j.watres.2017.12.035. Read in the arXiv version 1802.06886.
21. Liu Z C, Liu D X, Chen C, Li D, Yang A J, Rong M Z, Chen H L and Kong M G 2015 Physicochemical processes in the indirect interaction between surface air plasma and deionized water. J. Phys. D: Appl. Phys. 48 495201. doi:10.1088/0022-3727/48/49/495201.
22. Burkholder J B et al. 2019 Chemical Kinetics and Photochemical Data for Use in Atmospheric Studies, Evaluation No. 19, JPL Publication 19-5. Not accessible this session.
23. Herron J T and Green D S 2001 Chemical kinetics database and predictive schemes for nonthermal humid air plasma chemistry. Part II. Plasma Chem. Plasma Process. 21 459–481. doi:10.1023/A:1011082611822. Not read.
24. Herron J T 1999 Evaluated chemical kinetics data for reactions of N(2D), N(2P), and N2(A3Σu+) in the gas phase. J. Phys. Chem. Ref. Data 28 1453–1483. doi:10.1063/1.556043. Not re-read this session.
25. Itikawa Y and Mason N 2005 Cross sections for electron collisions with water molecules. J. Phys. Chem. Ref. Data 34 1–22. doi:10.1063/1.1799251. Not accessible this session.
26. Jayanarasimhan A, Pierrard R, Peyres S M, Yatom S, Curreli D and Sankaran R M 2025 Insights into sustainable nitrogen fixation by gas-phase spectroscopic measurements and global modeling of reaction intermediates in humid nitrogen plasma. ACS Sustainable Chem. Eng. 13 140–150. doi:10.1021/acssuschemeng.4c05771. Read in the OSTI copy.
