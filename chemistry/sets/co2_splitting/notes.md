# co2_splitting chemistry set

This directory holds a CO2 splitting plasma chemistry for SOMAFOAM and for the harmonic-balance solver plasmaFoam_HB_log. It was built on 2026-12-07 by `make_mechanism.py`, which writes every file listed below from the LXCat data in `lxcat/` and from the rate expressions quoted in the script, so that the whole set can be regenerated with `python3 make_mechanism.py 21`.

## 1. Files

| file | content |
|---|---|
| `species.csv` | 45 species with charge, mass, formation enthalpy, Chapman-Enskog diffusion coefficient in CO2 at 1 atm and Langevin mobility |
| `mechanism_vib.csv` | 1400 reactions on 45 species, with 4 lumped symmetric levels (va to vd) and 21 asymmetric levels (v1 to v21) of CO2 |
| `mechanism_novib.csv` | 114 reactions on 20 species, in which CO2 vibration is an electron energy loss that is passed to the gas as heat |
| `boltzmann/co2_T300.npz` | two-term EEDFs of pure CO2 at 121 values of E/N from 0.3 to 3000 Td, with transport and 73 rate coefficients |
| `boltzmann/rates/<id>.dat` | 566 electron rate tables with columns E/N [Td], mean energy [eV] and k [m3/s] |
| `boltzmann/electrons.dat` | E/N, mean energy, muN, DN, elastic power coefficient and nu/N |
| `tables/<id>.dat` | 666 tables of k(Tg) for the V-T and V-V rates on Tg from 250 to 4000 K |
| `lxcat/` | the cross-section sets and LoKI-GM reaction files used, with `SHA256SUMS` |
| `check/` | the air comparison of the Boltzmann solver and the unverified 0D comparison with Kozák and Bogaerts in JSON |
| `tools/boltz2t.py`, `tools/make_tables.py` | the two-term Boltzmann solver and the table generator |
| `tools/conv_hb_co2.py` | the converter into an HB case, called by `dbd hb new --chem co2_splitting` |
| `zerod.py` | a 0D model with prescribed electrons, used for the comparison of section 7 |
| `check_balance.py` | the charge and element balance check of every row, whose log is `check_balance.log` |

The CSV columns are those of the other sets of the project with three additions. The column `bTe` holds the exponent of Te in eV for rates of the form A Te^bTe (Tg/300)^b, the column `heat_eV` holds the heat released to the gas per event, and the column `table` names the k(Tg) table or the electron rate table. Both files passed `check_balance.py` with no unbalanced row and no unknown species.

## 2. Electron-impact data

The cross sections were taken from the IST-Lisbon database on LXCat through the copies distributed with LoKI-GM at commit b93c971, which was cloned on 2026-12-07. The CO2 set carries the retrieval date 2 Jul 2026 in its header and is described by Grofulovic et al. 2016 J. Phys. D 49 395207 and by the update of Liu et al. 2025 Plasma Sources Sci. Technol. 34 035003. The CO set was retrieved on 23 Sep 2022 and is described by Ogloblina et al. 2020 Plasma Sources Sci. Technol. 29 015002, while the O2 set was retrieved on 26 Oct 2022. The O atom set and the e + O3 cross section of Gousset et al. 1991 were taken from the same commit. The SHA256 sums of all files are in `lxcat/SHA256SUMS`.

The EEDFs were computed with `tools/boltz2t.py`, a two-term solver written for this set after the method of Hagelaar and Pitchford 2005 Plasma Sources Sci. Technol. 14 722, with Scharfetter-Gummel fluxes in energy, exact overlap integrals for the inelastic terms, equal energy sharing in ionization, exponential temporal growth and superelastic collisions from CO2(010). As in LoKI-B, every non-elastic process of the IST-Lisbon file acts on CO2(000) with the population 1/(1 + x010) = 0.9254 at 300 K, the superelastic of the (010) excitation acts with the population 0.0746 and the elastic process acts on all CO2. The solver verification is reported in section 9, and the tables of `boltzmann/` were regenerated on 2026-12-07 after the two corrections that it produced. The regenerated pure CO2 EEDFs gave a critical reduced field, at which ionization balances attachment, of 89.4 Td, between the room-temperature breakdown field of about 86 Td attributed to Wang et al. and the range of 90 to 135 Td that arXiv 2211.00592 quotes from Hernández-Ávila et al., neither of which was read in the original.

The swarm parameters were compared with the scanning drift tube measurements of Vass, Korolov, Loffhagen, Pinhão and Donkó, arXiv 1611.07447, Tables 2 and 3, in `check/swarm_vass2017.txt` before the regeneration. The computed flux drift velocity was 7.6 % and 8.4 % below the measured drift velocity at 87.2 and 103 Td and 25 % to 29 % below it between 499 and 1030 Td. Part of the gap at high field is expected because the measurement gives bulk transport while the table holds flux transport, but the two-term approximation also contributes and the two were not separated, so this comparison is a validation of the cross-section set and not a verification of the solver.

The rates of CO, O2, O and O3 were evaluated with the pure CO2 EEDF, since these species were treated as trace targets that do not enter the Boltzmann equation. This assumption holds while conversion stays below roughly 10 % and must be revisited at higher conversion.

## 3. Vibrational scheme

The scheme follows Kozák and Bogaerts 2014 Plasma Sources Sci. Technol. 23 045004 (doi 10.1088/0963-0252/23/4/045004) with the scaling laws in the form of Koelman et al. 2017 Plasma Process. Polym. 14 1600155 (doi 10.1002/ppap.201600155). Four lumped symmetric levels va, vb, vc and vd at 0.083, 0.167, 0.252 and 0.339 eV were kept, with degeneracies 1, 3, 3 and 6 as in Koelman et al. The 21 asymmetric levels were computed from the anharmonic constants of Suzuki 1968 (omega3 2396.32, x33 -12.47, x23 -12.31 and x13 -19.82 cm^-1), which gave 0.2913 eV for v1 and 5.4671 eV for v21 and matched the values 0.29 and 5.47 eV listed by Kozák and Bogaerts.

Electron excitation of the symmetric levels used the IST-Lisbon cross sections of the corresponding CO2 states summed into each lump, and the superelastic rates followed from detailed balance with the lump degeneracy. Excitation among the asymmetric levels used the Fridman approximation, in which sigma_nm(e) equals sigma_01(e + E01 - dE) multiplied by exp(-0.5 (m - n - 1)), together with detailed balance for the reverse. Dissociation, CO(a) excitation and attachment from a vibrational level used the ground-state cross section shifted down by the level energy, and ionization from a vibrational level used the ground-state rate, as in Table A1 of Kozák and Bogaerts 2014.

The V-T and V-V rates were built from the base rates V1, V2a-c, V7a-b and V8 of Table A5 of Kozák and Bogaerts 2014 in the form A exp(-B T^-1/3 + C T^-2/3). The rates of the higher levels were scaled with the SSH factor Z_n F(gamma_n)/F(gamma_1), in which Z_n = n(1 - xe)/(1 - n xe), F(gamma) = 0.5(3 - exp(-2 gamma/3)) exp(-2 gamma/3) and gamma = pi omega sqrt(mu/(2 kB T))/a with a = 17.5/r0 per angstrom. Every reverse rate was obtained by detailed balance and written as its own row with the suffix r. The collision partner efficiencies of CO and O2 relative to CO2 were 0.7 for V1 and 0.3 and 0.4 for V2. For n > 1 the asymmetric V-T channels were lumped into a single step from vn to v(n-1), with the symmetric quantum released as heat.

The SSH adiabaticity parameter follows eq (8) of Kozák and Bogaerts 2014 as printed, gamma_n = 0.32 dE/alpha (mu/Tg)^(1/2) with dE in K, alpha = 17.5/r0 in Å^-1, mu in amu and Tg in K, which was read from the equation image of the publisher HTML on 2026-12-07. The ordinary-frequency variant with the prefactor 0.0508, which an earlier version of this set used, is kept only as a sensitivity in section 7. In the version of 2026-12-07 before the verification of section 9, the degeneracy factor of the reverse rate was inverted in the 12 V-T rows of the symmetric levels and of v1 to va, vb and vc. This has been corrected, and every V-T, V-V and V-V' pair now satisfies detailed balance to 1e-3 at 300 K.

## 4. Neutral and ion chemistry

The dissociation of CO2 by heavy particles used the rows N1 (CO2 + M, 3.91e-16 m3/s with 49430 K) and N2 (CO2 + O, 2.8e-17 m3/s with 26500 K) of Kozák and Bogaerts 2014. Their activation energy was lowered for each vibrational level by the Fridman-Macheret alpha model, with alpha 0.8 for N1 and 0.5 for N2. Recombination of O and CO used 1.64e-45 m6/s with exp(-1510/Tg) as given in the LoKI-GM file CO2_novib.chem, which cites Koelman et al. The ozone and singlet oxygen reactions came from IUPAC (Atkinson et al. 2004 Atmos. Chem. Phys. 4 1461) and from the LoKI-GM oxygen file. The ion chemistry used Aerts, Martens and Bogaerts 2012 J. Phys. Chem. C 116 23257 (doi 10.1021/jp307525t) and the LoKI-GM CO2 file, and the 21 ion-ion neutralisation rows for which no specific value was read carry the generic UMIST RATE22 value 7.51e-14 (T/300)^-0.5 m3/s and the status A. Ion rates that depend on temperature were evaluated at the Wannier ion temperature of CO2+ in CO2.

## 5. Heat per reaction

The heat released per event was computed from the formation enthalpies at 298 K of NIST-JANAF, which are -4.0785 eV for CO2, -1.1455 eV for CO, 2.5826 eV for O, 1.4787 eV for O3 and 7.4278 eV for C. The excited states O(1D) and CO(a) were placed 1.9674 eV and 6.006 eV above their ground states, ion enthalpies added the ionization energy and anion enthalpies subtracted the electron affinity. Cluster ions have no tabulated enthalpy, so their reactions were given zero heat. For electron-impact rows the heat was max(energy loss - reaction enthalpy, 0), rows marked as energy loss only passed their full loss to the gas, and vibrational excitation passed no heat because the energy is stored in the levels and released through the V-T rows. In the HB solver this heat enters through the `heat` dictionary of `constant/gasHeatingRates` that `hb1d/co2/patch_co2.py` adds.

## 6. Gas properties for gas heating

The heat capacity and thermal conductivity of CO2 were taken from the NIST Chemistry WebBook isobar at 1 bar between 300 and 1100 K, where cp rose from 852.53 to 1259.3 J/(kg K) and k from 0.016774 to 0.077531 W/(m K). Above 1100 K cp was taken from the NIST Shomate fit for 1200-6000 K, which agreed with the isobar value at 1100 K, and k was extrapolated linearly with the slope between 1000 and 1100 K. The 0D model and the HB converter use the same tables.

## 7. 0D comparison with Kozák and Bogaerts 2015, not a verification

This comparison is not a verification. Verification requires reproducing a published case with the same inputs, and the inputs of Kozák and Bogaerts 2015 could not all be obtained. The transcription in `research_notes/CO2 HB/kozak2015_inputs.md` recovered their equations, Tables A1 to A3 and the base rates. It also showed that their CO2 cross sections came from Itikawa 2002 and Hayashi and were processed with BOLSIG+, that their per-level V-T and V-V rates of 2015 and the matching anharmonicities, radii and partner factors were not printed, and that the reactor radius, the BOLSIG+ settings, the ODE tolerances and the initial vibrational distribution were not stated. Their pressure was held constant by rescaling the densities, whereas `zerod.py` integrates at constant volume. The case therefore cannot be reproduced exactly, and no parameter was tuned to close the gap.

The published values were also misread in the first version of this note. At a specific energy input of 0.6 eV per molecule, Fig. 2 of the 2015 paper gives about 33.6 % efficiency and 6.9 % conversion with Tg held at 300 K, and 24.3 % efficiency and 5.0 % conversion with a self-consistent Tg, which the text rounds to 25 %. The value of 36 % belongs to the plateau of the fixed-Tg curve between 1.2 and 1.4 eV per molecule.

The 0D model `zerod.py` prescribes E/N and ne, integrates the full mechanism with a BDF solver and an analytic Jacobian, and stops the plasma when the specific energy input reaches the target. The comparison was run at 100 Torr, 50 Td and ne 1e13 cm^-3 up to 0.6 eV per molecule, with the 2015 values of N1 (4.39e-13 m3/s, exp(-65000/Tg), alpha 1) and N2 (7.77e-18 m3/s, exp(-16600/Tg), alpha 0.5) through the option set=2015. All results below used the corrected tables and detailed balance of 2026-12-07.

| case | conversion | efficiency | Tv of v1 [K] | Tg max [K] | electron power to vibration |
|---|---|---|---|---|---|
| Kozák and Bogaerts 2015 Fig. 2, Tg 300 K | 6.9 % | 33.6 % | | 300 | |
| Kozák and Bogaerts 2015 Fig. 2, self-consistent Tg | 5.0 % | 24.3 % | | | |
| this set without vibrational kinetics, Tg 300 K | 0.19 % | 0.91 % | | 300 | 90.3 % |
| this set, SSH eq (8) as printed, Tg 300 K | 1.09 % | 5.34 % | 3224 | 300 | 91.4 % |
| this set, SSH eq (8) as printed, self-consistent Tg | 0.63 % | 3.10 % | 2729 | 1408 | 91.0 % |
| sensitivity, ordinary-frequency SSH (0.0508), Tg 300 K | 9.71 % | 47.4 % | 2548 | 300 | 67.8 % |
| sensitivity, ordinary-frequency SSH (0.0508), self-consistent Tg | 6.67 % | 32.6 % | 3952 | 939 | 67.8 % |

With the SSH formula as printed, the set gave an efficiency six times lower than the published one. The ordinary-frequency reading, which is not what the paper printed, gave an efficiency 41 % and 34 % above the published values, so neither reading reproduces the paper. Single rate groups were scaled in the case with the printed formula and fixed Tg, and the results are stored in `check/sens/`. Scaling all V-T rates by 0.01, 0.1 and 10 gave 50.6 %, 45.1 % and 1.29 %, scaling all V-V rates among asymmetric levels by 0.1 and 10 gave 2.42 % and 27.9 %, scaling the V-V' exchange into the symmetric levels by 0.1 gave 5.30 %, doubling N2 gave 5.89 %, and scaling all electron-vibration rates by 0.92 and 1.08 gave 4.36 % and 6.47 %. The efficiency therefore depends mainly on the ratio of the per-level V-V and V-T rates of the asymmetric ladder, which are the quantities that the 2015 paper did not print. Its cross sections and BOLSIG+ settings, which were also not available in usable form, act through the electron-vibration rates, whose change by 8 % moved the efficiency by about 1 percentage point.

## 8. Assumptions and open points

- CO and O2 vibration were not tracked, and their electron excitation was treated as an energy loss that heats the gas.
- The V7 and V2 rates of levels above v1 were scaled from the v1 values with the SSH law, since Kozák and Bogaerts give only the base rates.
- The ground-state electron excitation rates of the asymmetric ladder were multiplied by the fraction of CO2 in the ground state at 300 K, f000, to avoid counting the bending population twice.
- The trace-target treatment of CO, O2, O and O3 in the Boltzmann equation limits the set to conversions of order 10 %.
- The 21 ion-ion neutralisation rows with status A use a generic rate.
- The swarm comparison of section 2 showed deviations of up to 29 % in drift velocity above 500 Td, so results at high reduced field carry that uncertainty.
- The rates of the 0D chemistry-upgrade sensitivities of `research_notes/CO2 HB/RESULTS.md` were applied as scale factors at 50 Td and are therefore approximate.

## 9. Verification

### 9.1 Two-term Boltzmann solver against analytic solutions

The script `check/verify/analytic_boltz.py` compared `tools/boltz2t.py` with closed-form solutions for identical inputs, and the results are in `check/verify/analytic_boltz.txt`. For elastic collisions with a constant cross section of 1e-19 m2 in a cold gas, the solver reproduced the Druyvesteyn mean energy, reduced mobility and reduced diffusion coefficient within 2.3e-5 at 1, 3 and 10 Td on 2000 cells. At 1e-4 Td and 300 K it reproduced the Maxwellian mean energy of 1.5 kTg within 1.7e-4. With the full IST-Lisbon CO2 set, growth and equal sharing, the field power balanced the elastic, inelastic, superelastic, ionization, attachment and growth terms within 1.7e-4 at 10, 50, 100 and 300 Td.

### 9.2 Two-term Boltzmann solver against LoKI-B with identical inputs

LoKI-B from the public repository LoKI-Suite/LoKI-GM at commit b93c971 was run without modification in MATLAB r2024b on Pinnacles, in job 415581, on the CO2 swarm setup of that repository with equal sharing, temporal growth, 4000 cells and E/N of 1, 3, 10, 30, 50, 100, 300 and 1000 Td. The setup file is `/home/vayyaswamy/co2_loki/Code/Input/CO2/CO2_verify_setup.in` on Pinnacles, and the outputs are in `check/verify/lokib_out/`. Both codes used the same IST-Lisbon CO2 file, with the same SHA256, the same populations of 0.9254 and 0.0746, Tg of 300 K and the energy grid of LoKI-B. The comparison is made by `check/verify/compare_lokib.py`, and its output is in `check/verify/compare_lokib.txt`.

The first comparison found two differences in `boltz2t.py`. The non-elastic processes acted on all CO2 instead of on CO2(000), and the inelastic cross sections entered the momentum transfer only through the target of the elastic process. After both were corrected, the mean energy, reduced mobility and reduced diffusion coefficient agreed with LoKI-B within 0.02 % to 1.0 % and the rate of CO2(001) excitation within 0.3 % to 3.4 %. The dissociation into CO + O(1D), ionization and attachment rates differed by up to 7 %, 9 % and 5 % between 30 and 50 Td, and by less than 1 % from 100 Td upwards. The EEDF at 30 Td differed by 2.9 % at 0.05 eV and by 7 % to 9 % above 7 eV.

`boltz2t.py` was grid-converged at 30 Td, since its mean energy changed by 6e-5 and its dissociation rate by 2e-4 between 4000 and 8000 cells. LoKI-B places every inelastic threshold on the grid point floor(threshold/du), as read in `Boltzmann.m` at line 539, which shifts each threshold by up to one cell and converges only at first order. LoKI-B was therefore rerun unmodified at 8000 cells with the same maximum energies at 10, 30, 50 and 100 Td in job 415660, with outputs in `check/verify/lokib_conv/` and the comparison in `check/verify/compare_lokib_n8000.txt`. Doubling the cell count halved every difference, so that at 30 to 50 Td the dissociation, ionization and attachment rates differed by 3.8 %, 4.8 % and 2.6 % and the mean energy by 0.5 %, while `boltz2t.py` changed by less than 1e-4. This halving is the first-order convergence expected from the threshold rounding. A first-order Richardson extrapolation of LoKI-B to zero cell size, made by `check/verify/richardson_lokib.py` with output in `richardson_lokib.txt`, agreed with `boltz2t.py` within 0.32 % in every quantity from 30 to 100 Td, and the largest residual was the ionization rate at 30 Td. At 10 Td the 4000-cell LoKI-B result was not in the asymptotic range, so the 8000-cell result was used directly, and it agreed within 0.06 % in transport and CO2(001) excitation and within 0.56 % in attachment. The two-term solver is thus verified against LoKI-B with identical inputs, and the remaining difference was a discretization error of LoKI-B. Only the 10 Td point of the 16000-cell run finished before the job was cancelled, because each solve at 30 Td took more than an hour and the 32000-cell runs could not have finished within the 4 h limit. At 10 Td both codes were converged, since LoKI-B changed its mean energy by 1.4e-5 between 8000 and 16000 cells, and the remaining differences were 0.036 % in mean energy, 0.009 % in mobility, 0.076 % in CO2(001) excitation and 0.52 % in attachment, as listed in `check/verify/compare_lokib_n16000.txt`.

### 9.3 0D integrator

With the full vibrational set, the plasma phase of the comparison case followed by 1 s of afterglow at 300 K conserved carbon and oxygen to 3e-14 and charge to 3e-18 of the gas density (`check/verify/zerod_checks_after1s.json`). At the end of the afterglow every vibrational population matched its Boltzmann value at Tg within 1.8e-4. This test found the inverted degeneracy factor of section 3 before it was corrected.

### 9.4 What remains unverified

The chemistry data themselves have not been verified against an independent model with the same inputs. The rate set is the input of the model and can only be validated, and its comparison with Kozák and Bogaerts in section 7 is not a verification. A fully public 0D reference would be the LoKI-C CO2 case of the same repository, `CO2/CO2_chem_setup_novib.in`, but it includes transport, flow and a self-consistent field that `zerod.py` does not model. That case has not been reproduced.

### 9.5 Search for a 0D CO2 reference with fully published inputs and outputs

No 0D CO2 reference was found that publishes both a complete input deck and its numerical results, so no exact reproduction of the chemistry was possible on 2026-12-07. The closest candidate was Koelman et al., Plasma Process. Polym. 14, 1600155 (2017), which describes a single triangular power pulse of peak 2e11 W/m3 over 30 ns in a 72-species, 5732-reaction set and states that its PLASIMO input is available from the PLASIMO and publisher websites. Its results, a peak vibrational temperature of 530 K and a peak electron temperature of 4.5 eV, were given only as plots. The pulse also starts from electrons in Boltzmann equilibrium at 300 K and uses an in-line BOLSIG calculation whose settings are not tabulated, and the PLASIMO resource page did not answer within 30 s when its download conditions were checked. A reproduction would therefore require porting the whole deck, would be limited to the precision of digitized curves, and might require accepting download terms, which needs the user's approval. The LoKI-C case `CO2/CO2_chem_setup_novib.in` has public inputs but no published output, so it can serve as a reference only if LoKI-C is run, and running that downloaded code also needs the user's approval. The code-to-code agreement of PLASIMO and ZDPlasKin reported by Koelman et al., below 1 % in electron density and vibrational temperature, verified their implementations against each other and does not transfer to this set.

## 10. Lumped CO+ and O+ in the HB cases

The user approved on 2026-12-08 treating the charge transfers CO+ + CO2 -> CO2+ + CO (I15) and O+ + CO2 -> O2+ + CO (I11) as instantaneous, after the 100 Torr and 915 MHz HB runs diverged through a local runaway of these two trace ions. The option is `lump=yes` of `tools/conv_hb_co2.py`, set by `dbd hb new --lump`, and the CSV mechanisms are not changed. With their rate coefficients of 1e-15 and 9.4e-16 m3/s, the lifetimes of CO+ and O+ against CO2 were 41 ps and 43 ps at 1 atm and 300 K and about 0.3 ns at 100 Torr, so the approximation holds on time scales above 0.3 ns. At 2.45 GHz, whose period is 0.41 ns, the transfers were ten times faster than one period at 1 atm but took about three quarters of a period at 100 Torr, while at RF they were instantaneous on the scale of the period.

Every reaction that formed CO+ or O+ was rewritten to form the products of the transfer instead. Electron-impact ionization of CO (E07) then forms CO2+ + CO, electron-impact ionization of O (E17) forms O2+ + CO, and the charge transfer CO2+ + O -> O+ + CO2 (I14) becomes CO2+ + O -> O2+ + CO. The CO2 consumed by the transfer is a background reactant and was left implicit, as for every background reactant of the HB model. The electron energy loss of each rewritten reaction was kept, and the heat of the transfer, 0.237 eV for CO+ and 1.198 eV for O+, was added to its gas-heating heat, giving 0.237 eV for E07, 1.198 eV for E17 and 1.357 eV for I14. Every reaction that consumed CO+ or O+ was removed, namely the transfers themselves, I10, I16 and I17 with O2 and O3, the recombination I02 and the mutual neutralisations II06 to II10 and II16 to II20. Their frequencies relative to the transfer to CO2 were below 1e-2 for O2 or O3 mole fractions below 10 %, and this is the error of dropping them. The novib set went from 114 to 98 reactions and the vib set from 1400 to 1384, and each case lists the changes in its file `LUMP_INFO`.

The approximation was tested on the converged 1 atm, 2.45 GHz novib case by running a lumped and an unlumped case, VL_novib_1atm_2G45 and VU_novib_1atm_2G45, built in the same way and started from the same state of B3_novib_1atm_2G45_am. The tolerance was fixed before the runs at 1 % relative in conversion, efficiency, mean n_e and ion Joule power and 1 K in mean Tg.

| quantity | unlumped VU | lumped VL | relative change |
|---|---|---|---|
| conversion X | 2.2810 % | 2.2844 % | +0.15 % |
| efficiency eta | 5.443 % | 5.450 % | +0.13 % |
| mean n_e | 1.8216e16 m-3 | 1.8245e16 m-3 | +0.16 % |
| max n_e | 3.345e16 m-3 | 3.352e16 m-3 | +0.20 % |
| mean Tg | 372.53 K | 372.62 K | +0.09 K |
| ion Joule power, mean of the last 20 stages | 29.18 kW/m2 | 29.17 kW/m2 | -0.02 % |

Both runs had passed about 200 neutral stages when they were compared, and every difference was within the tolerance, so the lumping was accepted for the 100 Torr, 915 MHz and RF cases. The differences were of the same size as the difference of 0.1 % to 0.2 % between the unlumped run and the B3 state it started from, which measures the remaining fluctuation of the converged runs. The extracted values are in `check/hb/VU_novib_1atm_2G45.json` and `check/hb/VL_novib_1atm_2G45.json`.

