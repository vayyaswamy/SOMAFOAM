# Plasma ammonia synthesis mechanism for N2/H2 dielectric barrier discharges

This folder was compiled on 2026-12-03 for SOMAFOAM simulations of atmospheric-pressure dielectric barrier discharges (DBDs) in N2/H2 mixtures at gas temperatures of 300–450 K, with and without a catalytic surface. It holds a core gas-phase set of 93 reactions among 18 solved species for one-dimensional fluid runs, a full set of 181 reactions among 28 solved species for zero-dimensional runs, a surface set of 40 rows, a species table, the two scripts that generate and check these files, and the electron cross sections that were available locally.

## 1. How to read the files

The gas-phase files `mechanism_core.csv` and `mechanism_full.csv` use exactly the columns, reaction types and conventions of the dry-air file `chemistry/mechanism.csv`, so that the same SOMAFOAM reader can load them. Rate coefficients follow k = A_SI (T/300)^b exp(−C_K/T), where T is the gas temperature Tg, the electron temperature Te in kelvin or the effective ion temperature Tion, as named in the `temperature_variable` column. A_SI is in m3 s−1 for two-body reactions, in m6 s−1 for three-body reactions and in s−1 for radiative rows, and a negative C_K denotes a rate that rises as the temperature falls. The full set contains every core row in the same order, except for two core rows whose N(2P) product was mapped onto N(4S) and which the full set replaces by the original N(2P) channel.

In the `status` column, status V means that the number in the row was read in this session in the cited source, either in the primary paper or in a compilation that was itself read, and the source string names both whenever the value came through a compilation. Status L marks the ten electron-impact rows whose rates must come from LXCat cross sections that could not be downloaded, so these rows name the process and the data set but carry no rate number, and `lxcat/NEEDED.md` lists the exact database, species and processes to fetch. No row was entered from memory, and every value that could not be checked was left out and is listed in Section 9.

Rows that need more than the A, b, C form carry the keywords SPECIAL_FORM, FALLOFF, SENSITIVITY, PRODUCT MAPPING or ENERGY LOSS ONLY in the notes column, as in the air mechanism. The `branching` column applies only to `electron_table` rows, and for all other rows the branching fraction has already been folded into A_SI. Where a source gives the rate in the form A Te^p exp(−E/Te) with Te in eV, the conversion A_SI = A (300/11604.5)^p × 10^−6 with C_K = 11604.5 E was used, and the source expression is repeated in the notes column so that the conversion can be checked.

The surface file `surface_mechanism.csv` lists one reaction per row with the sticking or reaction probability for a metal catalyst, for bare Al2O3 and for nanodiamond-coated alumina, written ND, as given by Hong et al. [1]. Surface species carry the suffix s, so that Ns, Hs, NHs and NH2s are adsorbed N, H, NH and NH2, and Sv is a vacant surface site. The species table `species.csv` gives the charge, the mass in atomic mass units, the elemental composition, the role, the diffusion coefficient and the mobility at 1 atm and 300 K, and its notes column states whether each species belongs to the core set, the full set or the surface model.

All files were written by `make_mechanism.py`, which holds every rate in the units of its source together with the conversion to SI, and the output of the run is recorded in `make_mechanism.log`. The script `check_balance.py` reads the composition and charge of every species from `species.csv` and checks each row of the three mechanism files, and its output in `check_balance.log` showed that all 314 rows were balanced in elements and charge and that no undefined species was used.

## 2. Literature survey

### 2.1 Sources read in full this session

The reaction tables of seven papers were read from the publisher PDFs, which were saved together with their text extractions in `lit/raw/`, and the tables whose layout was ambiguous in the text extraction were checked on page images rendered at 110–170 dpi.

Hong et al. [1] built a zero-dimensional model of a packed-bed DBD in N2/H2 at 1 atm with 140 gas-phase reactions in their Table 2 and 18 surface reactions in their Table 5, and the PDF that was downloaded also contained the 2018 corrigendum [2]. The corrigendum corrected the activation energies of the Langmuir–Hinshelwood steps S15 and S16, changed the products of N2(a′) + H2 to N2 + 2H, removed the duplicate W81, removed several ionization channels for numerical reasons and corrected the treatment of N + H2(v), which lowered the predicted NH3 density by about 25%. The request cited this work as a Plasma Sources Science and Technology paper, but Crossref and the PDF show that it appeared in Journal of Physics D, volume 50, article 154005.

Van 't Veer, Reniers and Bogaerts [3] modelled unpacked and packed-bed DBDs at 400 K and 1 atm with a 75/25 N2/H2 feed, and their appendix tables A1–A4 and B1–B2 list the electron, neutral, ion and surface reactions together with diffusion coefficients at 400 K. Their Table B1 adopted the metal-surface sticking coefficients of Hong et al. and Carrasco et al., and their text stated that all three-body rates taken from Gordiets et al. were multiplied by 1/380 to account for atmospheric pressure.

Gordiets, Ferreira, Pinheiro and Ricard published the volume kinetics [4] and the surface kinetics [5] of low-pressure N2/H2 glow discharges, and both papers were read in full. Tables 1–6 of the first paper are the origin of most neutral and excited-state rates used by Hong et al. and van 't Veer et al., while the second paper developed a surface model with physisorption and chemisorption sites and fitted the H-atom loss probability on Pyrex to γH = 1.2 × 10^−2 exp(−840/Tw) for wall temperatures of 300–700 K.

Jiménez-Redondo et al. [6] modelled capacitively coupled N2/H2 discharges at 0.3–0.9 mbar, and their Table A1 provided an independent set of ion, neutral and surface rates, including the N2Hx chemistry and surface coefficients for stainless steel. Arakoni, Bhoj and Kushner [7] compiled an NH3 discharge mechanism whose Table 1 supplied the N2Hx and three-body rates that Jiménez-Redondo et al. later adopted. Glarborg, Miller, Ruscic and Klippenstein [8] reviewed nitrogen combustion chemistry, and the open copy from OSTI provided the evaluated fall-off parameters of H + NH2 (+M) → NH3 and the rates of H + NH3 and NH + H2.

For the benchmark data, the open-access review of Rouwenhorst et al. [9], Table 3 of the review by Carreon [10] and the paper of Gómez-Ramírez et al. [11] were read in full. The abstract of Mehta et al. [12] was read on the publisher page, but the full text was not accessible.

### 2.2 Sources that could not be read

The paper of Carrasco et al. [13] is the original source of the metal-surface coefficients, the NHx electron-impact fits and many ion reactions, but the publisher returned HTTP 403 to every request, and no open copy was found. Its values entered the mechanism only through Table 2 of Hong et al. and Table A1 of van 't Veer et al., where both compilations agreed, and each such row says so in the source column. The evaluation of Yoon et al. [14] for H2 cross sections and the review of Bogaerts and Neyts [15] were also blocked by the publisher, and the ion–molecule evaluation of Anicich [16] and the book of Capitelli et al. [17] were cited only as they appeared in van 't Veer et al. and Hong et al. The LXCat site could not be scripted, as described in Section 4, so the H2, NH3 and N cross sections were not obtained.

## 3. Species and reduction from the full to the core set

### 3.1 Species

The core set solves electrons, the positive ions N2p, N4p, H2p, H3p, N2Hp, NH3p and NH4p, the excited molecules N2A, N2B, N2ap and N2C, and the neutrals N, N2D, H, NH, NH2 and NH3, while N2 and H2 are fixed background gases. The full set adds the ions Np, N3p, Hp, NHp and NH2p, the negative ion Hm, the metastable atom N2P for N(2P), and the hydrazine-family molecules N2H2, N2H3 and N2H4. N3p, NHp, NH2p and N2P lie outside the list given in the request, but they were added to the full set because all three reference models [1, 3, 6] carry them and because several requested reactions produce them.

Of the species named in the request, N2H was left out because Glarborg et al. [8] gave a lifetime of about 10^−9 s for its decay to N2 + H, and because the two expressions of Arakoni et al. [7] for its formation from N2H2 + H differ by a factor of about 100 at 300 K, so the reaction was kept in the lumped form N2H2 + H → N2 + H2 + H that their Table 1 recommends. Vibrationally excited N2 and H2 were not included in either set, for the reasons given in Section 5.4.

### 3.2 Rationale for the core set

The core set was designed for one-dimensional fluid runs in which every solved species adds a transport equation, so the reduction kept the species and reactions that control the charge balance, the production of N and H atoms and the formation and destruction of NH3, and it dropped those whose densities stay several orders of magnitude below these. The reasoning used the frequencies below, which were evaluated here from the mechanism rates at 1 atm in a 25% N2 and 75% H2 mixture.

N2+ ions are converted to N2H+ by H2 at about 4 × 10^10 s−1 and to N4+ by three-body association at about 2 × 10^9 s−1, and N4+ reacts with H2 at above 10^10 s−1, so N2H+ and, once NH3 accumulates, NH4+ are the terminal positive ions. N+, H+, N3+, NH+ and NH2+ were removed from the core set because they are formed from minor neutrals such as N, H and NH or by dissociative ionization with thresholds above 18 eV, and because each of them converts to one of the retained ions within nanoseconds. H− was removed because detachment by H at 1.8 × 10^−9 cm3 s−1 returns the electron within about 0.6 µs once the H density exceeds 10^15 cm−3, and because none of the three reference models identified H− as a significant charge carrier at atmospheric pressure.

Hong et al. [2] reported mole fractions of the NH and NH2 radicals of the order of 10^−8 in their corrected model, which corresponds to about 2 × 10^11 cm−3 at 1 atm. At that density the radical–radical reactions NH + NH, NH + NH2 and NH2 + NH2 proceed at no more than about 20 s−1, whereas NH is removed by N + NH, by H + NH and by NH + H2 + M at rates of 10^3–10^6 s−1, so these reactions and the N2Hx species that they form were moved to the full set. N(2P) was removed from the core set by mapping it onto N(4S) in the two reactions that produce it, because its main fate is quenching by N2 and N and because its reaction with H2 is two orders of magnitude slower than that of N(2D).

The electronic states N2A, N2B, N2ap and N2C were kept in the core set, because Gordiets et al. [5] showed that N2(a′) + H2 dissociates H2 more often than electron impact when the H2 fraction is below about 50%, and because N2(A) + H2 is a further H-atom source above about 400 K. All reactions that produce NH3 were kept in the core set, as were all electron-impact dissociation channels of NH3, NH2 and NH, since the destruction of NH3 by the discharge limits the attainable yield.

## 4. Electron-impact processes and LXCat datasets

The N2 processes use the Phelps set in exactly the form and with exactly the labels of the file `air_Phelps.txt` used by the air model, and the N2 part of that file was copied to `lxcat/N2_Phelps.txt` so that the folder is self-contained. The product assignments of the N2 processes were kept identical to those of the air mechanism, so that the two mechanisms give the same N2 excitation and dissociation when they are run under the same conditions. The predissociation of the singlet sum at 13 eV into N(4S) + N(2D) follows Gordiets et al. [4] and Hong et al. [1], who both took the N2 dissociation cross section as the sum of the singlet states above about 12 eV.

The H2 processes form the largest gap in the mechanism, because no H2 cross-section set was available locally and the LXCat download wizard was protected by a Cloudflare challenge that a script could not pass. The five core rows for H2 ionization, dissociation through the b3Σu+ state and the a3Σg+ and c3Πu states, singlet excitation and rotational and vibrational losses therefore carry status L and must be filled in once the Phelps or IST-Lisbon H2 set has been downloaded by hand. The assignment of 2H to the triplet states and of energy loss only to the singlet states is a modelling choice stated in the notes column and was not taken from a source read this session.

Should a runnable set be needed before the download, the analytic fit of Carrasco et al. for H2 dissociation as given by Hong et al. [1], 1.75 × 10^−7 Te^−1.24 exp(−12.59/Te) cm3 s−1 with Te in eV, can replace the two dissociative H2 rows, but it must never be loaded together with them. No verified analytic expression for H2 ionization was found, so the ionization row has no substitute.

Electron-impact dissociation of NH3, NH2 and NH uses the analytic fits of Carrasco et al. as tabulated identically by Hong et al. and van 't Veer et al., which have the form 5.0 × 10^−8 Te^0.5 exp(−E/Te) cm3 s−1 and convert exactly to the A, b, C form. The polynomial fits for NH, NH2 and NH3 ionization given in the same tables were not used, because the NH3 fit evaluated here gave about 10^−11 cm3 s−1 at Te = 1 eV for a process with a threshold near 10 eV, which is physically implausible, and Hong et al. [2] themselves removed the NH and NH2 ionization reactions in the corrigendum. NH3 ionization is instead an L row that requires the Hayashi NH3 set used by Jiménez-Redondo et al. [6]. The NH3 cross sections should be used only to evaluate rates from the electron energy distribution function and should not enter the distribution function itself, because NH3 remains a minor species, in the same way as O3 in the air model.

Dissociative recombination of N2+ uses the total of 1.8 × 10^−7 (300/Te)^0.39 cm3 s−1 with the branching of 0.50, 0.45 and 0.05 into N + N, N + N(2D) and N + N(2P) that van 't Veer et al. and Hong et al. both gave. The polynomial for H3+ recombination of van 't Veer et al. was converted to the A, b, C form by a least-squares fit made here over 0.5–6 eV, with a largest deviation of 3.3%, and the fit and the original polynomial are both recorded in the notes column.

## 5. Gas-phase chemistry that controls NH3

### 5.1 Formation routes

Hong et al. [1] and Gordiets et al. [5] concluded that at both low and atmospheric pressure the surface reactions dominate NH3 formation, and that the gas-phase routes run through NH and NH2. In the gas phase the mechanism forms NH2 through H + NH + M and N + H2 + M, and it forms NH3 through H + NH2 + M, through NH + H2 + M and, slowly, through H2 + NH2. The two termolecular steps that end in NH3 carry the largest uncertainty of the gas-phase scheme, and they are discussed below.

H + NH2 + M → NH3 + M is in its fall-off region at 1 atm. Glarborg et al. [8] gave a high-pressure limit of 1.6 × 10^14 cm3 mol−1 s−1, a low-pressure limit of 3.6 × 10^22 T^−1.76 cm6 mol−2 s−1 and a Troe centre factor of 0.5, and the effective two-body rate computed here from these parameters at 2.446 × 10^19 cm−3 was 4.3 × 10^−11, 3.2 × 10^−11 and 2.4 × 10^−11 cm3 s−1 at 300, 400 and 500 K. This rate was stored as a two-body row with M folded in, in the same way as the fall-off reactions of the air mechanism, and it must be recomputed if the model lets the gas density vary. Gordiets et al. gave only the low-pressure value of 5.5 × 10^−30 cm6 s−1, which would give 1.35 × 10^−10 cm3 s−1 at 1 atm and so overestimate the rate by a factor of three.

NH + H2 + M → NH3 + M was taken from Gordiets et al. [4] as 2.5 × 10^−35 (T/300) exp(1700/T) cm6 s−1. In a 75% H2 mixture at 1 atm this rate converts NH into NH3 at 3.2 × 10^6 s−1 at 300 K and 3.3 × 10^5 s−1 at 450 K, which makes it the fastest NH loss in the scheme. The reaction is spin-forbidden for ground-state NH, its only source is a reference cited by Gordiets et al. that was not read, and Hong et al. and van 't Veer et al. divided it by 380, so it is flagged as the first target of a sensitivity study.

### 5.2 Atom production

N atoms are produced by electron-impact dissociation of N2 through the predissociating singlets, by dissociative recombination of N2+, N3+ and N4+, by N2(A) pooling and by H + NH. H atoms are produced by electron-impact dissociation of H2, by N2(a′) + H2 and N2(A) + H2, by the dissociative recombination of H3+, N2H+ and NH4+, and by N(2D) + H2. Gordiets et al. [5] found that N2(a′) + H2 → N2 + 2H, with a rate of 2.6 × 10^−11 cm3 s−1, was the main H2 dissociation channel at H2 fractions below 50%, and the corrigendum of Hong et al. [2] confirmed that the products are N2 + 2H and not N2 + H2.

### 5.3 Three-body rates and the factor 1/380

Van 't Veer et al. [3] multiplied every three-body rate of Gordiets et al. by 1/380, the ratio between 760 Torr and the 2 Torr of the Gordiets experiments, and the values in Table 2 of Hong et al. [1] equal the Gordiets values divided by about 380 as well. Hong et al. explained the factor by a recalculation through equilibrium constants in which the pressure enters, which applies to reverse rates computed from forward rates, but a forward three-body rate coefficient in the low-pressure limit does not depend on pressure, since the pressure enters through the third-body density. The factor was therefore not applied in this mechanism, and the pressure dependence of H + NH2 + M was treated with the evaluated fall-off expression instead. Every three-body row of Gordiets origin is marked SENSITIVITY in its notes, because the reference models differ from this choice by a factor of 380.

### 5.4 Vibrational kinetics

Vibrationally excited N2 and H2 were not included, because a lumped vibrational model needs relaxation and reaction rates that were not available in verified form for all the required processes. Van 't Veer et al. [3] found that vibrational excitation raised the NH3 density mainly for a uniform plasma, while its influence was small for the filamentary regime that dominates unpacked DBDs. The thermal limit of N + H2 → NH + H is kept with the Gordiets activation energy of 16 600 K, and it is negligible at 450 K, where its rate in a 75% H2 mixture is only 6 × 10^−7 s−1.

If a lumped treatment is added later, the Landau–Teller parameters of Table 3 of Hong et al. [1] for N2(v=1) relaxed by N2 and H2 and for H2(v=1) relaxed by H2, together with the α-model of Gordiets et al. [4] for N + H2(v) with Ea = 16 600 K and α ≤ 0.3, are the verified starting point. The electron energy spent on N2 vibration is already counted through the energy-loss-only rows of the Phelps set, and the H2 vibrational losses will be counted once the H2 set is downloaded.

## 6. Surface model formulation

### 6.1 Reaction steps and parameters

The surface model follows the formulation of Carrasco et al. as used by Hong et al. [1] and van 't Veer et al. [3], because it has a single type of chemisorption site and needs only sticking probabilities, activation energies and a site density. It includes direct adsorption of N, H, NH and NH2, Eley–Rideal reactions of gas-phase N, H, NH, NH2 and H2 with adsorbed N, H, NH and NH2, Langmuir–Hinshelwood reactions between adsorbed H and adsorbed N, NH and NH2, and dissociative adsorption of N2, of electronically excited N2 and of H2. Adsorbed NH3 desorbs at once, as Carrasco et al. assumed, so NH3s appears only in the desorption row, and Hong et al. did not allow N, H or NHx to desorb, so the desorption rate of these species is zero.

The probabilities for a metal surface are those of Carrasco et al., which Hong et al. and van 't Veer et al. both adopted, while the values for Al2O3 and for nanodiamond-coated alumina are the estimates of Hong et al., who took them ten times and five times lower than the metal values. The total site density was S_T = 10^15 cm−2, the surface diffusion jump frequency was ν = 10^13 s−1, the activation energies of the Langmuir–Hinshelwood steps were 1.099, 0.3 and 0.2 eV for the formation of NH, NH2 and NH3 according to the corrigendum, and the diffusion barrier of adsorbed H was 0.2 eV on a metal, 0.3 eV on nanodiamond and 0.5 eV on Al2O3.

A bare dielectric barrier in a DBD without catalyst should use the Al2O3 column, or for glass the Pyrex fit γH = 1.2 × 10^−2 exp(−840/Tw) of Gordiets et al. [5] as the total H loss probability, and a catalyst-coated barrier or a packing with supported metal particles should use the metal column. The dissociative sticking of ground-state N2 on a metal follows the fit of Hansen et al. as tabulated in Table 6 of Hong et al., which tends to 10^−6.6 = 2.4 × 10^−7 at low impact energy for v = 0, close to the value of 3.5 × 10^−7 that Jiménez-Redondo et al. [6] used for stainless steel.

### 6.2 Coverage equations

SOMAFOAM has no surface-site model yet, and the following formulation is the one needed to implement this surface mechanism. The fractional coverages are θ_X = [Xs]/S_T for X = N, H, NH and NH2, and the vacant fraction is θ_v = 1 − θ_N − θ_H − θ_NH − θ_NH2. The flux of a gas-phase species i to the wall is Γ_i = n_i v̄_i/4 with v̄_i = (8 k_B T/π m_i)^1/2, evaluated at the wall temperature, which Hong et al. and van 't Veer et al. set equal to the gas temperature.

```
adsorption            R_ads,i      = γ_ads,i   θ_v      Γ_i                  [m-2 s-1]
Eley–Rideal           R_ER,i+X     = γ_ER,i+X  θ_X      Γ_i
dissociative          R_dads,i     = γ_dads,i  θ_v^2    Γ_i
Langmuir–Hinshelwood  R_LH,X+Y     = k_LH S_T^2 θ_X θ_Y,   k_LH = ν/(4 S_T) exp[−(E_a + E_d)/(k_B T_w)]

S_T dθ_N/dt   = R_ads,N  + 2 Σ_N2* R_dads − R_ER,N+Ns − R_ER,H+Ns − R_LH,Ns+Hs
S_T dθ_H/dt   = R_ads,H  + 2 R_dads,H2 − R_ER,H+Hs − R_ER,N+Hs − R_ER,NH+Hs − R_ER,NH2+Hs
                − R_LH,Ns+Hs − R_LH,NHs+Hs − R_LH,NH2s+Hs
S_T dθ_NH/dt  = R_ads,NH + R_ER,N+Hs + R_ER,H+Ns + R_LH,Ns+Hs
                − R_ER,H+NHs − R_ER,H2+NHs − R_LH,NHs+Hs
S_T dθ_NH2/dt = R_ads,NH2 + R_ER,NH+Hs + R_ER,H+NHs + R_LH,NHs+Hs
                − R_ER,H+NH2s − R_LH,NH2s+Hs
```

Here Σ_N2* runs over N2 and the excited states N2A, N2B, N2ap and N2C, each with its own sticking probability. The gas-phase species gain or lose particles at the wall at the rates of the same terms, so that, for example, NH3 is released at R_ER,NH2+Hs + R_ER,H+NH2s + R_ER,H2+NHs + R_LH,NH2s+Hs per unit area. The coverages relax on a time scale of S_T divided by the dominant adsorption flux, which for H2 dissociative adsorption on a metal with γ = 10^−3 in 75% H2 at 1 atm and 300 K was estimated here as about 1 µs, so in a DBD simulation over many cycles the coverages can be advanced with the gas-phase time step or set to their quasi-steady values.

### 6.3 Effective wall loss for a zero-dimensional model

In a zero-dimensional model the surface reactions become volume rates through the ratio of volume to surface area V/A and the diffusion length Λ, and the formula of Chantry used by Hong et al. and van 't Veer et al. combines diffusion to the wall with the surface probability.

```
γ_eff,i = γ_ads,i θ_v + Σ_X γ_ER,i+X θ_X + γ_dads,i θ_v^2
ν_w,i   = [ Λ^2/D_i + (V/A) · 2 (2 − γ_eff,i)/(v̄_i γ_eff,i) ]^−1          [s-1]
loss of gas species i             = ν_w,i n_i
gain of coverage X from i         = (V/A) ν_w,i n_i (γ_channel/γ_eff,i)     [m-2 s-1]
```

Each reaction channel takes the fraction γ_channel/γ_eff,i of the total loss, where γ_channel is the probability of that channel times its coverage factor. Hong et al. converted surface densities to equivalent volume densities by dividing by V/A, with V/A = 0.007 cm and Λ = 0.1 mm for their packed bed, while van 't Veer et al. used Λ = R/2.405 for an unpacked tube and 0.2 R/2.405 for a packed bed. The diffusion coefficients in `species.csv` can be used for D_i after Blanc's law has been applied to the actual mixture.

### 6.4 Boundary condition for the one-dimensional fluid model

In the one-dimensional model the same probabilities enter the boundary condition of each neutral species, so that the diffusive flux to the wall equals −D_i ∂n_i/∂x · n̂ = [2 γ_eff,i/(2 − γ_eff,i)] n_i v̄_i/4, which is the kinetic part of the Chantry expression. The products of each channel are returned to the gas at the same wall cell as a source flux, and the coverages are stored per wall face. Ions that reach the surface are neutralized with probability one, with the products listed in the surface file after Jiménez-Redondo et al. [6], and on a dielectric barrier the charge is kept in the surface-charge balance that SOMAFOAM already solves. The wall quenching of N2(A) and N2(a′) uses γ = 10^−3 from Gordiets et al. as adopted by Hong et al., whereas N(2D) and N(2P) are quenched with γ = 1 after Jiménez-Redondo et al.

## 7. Conflicts between sources

| No. | Item | Values found | Choice and reason |
|---|---|---|---|
| C1 | Three-body rates of Gordiets origin | Gordiets values [4]; the same divided by 380 in Hong et al. [1] and van 't Veer et al. [3] | Unscaled values, because a low-pressure three-body coefficient does not depend on pressure; every such row is flagged SENSITIVITY. |
| C2 | N + NH2 | Gordiets gave N2 + 2H or N2 + H2, each 1.2e-10, as alternatives and preferred N2 + H2 in Part II [5]; Hong and van 't Veer included both channels, which doubles the rate | One channel to N2 + H2 at 1.2e-10, following the Gordiets conclusion. |
| C3 | NH + NH2 | Gordiets printed NH3 + H, which is unbalanced; Hong and van 't Veer wrote NH3 + N | NH3 + N at 1.66e-12, full set only. |
| C4 | N2(A) + N2(A) → N2(B) | Gordiets 7e-11; Hong and van 't Veer 3e-10; Jiménez-Redondo 7.7e-11 | Gordiets, which agrees with the IST-Lisbon value used by Jiménez-Redondo and with the choice of the air mechanism. |
| C5 | N(2D) + N2 | Gordiets 2e-14; Hong 2.3e-14 exp(−510/T); van 't Veer 2.4e-14; Jiménez-Redondo 1e-13 exp(−510/T) | Gordiets, which lies within 20% of Hong and van 't Veer at 300 K. |
| C6 | N(2P) + N2 | Gordiets and van 't Veer 2e-18; Hong and Jiménez-Redondo 6e-14 | Gordiets, full set only; the core set maps N(2P) onto N. |
| C7 | N + H + M → NH + M | Gordiets 1e-33 assumed; Arakoni and Jiménez-Redondo 5e-32 | Arakoni, since the Gordiets value was an assumption; a sensitivity run with 1e-33 is advised. |
| C8 | N + H2 + M → NH2 + M | Gordiets upper bound below 1e-34; Arakoni and Jiménez-Redondo 1e-36; Hong 2.6e-37 | 1e-36, which is the only value given as a rate rather than a bound. |
| C9 | NH + H2 + M → NH3 + M | Gordiets 2.5e-35 (T/300) exp(1700/T); Jiménez-Redondo the same with (T/300)^2.63 | Gordiets, flagged as the most uncertain NH3 source, see Section 5.1. |
| C10 | H + NH2 + M → NH3 + M | Gordiets 5.5e-30 low-pressure limit; Glarborg Troe fall-off; Hong 1.4e-32 | Glarborg fall-off folded in at 1 atm. |
| C11 | H2 + NH2 → NH3 + H | Gordiets 5.4e-11 exp(−6492/T); Arakoni 2.1e-12 exp(−4277/T) | Gordiets, which all three reference DBD models used; the Arakoni form is ten times faster at 400 K. |
| C12 | H + NH3 → NH2 + H2 | Glarborg 6.4e5 T^2.39 exp(−10171 cal/RT) in mol cm s units; Gordiets 8.4e-14 (T/300)^4.1 exp(−4760/T) | Glarborg, as the evaluated value; Gordiets is 2.7 times lower at 300 K. |
| C13 | N4+ + H2 → N2H+ + H + N2 | Gordiets 6.7 times the N2+ + H2 rate, 1.14e-8, above the Langevin limit; absent from Hong and van 't Veer | Kept, because any value above about 1e-10 makes the conversion instantaneous at 1 atm. |
| C14 | e + N2+ | van 't Veer and Hong 1.8e-7 (300/Te)^0.39 split 0.50/0.45/0.05; Gordiets 1.62e-7 to N + N(2D) and 1.6e-8 to N + N(2P); air mechanism Kossyi 2.8e-7 and 2.0e-7 with exponent 0.5 | van 't Veer and Hong, because both DBD models used it. |
| C15 | e + H3+ | Carrasco polynomial in van 't Veer split equally to 3H and H2 + H; Gordiets 1.55e-7 (300/T)^0.97 to H2 + H with T printed as a gas temperature | Carrasco polynomial fitted to A, b, C, because it is written in Te. |
| C16 | Wall loss of N2(v) and H2(v) | Gordiets and Hong 4.5e-4 for N2(v) and 1e-4 for H2(v); van 't Veer the two values interchanged | Not used, since N2(v) and H2(v) are not solved. |
| C17 | Langmuir–Hinshelwood activation energies | Hong corrigendum 1.099, 0.3, 0.2 eV; Hong original 1.099, 0.2, 0.3 eV; Hong text about 1.2 eV for N(s) + H(s); Jiménez-Redondo 1.5, 0.70, 0.60 eV including diffusion | Hong corrigendum, which van 't Veer also used. |
| C18 | Eley–Rideal probabilities | Carrasco metal values via Hong and van 't Veer; Jiménez-Redondo stainless steel values 3–8 times lower for the NHx steps and 2 times higher for N + N(s) | Metal values in the metal column; the steel values are quoted in the notes column. |
| C19 | H− + positive ions | Gordiets 2e-7 (300/T) assumed for all ions; Jiménez-Redondo and Arakoni 3e-6 for NHx+ and N+ and 2.9e-9 to 8.7e-9 for H2+ and H+ | Gordiets for the ions it lists and Jiménez-Redondo for the NHx+, N+ and H+ ions it adds, full set only. |
| C20 | N2H2 + H | Arakoni Table 1 4.5e-13 (T/300)^2.63 exp(115/T) to N2 + H2 + H; Arakoni eq. (9a) 1.4e-17 T^2.63 exp(115/T) to NNH + H2, 100 times larger | Table value, which Jiménez-Redondo also used; NNH not solved. |
| C21 | Ion mobilities | Hong quoted 2.88, 1.60, 2.66 and 2.32 cm2 V−1 s−1 for N+, N2+, N3+ and N4+ from Tsyganov et al. without stating the density | Entered as given; they are probably reduced mobilities and would then need a factor of about 1.1 at 300 K and 1 atm. |
| C22 | Surface jump frequency | van 't Veer printed ν ≈ 10^−13 s−1; Hong and Carrasco about 10^13 s−1 | 10^13 s−1, the printed sign in van 't Veer being a typographical error. |
| C23 | N2 dissociative sticking fit | Hong eq. (38) and van 't Veer eq. (B8) both print the last term without a coefficient | Reproduced as printed in the notes column; the Hansen et al. paper should be checked before the fit is coded. |
| C24 | Record energy yield of Kim et al. | Rouwenhorst et al. 37.9 g kWh−1; Carreon Table 3 35.7 g kWh−1 and 35.5 g kWh−1 in its text | Both values are listed in Section 8. |
| C25 | Gómez-Ramírez et al. energy yield | Abstract 0.9 g kWh−1 for PZT; text maxima 0.44 and 0.55 g kWh−1; Carreon Table 3 0.7 g kWh−1 | Both values from the paper are listed, and the Carreon value is shown separately. |
| C26 | Hong et al. journal | Request gave Plasma Sources Sci. Technol.; the paper is J. Phys. D: Appl. Phys. 50 154005 with corrigendum 51 109501 | J. Phys. D, verified by Crossref and by the PDF. |

## 8. Benchmark data

The energy yield Y in g kWh−1 and the energy cost E in MJ mol−1 were related by E = 61.3/Y, which follows from 3.6 MJ kWh−1 and 17.03 g mol−1, and every Carreon row below satisfied this relation within 2%. Most compilations did not state the gas or catalyst temperature, so the table gives no temperatures, and the yield percentage follows the definition of each source, which is usually the NH3 mole fraction or the N2 conversion in the outlet.

| Year and system | Catalyst or packing | NH3 yield or concentration | Energy yield, g kWh−1 | Energy cost, MJ mol−1 | Source |
|---|---|---|---|---|---|
| 2003 microgap DBD, H2/N2 = 3.56 | none | 1.36% | 1.83 | 33.4 | Carreon Table 3, Bai et al. |
| 2004 membrane-like DBD, H2/N2 = 3 | Ru on alumina | 4.36% | 0.37 | 163.9 | Carreon Table 3, Mizushima et al. |
| 2007 membrane-like DBD, H2/N2 = 3 | Ru on alumina | 4.62% | 0.40 | 154.7 | Carreon Table 3, Mizushima et al. |
| 2015 planar packed-bed DBD, N2/H2 = 1/3 to 1/1, 500 Hz | PZT ferroelectric | 2.7% N2 conversion | 0.9 in abstract; 0.44–0.55 in text | 68–139, computed here | Gómez-Ramírez et al. [11] |
| 2015 planar packed-bed DBD | BaTiO3 ferroelectric | not stated in text | 0.28 | 219, computed here | Gómez-Ramírez et al. [11] |
| 2016 packed-bed DBD, H2/N2 = 3 | alumina and coated alumina | 0.67% | 0.18 | 340 | Carreon Table 3, Hong et al. 2016 |
| 2016 DBD, H2/N2 = 3 | Cs–Ru on MgO | 2.41% | 2.3 | 26.6 | Carreon Table 3, Peng et al. 2016 |
| 2016 DBD, H2/N2 = 1 | Cu wool electrode | 3.5% | 3.3 | 18.5 | Carreon Table 3 |
| 2016 DBD, H2/N2 = 3 | Ni on silica with BaTiO3 | 12% | 0.75 | 81 | Carreon Table 3, Akay and Zhang |
| 2017 DBD, H2/N2 = 3 | Ru on alumina | 0.05% | 1.9 | 32.2 | Carreon Table 3, Patil thesis |
| 2017 pulsed DBD, H2/N2 = 4 | Ru–Mg on alumina | 2.55% | 35.7 Carreon; 37.9 Rouwenhorst | 1.7 | Carreon Table 3 and Rouwenhorst et al. [9], Kim et al. |
| 2018 DBD, H2/N2 = 2 | Ni nanoparticles on alumina | 2% | 0.89 | 68.9 | Carreon Table 3, Mehta et al. |
| 2019 pulsed DBD, H2/N2 = 1 | MgCl2 sorbent | not stated | 20.5 | 2.9 | Carreon Table 3 and Rouwenhorst et al. [9], Peng et al. 2019 |
| 2020 DBD | zeolite 5A sorbent | 3.3% | 15.5 | 4.0, computed here | Rouwenhorst et al. [9], Shah et al. 2020 |

Van 't Veer et al. [3] summarized DBD experiments in which the NH3 yield ranged from 0.1% to about 5%, with 0.5% and 1.25% for the catalyst-on-electrode and microgap reactors of Bai et al., a N2 conversion of 2.4% for the Ru membrane reactor of Mizushima et al., up to 2.7% for the metal catalysts of Barboun et al., up to 3.7% for Peng et al. and an NH3 concentration of 16% for the optimized packed reactor of Akay and Zhang. Their own model, run at 400 K and 1 atm with a 75/25 N2/H2 feed, predicted an NH3 yield of 1.11% for the most filamentary case, which they judged consistent with these experiments.

Rouwenhorst et al. [9] stated that an energy yield of 100–200 g kWh−1 is required for plasma-driven ammonia synthesis to compete with other small-scale technologies, and that an NH3 concentration of about 1 mol% is required to keep the separation cost low in an atmospheric synthesis loop. They derived a minimum energy cost of 66.1 MJ kg−1, equivalent to 54.4 g kWh−1, when N2 and H2 are both dissociated in the plasma, and of 27.7 MJ kg−1, equivalent to 129.8 g kWh−1, when only N2 is activated by the plasma and H2 is dissociated on the catalyst. All experimental DBD energy yields listed above therefore lie at least a factor of 1.4 below the limit for full plasma dissociation, and most lie two orders of magnitude below it.

Mehta et al. [12] reported that ammonia synthesis rates measured in a DBD reactor followed the enhancement predicted by a microkinetic model in which plasma-induced vibrational excitation lowers the N2 dissociation barrier, with the largest gain on metals that bind N too weakly to be active thermally., but the numerical rates and temperatures of that study were not accessible in this session.

For validation of the SOMAFOAM model against a DBD without catalyst, the most suitable data in this list are the plasma-only or bare-dielectric rows, namely Bai et al. 2003, the bare alumina case of Hong et al. 2016 and the ferroelectric packings of Gómez-Ramírez et al., whose energy yields lie between 0.18 and 1.83 g kWh−1. For a catalytic surface, the supported Ru, Ni and Co rows give 0.37–3.3 g kWh−1 for AC DBDs, while the pulsed and sorbent-enhanced cases reach 15–38 g kWh−1 and need a model that includes sorption or pulsed operation.

## 9. Unverified or omitted items

The following items were not entered as rows because no value could be verified in this session. The H2, NH3 and N cross sections from LXCat were not obtained, so ten electron-impact rows carry status L without a number. No verified diffusion coefficient was found for NH3, N2Hx or the ions, and no verified mobility was found for the hydrogen-containing ions, so these fields of `species.csv` are empty and must be filled from a transport calculation or from a source such as Viehland's tables before the fluid model is run.

The high-pressure limits of the associations NH + NH → N2H2 and NH + NH2 → N2H3 were not found, so these reactions were kept as the two-body rates printed by Arakoni et al., which assume saturation. The reaction NH2 + NH2 + M → N2H4 + M was available only with NH3 as the third body, so it underestimates N2H4 formation in N2/H2 mixtures. Reactions of excited H2 states, the H2 Rydberg state H2(R) that the corrigendum of Hong et al. introduced for N + H2(R) → NH + H, and the negative ion NH2− were not included because their rates depend on populations that the present scheme does not solve.

The Gordiets surface model with separate physisorption and chemisorption sites [5] was summarised but not implemented, because most of its parameters were given only as fitted combinations for Pyrex. Desorption of chemisorbed N, H and NHx was set to zero, following Hong et al. and Carrasco et al., although Gordiets et al. included it with activation energies of about 3000 K for some steps.

## 10. References

1. Hong J, Pancheshnyi S, Tam E, Lowke J J, Prawer S and Murphy A B 2017 Kinetic modelling of NH3 production in N2–H2 non-equilibrium atmospheric-pressure plasma catalysis. J. Phys. D: Appl. Phys. 50 154005. doi:10.1088/1361-6463/aa6229. Read in full, Tables 1–7.
2. Hong J, Pancheshnyi S, Tam E, Lowke J J, Prawer S and Murphy A B 2018 Corrigendum. J. Phys. D: Appl. Phys. 51 109501. doi:10.1088/1361-6463/aaa988. Read in full.
3. van 't Veer K, Reniers F and Bogaerts A 2020 Zero-dimensional modeling of unpacked and packed bed dielectric barrier discharges, the role of vibrational kinetics in ammonia synthesis. Plasma Sources Sci. Technol. 29 045020. doi:10.1088/1361-6595/ab7a8a. Read in full, Tables A1–A4 and B1–B2.
4. Gordiets B, Ferreira C M, Pinheiro M J and Ricard A 1998 Self-consistent kinetic model of low-pressure N2–H2 flowing discharges, I. Volume processes. Plasma Sources Sci. Technol. 7 363–378. doi:10.1088/0963-0252/7/3/015. Read in full, Tables 1–6 checked on page images.
5. Gordiets B, Ferreira C M, Pinheiro M J and Ricard A 1998 Self-consistent kinetic model of low-pressure N2–H2 flowing discharges, II. Surface processes and densities of N, H, NH3 species. Plasma Sources Sci. Technol. 7 379–388. doi:10.1088/0963-0252/7/3/016. Read in full.
6. Jiménez-Redondo M, Chatain A, Guaitella O, Cernogora G, Carrasco N, Alves L L and Marques L 2020 N2–H2 capacitively coupled radio-frequency discharges at low pressure, II. Modeling results, the relevance of plasma–surface interaction. Plasma Sources Sci. Technol. 29 085023. doi:10.1088/1361-6595/ab9b1b. Table A1 read in full.
7. Arakoni R A, Bhoj A N and Kushner M J 2007 H2 generation in Ar/NH3 microdischarges. J. Phys. D: Appl. Phys. 40 2476–2490. doi:10.1088/0022-3727/40/8/010. Table 1 read.
8. Glarborg P, Miller J A, Ruscic B and Klippenstein S J 2018 Modeling nitrogen chemistry in combustion. Prog. Energy Combust. Sci. 67 31–68. doi:10.1016/j.pecs.2018.01.002. Tables 6 and 9 read in the OSTI copy, https://www.osti.gov/pages/servlets/purl/1460995.
9. Rouwenhorst K H R, Engelmann Y, van 't Veer K, Postma R S, Bogaerts A and Lefferts L 2020 Plasma-driven catalysis, green ammonia synthesis with intermittent electricity. Green Chem. 22 6258–6287. doi:10.1039/d0gc02058c. Read in full from the University of Antwerp repository copy.
10. Carreon M L 2019 Plasma catalytic ammonia synthesis, state of the art and future directions. J. Phys. D: Appl. Phys. 52 483001. doi:10.1088/1361-6463/ab3b2c. Table 3 and section 2.3 read.
11. Gómez-Ramírez A, Cotrino J, Lambert R M and González-Elipe A R 2015 Efficient synthesis of ammonia from N2 and H2 alone in a ferroelectric packed-bed DBD reactor. Plasma Sources Sci. Technol. 24 065011. doi:10.1088/0963-0252/24/6/065011. Read in full.
12. Mehta P, Barboun P, Herrera F A, Kim J, Rumbach P, Go D B, Hicks J C and Schneider W F 2018 Overcoming ammonia synthesis scaling relations with plasma-enabled catalysis. Nat. Catal. 1 269–275. doi:10.1038/s41929-018-0045-1. Abstract only.
13. Carrasco E, Jiménez-Redondo M, Tanarro I and Herrero V J 2011 Neutral and ion chemistry in low pressure dc plasmas of H2/N2 mixtures, routes for the efficient production of NH3 and NH4+. Phys. Chem. Chem. Phys. 13 19561–19572. doi:10.1039/c1cp22284h. Not read, publisher returned HTTP 403; values taken from [1] and [3].
14. Yoon J-S, Song M-Y, Han J-M, Hwang S H, Chang W-S, Lee B J and Itikawa Y 2008 Cross sections for electron collisions with hydrogen molecules. J. Phys. Chem. Ref. Data 37 913–931. doi:10.1063/1.2838023. Not read.
15. Bogaerts A and Neyts E C 2018 Plasma technology, an emerging technology for energy storage. ACS Energy Lett. 3 1013–1027. doi:10.1021/acsenergylett.8b00184. Not read, publisher blocked the download.
16. Anicich V G 1993 Evaluated bimolecular ion–molecule gas phase kinetics of positive ions for use in modeling planetary atmospheres, cometary comae, and interstellar clouds. J. Phys. Chem. Ref. Data 22 1469–1569. doi:10.1063/1.555940. Not read, values taken from [3].
17. Capitelli M, Ferreira C M, Gordiets B F and Osipov A I 2000 Plasma Kinetics in Atmospheric Gases. Springer. doi:10.1007/978-3-662-04158-1. Not read, values taken from [1] and [3].
18. Kim H-H, Teramoto Y, Ogata A, Takagi H and Nanba T 2017 Atmospheric-pressure nonthermal plasma synthesis of ammonia over ruthenium catalysts. Plasma Process. Polym. 14 1600157. doi:10.1002/ppap.201600157. Not read, values taken from [9] and [10].
19. Shah J R, Gorky F, Lucero J, Carreon M A and Carreon M L 2020 Ammonia synthesis via atmospheric plasma catalysis, zeolite 5A, a case of study. Ind. Eng. Chem. Res. 59 5167–5176. doi:10.1021/acs.iecr.9b05220. Not read, values taken from [9].
20. Peng P et al. 2019 Atmospheric plasma-assisted ammonia synthesis enhanced via synergistic catalytic absorption. ACS Sustainable Chem. Eng. 7 100–104, as cited in [9]. doi:10.1021/acssuschemeng.8b03887, inferred from the Crossref record of its supporting information. Not read, values taken from [9] and [10].
21. Phelps database, LXCat, www.lxcat.net, N2 set as contained in the model file air_Phelps.txt retrieved on 22 October 2026.
