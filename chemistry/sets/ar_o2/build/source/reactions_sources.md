# Ar/O2 (80/20) reaction set and transport data for the HB2D fluid model

Conditions targeted are 80% Ar and 20% O2 at 1 Torr (133.3 Pa), a gas temperature of 300 K, 13.56 MHz and 0.5-5 W in the GEC reference cell. At these conditions N = 3.219e22 m^-3, n(Ar) = 2.575e22 m^-3 and n(O2) = 6.438e21 m^-3. Compiled 2026-11-22.

## 0. How to read this file

Every rate is written as k = A Te^n exp(-Ea/Te), with Te in eV and k in m^3/s, unless a different form is printed. Three-body rates are in m^6/s, and heavy-particle rates with a (300/T) factor are evaluated at T = Tg = 300 K, so the factor is 1. The column dE is the electron energy lost per event in eV, with a negative value for superelastic events.

Each value carries a status tag, defined as follows.

| Tag | Meaning |
|---|---|
| **V** | The value was read by me in the cited document, either an original paper or the authors' own report or thesis. The table and row are given. |
| **V2** | The value was read in a later open compilation that reproduces it, and that compilation attributes it to a primary source I could not open, such as Gudmundsson and Thorsteinsson 2007 or Turner 2015. The number is verified as printed in the compilation, but the attribution to the primary is not. |
| **U** | UNVERIFIED. The value comes from memory, from a search-engine snippet, or from my own calculation that uses at least one input I did not verify. |

The primary sources the brief asked for could not all be opened. The Gudmundsson and Thorsteinsson (2007) paper has no open copy and no arXiv version, so only its abstract was read [GT07]. Gudmundsson's report RH-17-2004 could not be found online. Lee, Graves and Lieberman (1994), Lieberman and Lichtenberg's textbook and Toneli et al. (2015) are paywalled. The oxygen set of Lee, Graves and Lieberman reaches this file through Table 1 of Lee and Lieberman's open 1994 Berkeley report [LL94], which cites it as its reference 10. Gudmundsson's revised set reaches it through Kim's 2006 Berkeley thesis [Kim06], whose Table 2.1 and Appendix A state that the rates were revised from Gudmundsson, J. Phys. D 37, 2073 (2004). Gudmundsson and Thorsteinsson 2007 and Toneli 2015 values reach it only through the compilations of Osca Engelbrecht et al. [Osca24] and Dong et al. [Dong26], and are therefore tagged V2.

Recommended values are marked with **rec**. Alternatives are listed so that conflicts are visible, and section 6 lists the largest conflicts.

## 1. Electron-impact reactions

### 1.1 Reactions that change species

| # | Reaction | A | n | Ea | dE | Source and location | Tag |
|---|---|---|---|---|---|---|---|
| E1 | e + O2 -> O2+ + 2e | 2.34e-15 | 1.03 | 12.29 | 12.06 | **rec** [Kim06] Table 2.1 Kiz1; dE from [Osca24] Table A1 #10 | V |
| E1a | same | 2.32e-15 | 0.990 | 12.51 | 12.06 | [Osca24] Table A1 #10, from Turner 2015 r21 | V2 |
| E1b | same | 9.0e-16 | 2 | 12.6 | n.g. | [LL94] Table 1 k1, from Lee, Graves, Lieberman 1994 | V |
| E2 | e + O2 -> O+ + O + 2e | 1.88e-16 | 1.699 | 16.81 | 18.73 | **rec** [Kim06] Table 2.1 Kiz4; dE from [Osca24] #9 | V |
| E2a | same | 8.60e-16 | 1.110 | 19.84 | 18.73 | [Osca24] Table A1 #9, Turner r20 | V2 |
| E3 | e + O2 -> O+ + O- + e | 7.1e-17 | 0.5 | 17.0 | 17.0 | [Kim06] Table 2.1 Kiz3, from Lieberman and Lichtenberg; dE taken equal to Ea, which is my assumption | V, dE U |
| E4 | e + O2 -> 2 O(3P) + e | 6.86e-15 | 0 | 6.29 | 6.0 | **rec** [Kim06] Table 2.1 Kdiss and Table 2.3 Kdis1 | V |
| E4a | same | 4.23e-15 | 0 | 5.56 | n.g. | [LL94] Table 1 k8 | V |
| E5 | e + O2 -> O(3P) + O(1D) + e, lumped here to 2 O(3P) | 3.49e-14 | 0 | 5.92 | 8.4 | **rec** [Kim06] Table 2.1 and Table 2.3 Kdis2 | V |
| E5a | same | 5.0e-14 | 0 | 8.4 | n.g. | [LL94] Table 1 k2 | V |
| E5b | same | 3.12e-14 | 0.017 | 8.05 | 8.5 | [Osca24] Table A1 #11, Turner r22 | V2 |
| E6 | e + O2 -> O- + O | 1.07e-15 | -1.391 | 6.26 | 0 | **rec** [Kim06] Table 2.1 Katt, from the Jaffke et al. cross section; dE 0 as listed for this process in [Osca24] #25 | V |
| E6a | same | 4.6e-17 exp(2.91/Te - 1.26/Te^2 + 6.92/Te^3) | | | n.g. | [LL94] Table 1 k3 | V |
| E6b | same | 1.32e-15 | -1.400 | 1.40 | 0 | [Osca24] Table A1 #25, Turner r36 | V2 |
| E7 | e + O2 -> O2(a) + e | 1.37e-15 | 0 | 2.14 | 0.977 | **rec** [Kim06] Table 2.1 Kex and Table 2.3 | V |
| E7a | same | 2.10e-15 | -0.232 | 2.87 | 0.977 | [Osca24] Table A1 #21, Turner r32 | V2 |
| E7b | same | 1.7e-15 | 0 | 3.1 | n.g. | [Dong26] Table A1 #22, attributed to Liu et al. 2015 | V2 |
| E8 | e + O2(a) -> O2 + e | 2.06e-15 | 0 | 1.163 | -0.977 | **rec** [Kim06] Table 2.1 Kdeex, detailed balance with statistical weights 3 and 2, Appendix A | V |
| E8a | same | 2.10e-15 | -0.232 | 1.89 | -0.977 | [Osca24] Table A1 #30, Turner r41 | V2 |
| E9 | e + O2(a) -> O2+ + 2e | 2.34e-15 | 1.03 | 11.31 | 11.08 | [Kim06] Table 2.1 Kizm, threshold lowered by 0.98 eV; dE from [Osca24] #27 | V |
| E10 | e + O2(a) -> O- + O | 4.19e-15 | -1.376 | 5.19 | 0 | [Kim06] Table 2.1 Kattm; [Osca24] #42 lists 4.14e-15 Te^-1.34 exp(-5.15/Te) with Ethr 3.0 | V |
| E11 | e + O2(a) -> 2 O + e | 6.86e-15 | 0 | 5.31 | 5.02 | [Kim06] Table 2.1 Kdism by threshold reduction; dE = 6.0 - 0.98 by the same rule | V, dE derived |
| E12 | e + O2(a) -> O+ + O + 2e | 1.88e-16 | 1.699 | 15.83 | 17.75 | Rule stated in [Kim06] Appendix A, printed in [Dong26] #43; dE from [Osca24] #26 | V |
| E13 | e + O -> O+ + 2e | 9.0e-15 | 0.7 | 13.6 | 13.6 | **rec** [Kim06] Table 2.1 Kiz2 and [LL94] Table 1 k4, both from Lee, Graves, Lieberman 1994 | V |
| E13a | same | 4.93e-15 | 0.723 | 13.20 | 13.6 | [Osca24] Table A1 #1, Turner r12 | V2 |
| E14 | e + O- -> O + 2e | 1.73e-13 exp(-5.67/Te + 7.3/Te^2 - 3.48/Te^3) | | | 1.46 | **rec** [LL94] Table 1 k7; the dE value is the O electron affinity from memory | V, dE U |
| E14a | same | 9.33e-14 | 0.178 | 3.13 | 3.44 | [Osca24] Table A1 #8, Turner r19 | V2 |
| E15 | e + O2+ -> 2 O | 2.2e-14 | -0.5 | 0 | 0 | **rec** [Kim06] Table 2.1 Kei and Appendix A, fit to Mehr and Biondi for 1 < Te < 7 eV | V |
| E15a | e + O2+ -> O + O(1D) | 9.10e-15 | -0.7 | 0 | 0 | [Osca24] Table A1 #82, Turner r151 | V2 |
| E15b | e + O2+ -> O(1D) + O(1S) | 6.00e-15 | -0.7 | 0 | 0 | [Osca24] Table A1 #83, Turner r152 | V2 |

Notes on section 1.1 follow. Here n.g. means the source does not give the energy loss. The fits in [Kim06] are stated valid for 1 < Te < 7 eV, and the Turner fits reproduced by [Osca24] were generated for a Maxwellian distribution, with the table header saying 1.5-4 eV for the sets taken from its references 28 and 49. Because O(1D) is not tracked, E5, E15a and E15b deposit O(3P), and the O(1D) excitation energy is still charged to the electron in E5. A recombining or attaching electron removes its own energy through the particle-loss term of the electron energy equation, so dE = 0 is correct for E6, E10 and E15 in a mean-energy model. [Dong26] Table A1 #11 prints the O2 ionization as 2.34e-15 Te^-1.03 exp(-12.9/Te), which disagrees with [Kim06] in the sign of the exponent and in Ea, so it looks like a transcription error and should not be used.

### 1.2 Energy-loss-only channels, which do not change the tracked species

These channels dominate electron energy loss in O2 at low Te and should all be included.

| # | Channel | A | n | Ea | dE | Source | Tag |
|---|---|---|---|---|---|---|---|
| L1 | e + O2 rotational | 1.87e-17 | 0 | 2.9055 | 0.02 | **rec** [Kim06] Table 2.3 Krot | V |
| L2 | e + O2 v = 0 -> 1 | 2.8e-15 | 0 | 3.72 | 0.19 | **rec** [Kim06] Table 2.3 | V |
| L3 | e + O2 v = 0 -> 2 | 1.28e-15 | 0 | 3.67 | 0.38 | **rec** [Kim06] Table 2.3 | V |
| L4 | e + O2 -> O2(b) + e, counted as loss | 3.24e-16 | 0 | 2.218 | 1.627 | [Kim06] Table 2.3 | V |
| L5 | e + O2 -> O2(ex1) + e | 1.13e-15 | 0 | 3.94 | 4.5 | [Kim06] Table 2.3 | V |
| L6 | e + O2 -> O2(dis3) + e | 1.44e-16 | 0 | 17.25 | 9.97 | [Kim06] Table 2.3 | V |
| L7 | e + O2 -> O2(ex2) + e | 1.13e-15 | 0 | 18.35 | 14.7 | [Kim06] Table 2.3 | V |
| L1t | e + O2 rotational | 3.88e-17 | -1.220 | 0.55 | 0.02 | [Osca24] #14, Turner r25 | V2 |
| L2t | e + O2 vib | 4.32e-16 | -1.570 | 0.586 | 0.19 | [Osca24] #15, Turner r26 | V2 |
| L3t | e + O2 vib | 2.76e-14 | -1.030 | 6.96 | 0.19 | [Osca24] #16, Turner r27 | V2 |
| L4t | e + O2 vib | 5.40e-15 | -0.916 | 6.6 | 0.57 | [Osca24] #17, Turner r28 | V2 |
| L5t | e + O2 vib | 1.64e-16 | -1.410 | 0.723 | 0.38 | [Osca24] #18, Turner r29 | V2 |
| L6t | e + O2 vib | 1.20e-14 | -1.015 | 6.9 | 0.38 | [Osca24] #19, Turner r30 | V2 |
| L7t | e + O2 vib | 5.27e-15 | -1.130 | 7.57 | 0.75 | [Osca24] #20, Turner r31 | V2 |
| L8t | e + O2 4.5 eV state | 1.28e-14 | -1.160 | 7.00 | 4.5 | [Osca24] #23, Turner r34, product printed as O2(b) | V2 |
| L9t | e + O2 6.0 eV state | 1.98e-14 | -0.779 | 7.36 | 6.0 | [Osca24] #24, Turner r35, product printed as O2(b) | V2 |
| L10 | e + O(3P) -> O(1D) + e | 4.54e-15 | 0 | 2.36 | 1.96 | [Kim06] Table 2.2 | V |
| L11 | e + O(3P) -> O(1S) + e | 7.86e-16 | 0 | 4.489 | 4.18 | [Kim06] Table 2.2 | V |
| L12 | e + O(3P) -> O(3Po) + e | 2.53e-15 | 0 | 17.34 | 15.65 | [Kim06] Table 2.2 | V |
| L13 | e + O(3P) -> O(5So) + e | 9.67e-16 | 0 | 9.97 | 9.14 | [Kim06] Table 2.2 | V |
| L14 | e + O(3P) -> O(3So) + e | 3.89e-15 | 0 | 9.75 | 9.51 | [Kim06] Table 2.2 | V |
| L15 | e + O(3P) -> O(h*) + e | 4.31e-14 | 0 | 18.59 | 12.0 | [Kim06] Table 2.2 | V |

Use either the Kim rows L1-L3 or the Turner rows L1t-L7t for rotation and vibration, never both. The Turner set has the low-Te resonant vibrational branch and gives about twice the loss. Summing k dE per O2 molecule, I obtained 2.5e-17 against 9.2e-17 eV m^3/s at Te = 1 eV, 1.6e-16 against 2.9e-16 at Te = 2 eV and 3.0e-16 against 5.6e-16 at Te = 3 eV. The O2(a) excitation E7 alone contributes 1.6e-16, 4.6e-16 and 6.6e-16 eV m^3/s at the same Te, so it is as important as all vibrational channels combined. [Kim06] states that its excitation rates come from the Phelps compilation and its atomic O rates from Laher and Gilmore. The calculation script is in the session scratchpad, and the numbers are reproducible from the table values.

### 1.3 Elastic momentum transfer

| # | Reaction | k | Source | Tag |
|---|---|---|---|---|
| M1 | e + O2 elastic | 4.7e-14 Te^0.5 | **rec** [Kim06] Table 2.1 Kel | V |
| M1a | same | 4.15e-14 Te^0.599 exp(-0.016/Te) | [Osca24] #13, Turner r24 | V2 |
| M2 | e + Ar elastic | 2.336e-14 Te^1.609 exp[0.0618 (log Te)^2 - 0.1171 (log Te)^3] | [Osca24] Table A2 #107, citing Hurlbatt et al. 2017 | V2 |

The energy loss per elastic event is 3 (me/M) Te in a Maxwellian treatment, with M the target mass. [Osca24] writes "log" without saying whether it is natural or decimal. The two readings give the same value within 1% at Te = 1.3-2 eV and differ by 21% at Te = 4 eV, so the ambiguity should be resolved against the original before use. The existing Ar lookup tables already contain e-Ar elastic loss, so M2 is only needed if those tables are replaced.

## 2. Heavy-particle reactions at 300 K

| # | Reaction | k at 300 K | Temperature form | Source and location | Tag |
|---|---|---|---|---|---|
| H1 | O- + O2+ -> O + O2 | 2.6e-14 | (300/Ti)^0.44 | **rec** [Kim06] Table 2.1 Krec and Appendix A | V |
| H2 | O- + O2+ -> 3 O | 2.6e-14 | (300/Ti)^0.44 | **rec** [Kim06] Table 2.1 Krec2 | V |
| H1a | O- + O2+ -> O + O2 | 1.4e-13 | const | [LL94] Table 1 k5 | V |
| H1b | O- + O2+, each of two channels | 1.61e-14 | (300/T)^1.1 | [Osca24] Table A6 #305 and #306, Turner r207 and r208 | V2 |
| H1c | O2+ + O- -> O2 + O | 9.6e-14 | (300/Tg)^0.5 | [Dias23] Table 2 R67, from Eliasson and Kogelschatz | V |
| H3 | O- + O+ -> 2 O | 4.0e-14 | (300/Ti)^0.43 | **rec** [Kim06] Table 2.1 Krec3 and Appendix A | V |
| H3a | same | 2.7e-13 | const | [LL94] Table 1 k6 | V |
| H3b | same | 3.10e-14 | (300/T)^1.1 | [Osca24] Table A6 #302, Turner r186 | V2 |
| H3c | same | 2.8e-13 | const | [Dias23] Table 2 R63, from Olson et al. 1970 | V |
| H4 | O- + Ar+ -> O + Ar | 2.7e-13 | const | [LL94] Table 6, assumed equal to its own O-/O+ rate, footnote a | V |
| H4a | same | 2.7e-17 | const | [Dong26] Table A1 #36, probably a misprint for 2.7e-13 | V2, suspect |
| H4b | same | no rate; uses the O- + O2+ cross section | | [Derzsi23] Table 1 process 5 | V |
| H5 | O- + O -> O2 + e | 1.6e-16 | const | **rec** [Kim06] Table 2.1 Kdet and Appendix A, measurement by Belostotsky et al., (1.6 ± 0.3)e-16 | V |
| H5a | same | 2.30e-16 | (300/T)^1.3 | [Osca24] Table A3 #177, Turner r155 | V2 |
| H5b | same | 1.3e-15 | const | [Dias23] Table 2 R61, citing Fridman 2008 | V |
| H5c | same | 1.4e-16 | const | [Dong26] Table A1 #27 | V2 |
| H6 | O- + O2(a) -> O2 + O + e | 3.3e-17 | const | **rec as lower bound** [Kim06] Table 2.1 Krec4, Upschulte et al. | V |
| H6a | same, alternative measurements | 1.3e-16 and 3e-16 | | quoted in [Kim06] Appendix A from Belostotsky et al. and Fehsenfeld et al. | V |
| H6b | O- + O2(a) -> products | 1.5e-16 at 400 K | | [GH16] text and [Proto18] text, from Midey et al. | V |
| H6c | O- + O2(a) -> O3 + e | 6.1e-17 | const | [Osca24] #214, Turner r204 | V2 |
| H6d | O- + O2(a) -> O + O2- | 4.07e-17 | 7.9e-16 exp(-890/T) | [Osca24] #213, Turner r203 | V2 |
| H6e | O- + O2(a) -> O3 + e | 1.43e-16 | 0.75 x 1.9e-16 | [Dias23] Table 2 R60 | V |
| H6f | same | 1.0e-16 | const | [Dong26] Table A1 #28 | V2 |
| H7 | O- + O2 -> O3 + e, mapped to O + O2 + e here | 1.0e-18 | const | [Dias23] Table 2 R59, citing Fridman; same value in [Osca24] #210, Turner r198 | V |
| H7a | O- + O2 -> O2 + O + e | 2.4e-18 | const | [Dong26] Table A1 #54, attributed to Toneli 2015 | V2 |
| H8 | Ar+ + O2 -> O2+ + Ar | 1.2e-17 | const | **rec** [LL94] Table 6, from Rebrion, Rowe and Marquette 1989 | V |
| H8a | same | 4.90e-17 | (300/T)^0.78 | [Osca24] Table A5 #272, attributed to Gudmundsson and Thorsteinsson 2007 | V2 |
| H8b | same | 1.2e-17 | const | [Dong26] Table A1 #32 | V2 |
| H9 | O+ + O2 -> O2+ + O | 2.0e-17 | (300/Ti)^0.5 | **rec** [Kim06] Table 2.1 Kch, from Eliasson and Kogelschatz | V |
| H9a | same | 2.1e-17 | (300/T)^0.4 | [Osca24] #208, Turner r189 | V2 |
| H9b | same | 2e-17 | (300/Tg)^0.5 | [Dias23] Table 2 R65 | V |
| H10 | O+ + O2(a) -> O2+ + O | 2e-17 | (300/Tg)^0.5 | [Dias23] Table 2 R66 | V |
| H11 | Ar+ + O -> O+ + Ar | 1.2e-17 | const | [LL94] Table 6, footnote d says it was estimated equal to Ar+ + O2 | V |
| H11a | same | 6.40e-18 | const | [Osca24] Table A5 #275, attributed to G and T 2007 | V2 |
| H12 | Ar* + O2 -> Ar + 2 O, total | 2.25e-16 | const | **rec** sum of [Osca24] Table A5 #276, #279 and #282, 1.035e-16 + 1.17e-16 + 4.5e-18, with products O+O, O+O(1D), O+O(1S) all mapped to 2 O(3P) | V2 |
| H12a | Ar* + O2 -> Ar + O + O | 5.8e-17 | const | [LL94] Table 6, footnote c estimated from NH3 data | V |
| H12b | Ar* + O2 -> Ar + O2 | 1.12e-15 | const | [LL94] Table 6, footnote b estimated from Cl2 and N2 | V, estimate |
| H13 | Ar* + O -> Ar + O | 8.1e-18 | const | [LL94] Table 6, footnote b estimate | V |
| H13a | same | 4.1e-17 | const | [Osca24] Table A5 #264, attributed to G and T 2007 | V2 |
| H13b | same | 7.6e-17 | const | [Osca24] Table A5 #296, its refs 28 and 150; listed in addition to #264 | V2 |
| H14 | O2(a) + O2 -> 2 O2 | 2.2e-24 | (Tg/300)^0.8 | [Dias23] Table 2 R26 | V |
| H14a | same | 1.73e-24 | 3.6e-24 exp(-220/T) | [Osca24] #163, Turner r126 | V2 |
| H15 | O2(a) + O -> O2 + O | 7e-22 | const | [Dias23] Table 2 R23, marked as a corrected typo | V |
| H15a | same | 1.0e-22 | const | [Osca24] #139, Turner r106 | V2 |
| H16 | O2(a) + O + O2 -> 2 O2 + O | 3e-44 m^6/s | const | [Dias23] Table 2 R24 | V |
| H17 | O(1D) + O2 -> O + O2 | 4.1e-17 | const | [LL94] Table 1 k10, only needed if O(1D) is added | V |

Ar+ + O2 needs a comment. Ar* at 11.55 eV cannot Penning-ionize O2, whose ionization energy is 12.06 eV, and the reverse charge transfer O2+ + Ar is endothermic, as stated in [LL94] section II. Ion-ion recombination with the (300/Ti)^x forms should be evaluated with Ti = Tg = 300 K, because in a drift-diffusion model with local field ion heating is not resolved.

## 3. Argon reactions with Arrhenius forms

The existing Ar model uses lookup tables, so these are listed only for comparison and for a consistency check of the lumped 4s state. Keep ionization, excitation to the lumped 4s, stepwise ionization, superelastic de-excitation, metastable pooling and two-body quenching from the existing Ar set. Ar* + O2 (H12) and Ar* + O (H13) are the only new Ar* losses, and at 1 Torr H12 gives an Ar* loss frequency of 1.45e6 s^-1 with the recommended value. This is far above typical electron quenching, so Ar* density will drop strongly compared with pure Ar, which agrees with the statement in [Derzsi23] that small O2 admixtures reduce the Ar metastable density.

| # | Reaction | k | dE | Source | Tag |
|---|---|---|---|---|---|
| A1 | e + Ar -> Ar+ + 2e | 1.23e-13 exp(-18.68/Te) | n.g. | [LL94] Table 3 k1 | V |
| A1a | same | 2.3e-14 Te^0.59 exp(-17.44/Te) | 15.76 | [Osca24] Table A2 #108 | V2 |
| A2 | e + Ar -> Ar* + e, all excited states lumped | 3.71e-14 exp(-15.06/Te) | n.g. | [LL94] Table 3 k2 | V |
| A2a | e + Ar -> Ar(4s), sum of four channels | 5.0e-15 exp(-12.64/Te) + 1.4e-15 exp(-12.42/Te) + 1.9e-15 exp(-12.60/Te) + 2.7e-16 exp(-12.14/Te) | 11.55, 11.72, 11.62, 11.83 | [Osca24] Table A2 #109 to #112 | V2 |
| A2b | e + Ar -> Ar* + e | 9.73e-16 Te^-0.07 exp(-11.69/Te) | n.g. | [Dong26] Table A1 #2 | V2 |
| A3 | e + Ar* -> Ar+ + 2e | 2.05e-13 exp(-4.95/Te) | n.g. | [LL94] Table 3 k3 | V |
| A3a | e + Arm -> Ar+ + 2e | 6.8e-15 Te^0.67 exp(-4.2/Te) | 4.12 | [Osca24] Table A2 #115 | V2 |
| A4 | e + Ar* -> Ar + e | 2.0e-13 | n.g. | [LL94] Table 3 k4 | V |
| A4a | e + Arm -> Ar + e | 4.3e-16 Te^0.74 | 0 | [Osca24] Table A2 #114 | V2 |
| A4b | e + Arm -> Arr + e | 3.7e-13 | 0.09 | [Osca24] Table A2 #116 | V2 |
| A5 | Ar* + Ar* -> Ar + Ar+ + e | 6.2e-16 | | [LL94] Table 3 k5 | V |
| A5a | 2 Arm -> Ar + Ar+ + e | 6.4e-16 | | [Osca24] Table A4 #262 | V2 |
| A6 | Ar + Arm -> 2 Ar | 2.1e-21 | | [Osca24] Table A4 #263 | V2 |

A3 and A3a differ by a factor of about 10 at Te = 3 eV, and A4 and A4a by about three orders of magnitude. The 2.0e-13 of [LL94] is close to the Arm -> Arr mixing rate A4b of [Osca24], which suggests that the old value describes collisional mixing within the 4s manifold rather than de-excitation to the ground state. Do not mix the two families. The ionization form of [Dong26] #3 prints Te^-0.57 where [Osca24] prints Te^0.59, and one of them is a misprint.

## 4. Transport at 1 Torr and 300 K

### 4.1 Ion reduced mobilities

No open source that I could read gives numbers for all eight ion-gas pairs. The LXCat Viehland database lists measured data for 40Ar+ in Ar with 6 records, O2+ in O2 with 10 records, O2+ in Ar with 1 record, 16O+ in Ar with 2 records and 16O- in O2 with 4 records, and the Phelps database lists Ar+ in Ar. I found no entries for Ar+ in O2, O+ in O2 or O- in Ar. I did not download them because LXCat requires the user to accept its terms of use, and I did not accept them on your behalf. These records are the best measured source and should replace the estimates below.

The values below are the Langevin polarization limit K0 = 13.876 / sqrt(alpha mu), with K0 in cm^2 V^-1 s^-1 at N0 = 2.6868e25 m^-3, alpha in Å^3 and mu the reduced mass in amu. The polarizabilities alpha(O2) = 1.562 Å^3 and alpha(Ar) = 1.664 Å^3 are taken from [Derzsi23], which quotes the NIST CCCBDB. The constant 13.876 is from memory, so every Langevin entry is U. The Langevin limit ignores resonant charge exchange and overestimates the mobility of Ar+ in Ar and O2+ in O2, and it does not hold at the high E/N found in the sheaths.

| Ion | Gas | Langevin K0, cm^2/Vs | Langevin N mu, 1/(V m s) | Measured zero-field value | Tag |
|---|---|---|---|---|---|
| Ar+ | Ar | 2.41 | 6.47e21 | 1.53 cm^2/Vs, N mu = 4.11e21, from memory | U |
| Ar+ | O2 | 2.63 | 7.08e21 | none found | U |
| O2+ | Ar | 2.55 | 6.86e21 | in LXCat Viehland, not retrieved | U |
| O2+ | O2 | 2.78 | 7.46e21 | 2.248 ± 0.015 cm^2/Vs at 273 and 294 K, N mu = 6.04e21, from a search snippet of Aust. J. Phys. 1975, page not opened | U |
| O+ | Ar | 3.18 | 8.55e21 | in LXCat Viehland, not retrieved | U |
| O+ | O2 | 3.40 | 9.13e21 | none found; [Dias23] uses the E/N = 60 Td value below 60 Td, figure only | U |
| O- | Ar | 3.18 | 8.55e21 | none found | U |
| O- | O2 | 3.40 | 9.13e21 | in LXCat Viehland; [Dias23] figure 3 only | U |

Blanc's law gives 1/(N mu)_mix = 0.8/(N mu)_Ar + 0.2/(N mu)_O2. With Langevin values for both gases, (N mu)_mix is 6.58e21 for Ar+, 6.97e21 for O2+, 8.66e21 for O+ and 8.66e21 for O-, in units of 1/(V m s). Replacing the like-pair values by the measured numbers above gives 4.49e21 for Ar+ and 6.68e21 for O2+. All of these are U. For the sheath, the existing Ar+ table in the Ar model should be kept and scaled by Blanc's law with the Ar+ in O2 Langevin value, and the ion diffusion coefficients follow from Einstein's relation with Ti = 300 K, as done in [Dias23].

### 4.2 Electron transport

No open source I read gives BOLSIG+ results for an 80/20 Ar/O2 mixture. The values below come from the momentum-transfer rate coefficients M1 and M2 through N mu_e = e/(me (0.8 k_Ar + 0.2 k_O2)) and N D_e = N mu_e Te, with Te = 2/3 of the mean energy. This is the constant-collision-frequency approximation with Maxwellian rate coefficients, which is the same as Blanc's law for electrons. It is poor for argon because of the Ramsauer minimum, so all entries are U and should be replaced by a BOLSIG+ calculation for the actual mixture, using the same cross-section family as the existing Ar tables.

| Mean energy, eV | Te, eV | N mu_e pure Ar | N mu_e pure O2 | N mu_e 80/20 | N D_e 80/20 | Tag |
|---|---|---|---|---|---|---|
| 2 | 1.33 | 4.73e24 | 3.24e24 | 4.33e24 | 5.77e24 | U |
| 3 | 2.00 | 2.49e24 | 2.65e24 | 2.52e24 | 5.04e24 | U |
| 4 | 2.67 | 1.64e24 | 2.29e24 | 1.73e24 | 4.63e24 | U |
| 5 | 3.33 | 1.22e24 | 2.05e24 | 1.33e24 | 4.42e24 | U |
| 6 | 4.00 | 9.8e23 | 1.87e24 | 1.09e24 | 4.34e24 | U |

Units are 1/(V m s) for N mu_e and 1/(m s) for N D_e. The natural-log reading of M2 was used.

### 4.3 Neutral diffusion

I computed binary coefficients with equation 9 of [Dias23], N D = 1.929e21 sqrt(Tg/(2 mu)) / (sigma^2 Omega11*), with mu in amu and sigma in Å. The Lennard-Jones parameters for O and O2 are from [Dias23] Table 4, namely eps/k = 80.0 K and sigma = 2.75 Å for O and 107.4 K and 3.458 Å for O2. The Ar parameters, 93.3 K and 3.542 Å, and the Neufeld fit used for Omega11* are from memory, so all results are U. O2(a) is given the O2 parameters and Ar* the Ar parameters, which is the assumption [Dias23] makes for excited states. The mixture value uses Blanc's law, which is the Wilke formula of [Dias23] equation 8 when the diffusing species is dilute.

| Species | N D in Ar | N D in O2 | N D in 80/20 mix | D at 1 Torr, m^2/s | Tag |
|---|---|---|---|---|---|
| O(3P) | 7.72e20 | 8.06e20 | 7.78e20 | 2.42e-2 | U |
| O2(a) | 4.82e20 | 5.10e20 | 4.87e20 | 1.51e-2 | U |
| Ar* | 4.52e20 | 4.82e20 | 4.57e20 | 1.42e-2 | U |

N D is in 1/(m s). Measured Ar metastable diffusion in Ar is lower than the ground-state self-diffusion computed here, so keep the Ar* diffusion coefficient of the existing Ar model and apply Blanc's law with the Ar*-O2 entry above.

### 4.4 Wall loss probabilities

| Quantity | Value | Surface and conditions | Source | Tag |
|---|---|---|---|---|
| gamma O recombination | 0.5 | stainless steel, pure O2, 2 mTorr, Booth and Sadeghi | [Proto18] section II.A | V |
| gamma O recombination | 0.5 for p ≤ 10 mTorr, then 0.43, 0.33, 0.27, 0.23, 0.2, 0.15, 0.13 at 15, 25, 35, 40, 50, 60, 70 mTorr | from Gomez, Steen and Graham 2002 | [Kim06] Table 2.1 | V |
| gamma O recombination | 0.1438 exp(2.5069/p[mTorr]), which is 0.144 at 1000 mTorr | fit used for O2 partial pressure above 2 mTorr | [Osca24] equation 24 and [Dong26] Table A2 #96, attributed to Gudmundsson and Thorsteinsson 2007 and Toneli 2015 | V2 |
| gamma O recombination | 0.2 | model choice | [COMSOL] Table 4 | V |
| gamma O2(a) quenching | 7e-3 and 4.4e-3 | Fe | [Proto18] Table II, from Sharpless and Slanger and from Ryskin and Shub | V |
| gamma O2(a) quenching | < 1e-3 and 5.9e-5 | Al | [Proto18] Table II, same two sources | V |
| gamma O2(a) quenching | 0.007 | used by Gudmundsson for electrodes | [Kim06] Table 2.1, [GH16] Table 1 | V |
| gamma O2(a) quenching | 8e-4 | Ar/O2 CCP model | [Derzsi23] section 2 | V |
| gamma O2(a) quenching | 2.2e-4 | Pyrex discharge tube | [Dias23] Table 2 R70 | V |

The fit 0.1438 exp(2.5069/p) is anchored to data at or below 70 mTorr, so its value of 0.144 at 1 Torr is an extrapolation. No measurement on stainless steel or aluminium at 1 Torr was found, and none of the sources gives O2(a) quenching on stainless steel. For stainless steel the Fe values of 4e-3 to 7e-3 are the nearest, and for aluminium the values span 6e-5 to 1e-3.

### 4.5 Secondary electron emission

| Ion | gamma | Context | Source | Tag |
|---|---|---|---|---|
| Ar+ | 0.1 | PIC/MCC fit to PROES, Ar/O2 CCP, 120 Pa | [Derzsi23] section 2 | V |
| O2+ | 0.01 | same | [Derzsi23] section 2 | V |
| Ar+ | 0.07 | model input, 5.8 eV mean secondary energy | [COMSOL] Table 4 | V |
| O2+ and O+ | 0.05 | model input, 4 eV mean secondary energy | [COMSOL] Table 4 | V |
| O2+, O+ | energy-dependent fits for oxidized metal | Gudmundsson PIC runs | [GH16], [Proto18], from Hannesdottir and Gudmundsson 2016, numbers not read | U |

## 5. Species and reactions not tracked, and the case for O3 and O(1D) at 1 Torr

None of the sources I read shows that O3 or O(1D) controls O- at 1 Torr in an Ar/O2 CCP, so both are omitted. Using the rates above, I made the following estimates at 1 Torr and 300 K with n(O2) = 6.44e21 m^-3. O(1D) is quenched by O2 at 4.1e-17 m^3/s [LL94 k10], which gives a lifetime of about 4 µs, so its density remains small and E5 can deposit O(3P). Three-body O3 formation with the [Dias23] R56 and R57 rate, 5.8e-46 m^6/s at 300 K, converts an O atom at about 0.1 s^-1, while diffusive wall loss in a 2.54 cm gap runs at about 370 s^-1, so O3 is negligible. Three-body attachment e + 2 O2, at 3.6e-43/Te exp(-0.052/Te) m^6/s [Osca24 #79], runs at about 5 s^-1 against 1.9e5 s^-1 for dissociative attachment at Te = 3 eV, so it can be dropped.

Detachment from O- by ground-state O2 (H7) cannot be dismissed. At 1e-18 m^3/s it gives an O- loss frequency of 6.4e3 s^-1. For comparison, associative detachment H5 gives 1.0e4 s^-1 if n(O) is 1% of n(O2), H6 gives 2e3 to 9e3 s^-1 if n(O2(a)) is 1% of n(O2), and mutual neutralization gives only about 5e2 s^-1 at an ion density of 1e16 m^-3. H7 is in [Dias23] and Turner's set but not in Gudmundsson's set as transcribed by [Kim06], so it should be included and its uncertainty tested.

O2(b), O2-, O3-, O4+ and the excited Ar 4p and resonance states are not tracked. [Dong26] and [Osca24] include them for lower-pressure or VUV work.

## 6. Main conflicts between sources

| Item | Values, in m^3/s unless noted | Spread |
|---|---|---|
| Dissociative attachment E6 at Te = 3 eV | Kim 2.9e-17, LL94 1.36e-16, Turner 1.78e-16 | factor 6; at Te = 1 eV, Kim 2.0e-18 against LL94 2.4e-13 |
| O- + O2+ total | Kim 5.2e-14, Turner 3.2e-14, Dias 9.6e-14, LL94 1.4e-13 | factor 4 |
| O- + O+ | Kim 4.0e-14, Turner 3.1e-14, LL94 2.7e-13, Dias 2.8e-13 | factor 9 |
| O- + O associative detachment | Kim 1.6e-16, Dong 1.4e-16, Turner 2.3e-16, Dias 1.3e-15 | factor 9 |
| O- + O2(a) detachment | 3.3e-17 to 3e-16 across [Kim06], [GH16], [Osca24], [Dias23] | factor 9 |
| Ar+ + O2 charge transfer | LL94 and Dong 1.2e-17, Osca 4.9e-17 | factor 4 |
| Ar* + O2 | Osca sum 2.25e-16, LL94 5.8e-17 dissociation plus 1.12e-15 quenching | factor 5 in total; LL94's quenching value is an estimate |
| Ar* + O | LL94 8.1e-18, Osca 4.1e-17 and 7.6e-17 | factor 9 |
| O2 vibration and rotation loss | Turner about 2 times Kim at Te = 2-3 eV | factor 2 |
| gamma O at 1 Torr | 0.13 to 0.5 | factor 4 |
| gamma O2(a) | 6e-5 to 7e-3 | two orders |

## 7. Recommended minimal set

The recommended set uses E1, E2, E4, E5, E6, E7, E8, E9, E10, E11, E13, E14 and E15 for species-changing electron reactions, with E3 and E12 optional, plus L1-L7 and L10-L15 as energy-loss channels and M1 for O2 elastic loss. Heavy-particle reactions are H1, H2, H3, H4 with 2.7e-13 or, for consistency with Kim, the O- + O+ value 4.0e-14, H5, H6, H7, H8, H9, H10, H12 and H13, with H14-H16 negligible at these densities but harmless. Wall coefficients should be gamma O = 0.15 with a sensitivity run at 0.5, gamma O2(a) = 7e-3 for steel and 1e-3 for aluminium, and gamma = 0.07 for Ar+ and 0.05 for O2+ and O+, with Derzsi's 0.1 and 0.01 as a sensitivity case.

## 8. References

- **[LL94]** C. Lee and M. A. Lieberman, "Global model of Ar, O2, Cl2 and Ar/O2 high density plasma discharges", Memorandum UCB/ERL M94/49, University of California, Berkeley (1994). Table 1 is the oxygen set from Lee, Graves, Lieberman and Hess, J. Electrochem. Soc. 141 (1994), cited as its reference 10. Table 3 is the argon set and Table 6 the argon-oxygen set. https://www2.eecs.berkeley.edu/Pubs/TechRpts/1994/ERL-94-49.pdf
- **[Kim06]** S. Kim, "An improved global model for electronegative discharge and ignition conditions for peripheral plasma connected to a capacitive discharge", PhD thesis, Technical Report UCB/EECS-2006-56, University of California, Berkeley (2006). Tables 2.1-2.3 and Appendix A give the oxygen set revised from J. T. Gudmundsson, J. Phys. D 37, 2073 (2004). https://www2.eecs.berkeley.edu/Pubs/TechRpts/2006/EECS-2006-56.pdf
- **[Osca24]** M. Osca Engelbrecht et al., "Numerical investigation of vacuum ultra-violet emission in Ar/O2 inductively coupled plasmas", arXiv:2402.08092 (2024). Tables A1-A6 and Table 3 and equation 24 reproduce Turner, Plasma Sources Sci. Technol. 24, 035027 (2015), by reaction number, and Gudmundsson and Thorsteinsson (2007). https://arxiv.org/abs/2402.08092
- **[Dong26]** W. Dong, Y. Wang, Y.-F. Zhang and Y.-H. Song, "The effect of surface quenching coefficients of O2(a) and O2(b) on capacitively coupled Ar/O2 discharge: a global/equivalent circuit model study", arXiv:2601.08138. Tables A1 and A2 cite Liu et al., PSST 24, 025035 (2015), Gudmundsson and Thorsteinsson (2007) and Toneli et al. (2015). https://arxiv.org/abs/2601.08138
- **[Dias23]** T. C. Dias et al., "A reaction mechanism for oxygen plasmas", arXiv:2305.03674 (2023). Table 2, Table 4 and equations 8-9 are used. https://arxiv.org/abs/2305.03674
- **[Proto18]** A. Proto and J. T. Gudmundsson, "The role of surface quenching of the singlet delta molecule in a capacitively coupled oxygen discharge", arXiv:1807.03102, published in Plasma Sources Sci. Technol. 27, 074002 (2018). Table II and section II.A are used. https://arxiv.org/abs/1807.03102
- **[GH16]** J. T. Gudmundsson and H. Hannesdottir, "On the role of metastable states in low pressure oxygen discharges", arXiv:1612.05209, AIP Conf. Proc. 1811, 120001 (2017). Table 1 and the text on O- + O2(a) are used. https://arxiv.org/abs/1612.05209
- **[Derzsi23]** A. Derzsi et al., "Frequency-dependent electron power absorption mode transitions in capacitively coupled argon-oxygen plasmas", arXiv:2307.10319 (2023). Table 1, the surface coefficients and the polarizabilities in section 2 are used. https://arxiv.org/abs/2307.10319
- **[COMSOL]** COMSOL Multiphysics Application Library, "Model of an argon/oxygen capacitively coupled plasma reactor", version 6.4 documentation, Table 4. https://doc.comsol.com/6.4/doc/com.comsol.help.models.plasma.ccp_argon_oxygen/models.plasma.ccp_argon_oxygen.pdf
- **[GT07]** J. T. Gudmundsson and E. G. Thorsteinsson, Plasma Sources Sci. Technol. 16, 399 (2007), doi:10.1088/0963-0252/16/2/025. Only the abstract on the IRIS record was read, which states that Ar metastable quenching by O2 is negligible for O production and that O- is formed mainly by dissociative attachment to O2 and O2(a). https://iris.landsbokasafn.is/en/publications/oxygen-discharges-diluted-with-argon-dissociation-processes/
- **LXCat**, Viehland and Phelps databases, swarm and transport data, identified but not downloaded. https://nl.lxcat.net/data/set_type.php
- **Not read and not used for any V value.** These are Gudmundsson's report RH-17-2004, which was not found online, Lee, Graves and Lieberman, J. Electrochem. Soc. 141, 1546 (1994), Lieberman and Lichtenberg, Principles of Plasma Discharges, 2nd ed., and Toneli et al., J. Phys. D 48, 325202 (2015), which are paywalled.
