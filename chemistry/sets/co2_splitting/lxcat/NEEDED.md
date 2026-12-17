# CO2 plasma data search, retrieved 2026-12-07/08

This file records a search for downloadable data tables on CO2 electron-impact dissociation, resonant vibrational excitation of CO2 and CO, and ion-ion mutual neutralisation in CO2 plasmas. All new downloads were placed in `extra_download/`, with one subfolder per source, and no downloaded file was executed or modified. The local time of the search was the evening of 2026-12-07, while the LXCat server stamped its files with 08 Dec 2026, so the LXCat retrieval date to cite is 8 December 2026.

## Downloaded files

| Subfolder | File | Format | Source and version | SHA256 |
|---|---|---|---|---|
| `LXCat_nl_IST_Itikawa_Morgan_Phelps` | `CO2_CO_crosssections_IST_Itikawa_Morgan_Phelps.txt` | LXCat/BOLSIG+ text, CRLF | nl.lxcat.net, databases IST-Lisbon, Itikawa, Morgan and Phelps, species CO2 and CO, all processes, generated 08 Dec 2026 | `ff6934dd08081ecf84f4d795683732dd0dce18e10d9fab9ee8eab513147673a6` |
| `LXCat_nl_IST_Itikawa_Morgan_Phelps` | `CO2_CO_crosssections_IST_Itikawa_Morgan_Phelps.xml` | LXCat XML export of the same selection | as above | `b95f87137cd4248ade16dad323c17b91eda0b04aa9cb3576bcfad341de60e9e4` |
| `LXCat_nl_Biagi_Hayashi` | `CO2_crosssections_Biagi_Hayashi.txt` | LXCat/BOLSIG+ text, CRLF | nl.lxcat.net, Biagi database with Magboltz v11.6 CO2, updated 2 Oct 2019, and Hayashi CO2, updated 16 Jul 2018 | `69e19de59b5abecec4b3c0de7250baa36efbee5a9da2cdac5475cc51ee7bf262` |
| `LXCat_nl_Biagi_Hayashi` | `CO2_crosssections_Biagi_Hayashi.xml` | LXCat XML | as above | `0c0663ffb066aaa66731190770ca97a04c4c4b813e58ae4e8eac938bad5552bb` |
| `LoKI-GM_github` | `CO2_pulse_lookUpTableRateCoeff.txt` | whitespace table, rate coefficients in m3/s against reduced field in Td, header lists process IDs | LoKI-Suite/LoKI-GM, tree `b93c971df78f7c9fd30aed1cf7a8308773e4c4fa`, `Code/Input/CO2/pulse/`, GPL-3.0 | `6bf55390d3935dd5fcdafd835af5ef77d99fc0c2ef63db6cfcfa7fe1bd0e988b` |
| `LoKI-GM_github` | `CO2_energyVibLevCO2X.txt` | two columns, state and energy in eV | same tree, `Code/Input/CO2/` | `2df4e2afefcbcc6140b6627904826e4861dfbae30bec49db323a431aef7df4e5` |
| `LoKI-GM_github` | `CO2_statWeightCO2X.txt` | two columns, state and statistical weight | same tree | `642f4ee127a3815df4aaf428aa3f9a6b737c8d52e8a661a19c61e4a3446a77a3` |
| `LoKI-GM_github` | `CO2_CO2_effectivePop.txt` | LoKI population file | same tree | `49664dcd65abded91ce8834e7273e23496ba73840e089156edc84bdcea1091ef` |
| `LoKI-GM_github` | `CO_energyVibLevCOX.txt` | two columns, CO(X,v=0-10) energies after Kozák and Bogaerts 2014 | same tree, `Code/Input/CO/` | `7977101f96b2d2ade7ddb3e8dfee6d4e574b5abaee8726e922c4e36710d925fe` |
| `LoKI-GM_github` | `Databases_harmonicFrequencies.txt`, `Databases_anharmonicFrequencies.txt` | two columns in cm-1 from NIST CCCBDB | same tree, `Code/Input/Databases/` | `7f35d7b4...b18995`, `2bb478ee...7e3a` |
| `JPCRD2024_Song_Table7_transcribed` | `CO2_neutral_dissociation_CosbyHelm1992.txt` | LXCat-style text block in m2, written by hand | transcription of Table 7 of Song et al. (2024), which digitises Cosby and Helm (1992), see Item 1 | `342d11d4339da1bbe63d26e680fd18d418b5a25554fee542358396a3c79febde` |

The LoKI-GM files `CO2_LXCat.txt`, `CO2_LXCat_extra.txt` and `CO_LXCat_extra.txt` at the same commit were byte-identical to the local `IST-Lisbon_CO2.txt`, `IST-Lisbon_CO2_extra.txt` and `IST-Lisbon_CO_extra.txt`, so they were deleted from the download folder after the SHA256 comparison, and it was noted that the GitHub URL `IST-Lisbon/LoKI` now redirects to `LoKI-Suite/LoKI-GM`, whose last push was on 2026-11-25. The LXCat terms of use, which were accepted through the site's click-through page, state that the databases remain the property of their contributors and must not be redistributed by third parties, and they require citation of each database, the site and the retrieval date. The LXCat download worked with plain HTTP form posts in the sequence `set_type.php`, `set_databases.php`, `set_specB.php`, `set_groups.php`, `set_processes.php` and `output.php`, followed by the files in `/cache/<id>/`, and no browser was needed.

## Item 1. CO2 electron-impact dissociation

The local `IST-Lisbon_CO2_extra.txt` already held the three dissociation-related channels of the IST-Lisbon CO2-elec group, all marked UPDATED 2026-06-10. These channels were E + CO2 -> E + CO(X) + O(1D) with a 7 eV threshold, E + CO2 -> E + CO2(e1) with a 7 eV threshold, and E + CO2 -> E + CO(a3P) + O(3P) with a 10.5 eV threshold, together with dissociative attachment from Lowke, Phelps and Irwin (1973) and total ionisation from Itikawa (2002). A check of the tables showed that the O(1D) channel was exactly 15% of the Phelps 7 eV cross section, peaking at 9.0e-22 m2 against 6.0e-21 m2, and that the CO2(e1) channel carried the remaining 85%, while the 10.5 eV channel was the full Phelps 10.5 eV cross section extended to 1 keV. This partition is case D of Liu et al. (2025, Plasma Sources Sci. Technol. 34 035003, DOI 10.1088/1361-6595/adba86), and the LXCat IST-Lisbon header cites both Grofulovic et al. (2016, J. Phys. D 49 395207) and Liu et al. (2025), so the IST-Lisbon choice was already in hand and needed no new download.

| Data set | Status | Where it is | What it contains |
|---|---|---|---|
| IST-Lisbon, Grofulovic 2016 and Liu 2025 | already local, also in new LXCat download | `IST-Lisbon_CO2_extra.txt`, LXCat permlink www.lxcat.net/IST-Lisbon | 15% of Phelps 7 eV to CO(X)+O(1D), 85% to CO2(e1), 100% of Phelps 10.5 eV to CO(a3P)+O(3P) |
| Phelps database CO2 | downloaded | `LXCat_nl_IST_Itikawa_Morgan_Phelps/*.txt`, block "CO2 -> CO2*(7.0eV)" and "CO2*(10.5eV)", updated 2010-06-23 | 7 eV trapezoid, 6.0e-21 m2 from 8.0 to 8.5 eV and zero at 11 eV, and 10.5 eV table ending at 100 eV with 6.3e-20 m2 |
| Morgan database CO2 | downloaded | same file, blocks "CO2*(7eV)" and "CO2*(10.5eV)", updated 2010-09-17 | numerically identical to the Phelps 7 eV and 10.5 eV tables up to 100 eV |
| Itikawa 2002 on LXCat | downloaded | same file, Itikawa CO2 group, updated 5 June 2012 | O(1S) production, dissociative ionisation channels and attachment, but no total neutral dissociation cross section |
| Biagi, Magboltz v11.6 | downloaded | `LXCat_nl_Biagi_Hayashi/*.txt` | separate "Dissociation 1Delta CO + O" levels from 6.5 to 8.75 eV, "Dissociation 1Pi CO + O" levels from 8.9 to 10.15 eV, "Dissociative excitation" at 11.048 eV and "Dissociation neutral dipole" levels from 13.78 to 19.75 eV, which Vialetto et al. used with a 50% dissociation factor according to Liu et al. (2025) |
| Hayashi CO2 | downloaded | same file | electronic excitation at 5.7, 9.0 and 11.0 eV without explicit dissociation labels |
| Cosby and Helm 1992 | transcribed only | `JPCRD2024_Song_Table7_transcribed/` | total neutral dissociation from 12.2 to 197 eV, peak 9.64e-21 m2 at 23.3 eV, with ±1 eV and ±30% uncertainty |
| Polak and Slovetsky 1976 | not found as a data file | none | Polak(i), from allowed transitions with a threshold near 7 to 9 eV, and Polak(ii), forming CO(a3Π), are only shown graphically in Liu et al. (2025, Fig. 1) |

The Cosby and Helm values came from Table 7 of the NIST-sponsored review by Song et al. (2024, J. Phys. Chem. Ref. Data 53 033102, DOI 10.1063/5.0215796), whose public-access copy at https://par.nsf.gov/servlets/purl/10536086 was read on 2026-12-08. That review reported that more than 95% of CO2 neutral dissociation yields CO + O, that Cosby and Helm partitioned the total into 73% CO(X) + O(1S) and 27% CO(a3Π) + O(3P), and that the LeClair and McConkey O(1S) cross section, which is the one stored in the LXCat Itikawa database, is about one seventh of the Cosby and Helm total and is often misquoted as total dissociation. The review also stated that its recommended data were supplied as an Excel supplement with one process per sheet, but the AIP page returned HTTP 403 behind a Cloudflare challenge, so that supplement was not obtained. Liu et al. (2025), which carries a CC BY 4.0 licence and is openly available at https://ira.lib.polyu.edu.hk/bitstream/10397/117806/1/Liu_2025_Plasma_Sources_Sci._Technol._34_035003.pdf, reported that rate coefficients computed from the Cosby and the Itikawa cross sections fell two orders of magnitude below the measurements of Morillo-Candas et al., and it therefore excluded them together with the Corvin and Corrigan inversion.

Still missing for Item 1 were a digitised Polak and Slovetsky (1976) table and the Excel supplement of Song et al. (2024). The Polak curves could be digitised from Fig. 1 of the CC-BY Liu et al. paper, or requested from the IST-Lisbon group, who reported having used them in Grofulovic et al. (2016), whereas the Song supplement would need a browser download from pubs.aip.org.

## Item 2. Resonant vibrational excitation of CO2 and CO

The LXCat Laporta database, permlink www.lxcat.net/Laporta, was queried on 2026-12-08 and held only D2(B,v), D2(X,v), N2(X,v), NO(v) and O2(v) state-resolved data, with no CO or CO2 species. Laporta, Tennyson and Celiberto (2016, Plasma Sources Sci. Technol. 25 06LT02, arXiv 1610.09532) stated in both the arXiv source and the published version that "the full set of data can be downloaded from the Phys4Entry database", and Song et al. (2024) recommended these data above 1 eV for multi-quantum and excited-state transitions with an uncertainty of about 40%. The arXiv source archive of that paper contained only TeX and EPS figures and no numerical tables, and the IOPscience article page showed no supplementary data file. The CO paper by Laporta, Cassidy, Tennyson and Celiberto (2012, Plasma Sources Sci. Technol. 21 045005, arXiv 1206.2268) computed cross sections and rates for all 81 CO(X) levels, but its arXiv source also had no data files and pointed to the same Phys4Entry site.

| Source | Status on 2026-12-07/08 | Data format if obtained | Licence |
|---|---|---|---|
| Phys4Entry DB, http://phys4entrydb.ba.imip.cnr.it/Phys4EntryDB/ | host refused connections on ports 80 and 443 | web query interface, no bulk files known | not stated |
| Old project page, users.ba.cnr.it/imip/cscpal38/phys4entry/database.html | connection timed out, Wayback copy of 2021-01-19 held only navigation | none | none |
| Wayback CDX for phys4entrydb.ba.imip.cnr.it | 78 captures, all HTML, CSS, JS or images, no data tables | none | none |
| LXCat Laporta database | reachable, no CO or CO2 | LXCat text | LXCat terms |
| IST-Lisbon CO set, already local | holds Laporta et al. (2012) for CO(X,v=0) to v=2 through v=10 only | LXCat text | LXCat terms |

The search therefore found no downloadable state-to-state v -> w tables for CO2 or CO, and no files for dissociative attachment or dissociation from excited vibrational levels. Zenodo and GitHub searches returned no mirror, and the only Zenodo hit, record 20509462 from 2 June 2026, held CO2 spectroscopic constants rather than electron cross sections. The Vialetto et al. data could not be located as files in the time available. Still missing for Item 2 were the full Laporta CO2 and CO v -> w tables and any DEA-from-v data, which would have to be requested from V. Laporta at vincenzo.laporta@cnr.it, the contact listed on LXCat, or from the CNR Bari group behind Phys4Entry.

## Item 3. Ion-ion mutual neutralisation in CO2 plasmas

The values below were read on 2026-12-08 from Table A4 of Kozák and Bogaerts (2014, Plasma Sources Sci. Technol. 23 045004, DOI 10.1088/0963-0252/23/4/045004), which IOPscience served as open access, from Table 8 of the author copy of Aerts, Martens and Bogaerts (2012, J. Phys. Chem. C 116 23257) at the University of Antwerp media library, and from Table A4 of the author copy of Koelman et al. (2017, Plasma Process. Polym. 14 1600155) at the same library. The Aerts rate table proved to be in the main paper, and the ACS supporting-information page returned HTTP 403, so the SI itself was not checked. Koelman et al. gave rates in m3/s and m6/s, which were converted below to cm3/s and cm6/s, and their reaction numbers follow those of Kozák and Bogaerts. Beuthe and Chang (1997, Jpn. J. Appl. Phys. 36 4997) was not accessed directly, so its values appear only as cited by Koelman et al. The UMIST RATE files at https://udfa.ajmarkwick.net could not be fetched because the server's TLS certificate chain failed verification, and certificate checks were not bypassed.

| ID in K&B 2014 | Reaction | K&B 2014, cm3/s or cm6/s | K&B source | Aerts 2012 no. and value | Koelman 2017 value and source |
|---|---|---|---|---|---|
| I26 | CO3- + CO2+ -> 2CO2 + O | 5.0e-7 | Hokazono and Fujimoto 1987 | (103), 5e-7, Hokazono | 5.0e-7, products CO2vb + CO2vb + O, Beverly 1982 |
| I27 | CO4- + CO2+ -> 2CO2 + O2 | 5.0e-7 | Hokazono and Fujimoto 1987 | (104), 5e-7, Hokazono | 5.0e-7, products CO2vb, Beverly 1982 |
| I28 | O2- + CO2+ -> CO + O2 + O | 6.0e-7 | Hokazono and Fujimoto 1987 | (105), 6e-7, Hokazono | 6.0e-7, product COv1, Beverly 1982 |
| I33 | C2O2+ + CO3- -> CO2 + 2CO + O | 5.0e-7 | Cenian et al. 1995 | (110), 5.0e-7, Cenian | 5.0e-7, Cenian |
| I34 | C2O2+ + CO4- -> CO2 + 2CO + O2 | 5.0e-7 | Cenian et al. 1995 | (111), 5.0e-7 | 5.0e-7, Cenian |
| I35 | C2O2+ + O2- -> 2CO + O2 | 6.0e-7 | Cenian et al. 1995 | (112), 6.0e-7 | 6.0e-7, Cenian |
| I36 | C2O3+ + CO3- -> 2CO2 + CO + O | 5.0e-7 | Cenian et al. 1995 | (113), 5.0e-7 | 5.0e-7, Cenian |
| I37 | C2O3+ + CO4- -> 2CO2 + CO + O2 | 5.0e-7 | Cenian et al. 1995 | (114), 5.0e-7 | 5.0e-7, Cenian |
| I38 | C2O3+ + O2- -> CO2 + CO + O2 | 6.0e-7 | Cenian et al. 1995 | (115), 6.0e-7 | 6.0e-7, Cenian |
| I40 | C2O4+ + CO3- -> 3CO2 + O | 5.0e-7 | Cenian et al. 1995 | (117), 5.0e-7 | 5.0e-7, Cenian |
| I41 | C2O4+ + CO4- -> 3CO2 + O2 | 5.0e-7 | Cenian et al. 1995 | (118), 5.0e-7 | 5.0e-7, Cenian |
| I42 | C2O4+ + O2- -> 2CO2 + O2 | 6.0e-7 | Cenian et al. 1995 | (119), 6.0e-7 | 6.0e-7, Cenian |
| I43 | O2+ + CO3- -> CO2 + O2 + O | 3.0e-7 | Hokazono and Fujimoto 1987 | (120), 3e-7, Hokazono | 3.0e-7, product CO2vb, Hokazono |
| I44 | O2+ + CO4- -> CO2 + 2O2 | 3.0e-7 | Hokazono and Fujimoto 1987 | (122), 3e-7, Hokazono | 3.0e-7, product CO2vb, Hokazono |
| I72 | O2- + O+ + M -> O3 + M | 2.0e-25 | Eliasson et al. 1987 | (149), 2.0e-25 | 1.0e-25 (300/Tg)^2.5, Beuthe and Chang 1997 |
| I73 | O2- + O+ -> O + O2 | 2.7e-7 | Gudmundsson and Thorsteinsson 2007 | (150), 2.7e-7 | 2.7e-7 (300/Tg)^0.5, Gudmundsson |
| I74 | O2- + O2+ -> 2O2 | 2.0e-7 | Gudmundsson and Thorsteinsson 2007 | (151), 2.0e-7 | 2.01e-7 (300/Tg)^0.5, Gudmundsson |
| I75 | O2- + O2+ -> O2 + 2O | 4.2e-7 | Hokazono and Fujimoto 1987 | (152), 4.2e-7 | 4.2e-7, Hokazono |
| I76 | O2- + O2+ + M -> 2O2 + M | 2.0e-25 | Eliasson et al. 1987 | (153), 2.0e-25 | 1.0e-25 (300/Tg)^2.5, Beuthe and Chang 1997 |
| I79 | O3- + O2+ -> O2 + O3 | 2.0e-7 | Eliasson et al. 1987 | (156), 2.0e-7 | 2.0e-7 (300/Tg)^0.5, Gudmundsson |
| I80 | O3- + O2+ -> O3 + 2O | 1.0e-7 | Eliasson et al. 1987 | (157), 1.0e-7 | 1.0e-7 (300/Tg)^0.5, Gudmundsson |
| I81 | O3- + O+ -> O3 + O | 1.0e-7 | Eliasson et al. 1987 | (158), 1.0e-7 | 1.0e-7 (300/Tg)^0.5, Beuthe and Chang 1997 |
| I84 | O- + O+ -> 2O | 4.0e-8 | Gudmundsson and Thorsteinsson 2007 | not read | 4.0e-8 (300/Tg)^0.43, Gudmundsson |
| I85 | O- + O+ + M -> O2 + M | 2.0e-25 | Eliasson et al. 1987 | not read | 1.0e-25 (300/Tg)^2.5, Beuthe and Chang 1997 |
| I86 | O- + O2+ -> O2 + O | 1.0e-7 | Hokazono and Fujimoto 1987 | not read | 2.6e-8 (300/Tg)^0.44, Gudmundsson |
| I87 | O- + O2+ -> 3O | 2.6e-8 | Gudmundsson and Thorsteinsson 2007 | not read | 4.2e-7 (300/Tg)^0.44, Gudmundsson |
| I88 | O- + O2+ + M -> O3 + M | 2.0e-25 | Eliasson et al. 1987 | not read | 1.0e-25 (300/Tg)^2.5, Gudmundsson |

Kozák and Bogaerts printed reaction I28 with CO2- as the anion, whereas Aerts et al. listed O2- + CO2+ for the same rate, and Koelman et al. confirmed that the printed CO2- was a typographical error for O2-. Koelman et al. also exchanged the values of I86 and I87 relative to Kozák and Bogaerts, which should be checked against Gudmundsson and Thorsteinsson (2007) before either value is adopted. The Aerts row numbers in the table were inferred from the order of a garbled text extraction, so the numbering, unlike the rate values, may be off by one.

None of the three sources listed a mutual neutralisation rate for O- or O3- with CO2+, for any anion with CO+, or for any anion with CO4+, although CO4+ was formed by reaction I1 of Kozák and Bogaerts. Still missing for Item 3 were these channels, a direct reading of Beuthe and Chang (1997) and Hokazono and Fujimoto (1987), and the UMIST RATE22 entries, which could be fetched once the udfa.ajmarkwick.net certificate problem is resolved or through a browser.
