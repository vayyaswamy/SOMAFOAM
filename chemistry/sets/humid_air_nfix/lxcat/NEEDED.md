# H2O electron cross sections that still have to be downloaded

The download of H2O cross sections from LXCat was attempted on 2026-12-03 and could not be scripted, because every page of www.lxcat.net, which redirects to nl.lxcat.net, including the download page data/download.php, is protected by a Cloudflare Turnstile challenge that requires an interactive browser. No cross-section values were written into this folder, and none were taken from third-party copies of the databases. The LoKI-B repository on GitHub, checked at the same time, ships N2, O2, Ar, He, H2, CO, CO2 and NH3 inputs but no H2O set.

## What to download by hand

The sets should be downloaded from https://www.lxcat.net by selecting Download, then "Cross sections", the database, and the target H2O, and saving the file in the LXCat text format that the model already reads for air_Phelps.txt. The files should be stored here as `H2O_Itikawa.txt`, `H2O_Triniti.txt` and `H2O_Hayashi.txt`, together with the full header comment and the date of download, so that the reference block in each file is preserved.

| Database | Use | Notes |
|---|---|---|
| Itikawa | primary set | Recommended data of Itikawa and Mason 2005, J. Phys. Chem. Ref. Data 34 1, doi:10.1063/1.1799251, which Van Gaens and Bogaerts 2013 and Liu et al. 2010 used for e + H2O. |
| Triniti | cross-check | Requested in the task; its content was not inspected this session. |
| Hayashi | cross-check | Requested in the task; its content was not inspected this session. |
| IST-Lisbon (H2O) | optional | Only if LXCat lists an H2O set for this database; not checked this session. |

## Processes that the mechanism expects

Rows H001 to H007 of `mechanism_humid_addon.csv` carry status L, which means that the products are defined but the rate must come from the Boltzmann solver with the downloaded cross sections. After the download, the `lxcat_process` column of these rows must be replaced by the exact process labels in the file, and the `energy_loss_eV` column by the thresholds in the file.

| Row | Process | Expected label type |
|---|---|---|
| H001 | e + H2O -> e + e + H2O+ | IONIZATION, total if available |
| H002 | e + H2O -> e + OH + H | EXCITATION or dissociation |
| H003 | e + H2O -> e + O + H + H | EXCITATION or dissociation, if present |
| H004 | e + H2O -> OH- + H | ATTACHMENT |
| H005 | e + H2O -> H- + OH, mapped to OH- + H | ATTACHMENT |
| H006 | e + H2O -> O- + H2 | ATTACHMENT |
| H007 | rotational and vibrational (010), (100+001) excitation | EXCITATION, energy loss only |

The elastic momentum-transfer cross section and the rotational excitation must both be included in the Boltzmann mixture, because the dipole-driven rotational cross section of H2O dominates momentum and energy loss below about 1 eV. If a set provides both partial ionization cross sections and a total, only the total should be attached to H001, so that ionization is not counted twice.

## Fallback

Until the files are available, `mechanism_humid_addon_eH2O_fallback.csv` holds the five analytic fits of Sakiyama et al. 2012, J. Phys. D 45 425201, Table 2, rows R14, R19 and R70 to R72, which were computed with BOLSIG+ for 79/20/1 N2/O2/H2O at 300 K. These fits should replace rows H001, H002, H004, H005 and H006 only, and they do not supply the energy loss of rotational and vibrational excitation.
