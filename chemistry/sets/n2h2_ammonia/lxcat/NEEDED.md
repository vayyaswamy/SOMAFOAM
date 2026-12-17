# LXCat cross sections still needed

The download could not be scripted. On 2026-12-03 the LXCat site (www.lxcat.net, which redirects to the
nl.lxcat.net mirror) served its "Browse and download" wizard with a Cloudflare Turnstile challenge loaded
on every page, and a scripted POST of step 1 of the wizard returned the same page without advancing.
No cross-section data were fabricated, and every mechanism row that depends on a missing set carries
status L and no rate number.

## Already present in this folder

| File | Content | Origin |
|---|---|---|
| N2_Phelps.txt | Lines 1-1002 plus the closing line of the model file air_Phelps.txt, i.e. the LXCat header and all 26 e/N2 Phelps processes | Local copy of /home/venkattraman/Documents/Publications/2026/OES/somafoam_airDBD_1D/template/constant/crossSections/air_Phelps.txt (md5 1b827362c3f5511bd4bfa811cd52dcf0), retrieved from LXCat on 22 Oct 2026 |

The N2 rows of mechanism_core.csv and mechanism_full.csv use the exact process labels of this file.

## To download by hand (browser, Browse and download wizard)

Save each file in this folder with the name given, keep the LXCat header, and then replace the
"PENDING: ..." text in the lxcat_process column of the rows listed with the exact PROCESS labels of
the downloaded file. Combine with N2_Phelps.txt into one file for the Boltzmann solver, as the air
model does with air_Phelps.txt.

### 1. H2, required for both the core and the full set

* Database: Phelps database, species e / H2 (first choice, consistent with the N2 set). Acceptable
  alternative: IST-Lisbon database, e / H2, which van 't Veer et al. 2020 used (their refs [64],
  processes G1, G7, G19).
* Save as: H2_Phelps.txt (or H2_IST-Lisbon.txt).
* Processes needed (all of those in the set, so that the electron energy balance is complete):
  1. elastic or effective momentum transfer;
  2. rotational excitations (energy loss only);
  3. vibrational excitations v = 0 -> 1, 2, 3 (energy loss only, H2(v) is not solved);
  4. b3Sigma_u+ excitation -> mechanism rows "electron + H2 -> electron + H + H" (dissociative);
  5. a3Sigma_g+ and c3Pi_u excitations, if listed separately -> second "electron + H2 -> electron + H + H" row;
  6. singlet excitations B1Sigma_u+, C1Pi_u and any higher or summed singlet levels -> energy loss only;
  7. total ionization -> "electron + H2 -> electron + electron + H2p";
  8. dissociative attachment -> "electron + H2 -> H + Hm" (full set only).
* Rows affected: core R017-R021; full R017-R021 and R023.
* Reference evaluation for checking the downloaded data: Yoon J-S et al. 2008 J. Phys. Chem. Ref. Data 37 913,
  doi:10.1063/1.2838023 (cited by van 't Veer et al. for G15 and G19; not read this session because the
  publisher returned HTTP 403).

### 2. NH3, required for the NH3 ionization row of the core set and for the full set

* Database: Hayashi database, species e / NH3 (the data source used by Jimenez-Redondo et al. 2020,
  their ref. [83], for e26, e27 and e43-e48).
* Save as: NH3_Hayashi.txt.
* Processes needed:
  1. ionization to NH3+ -> core and full row R022 "electron + NH3 -> electron + electron + NH3p";
  2. dissociative ionization to NH2+ + H -> full row R024;
  3. dissociative attachment to H- + NH2 -> full row R025;
  4. neutral dissociation to NH2 + H and NH + H2, if present -> may replace the Carrasco analytic rows
     (core R023, R024; full R027, R028), which must then be deleted to avoid double counting.
* Use these cross sections only to compute rates from the EEDF. NH3 stays a minor species and should not
  be added to the EEDF itself, in the same way as O3 in the air model.
* Partial ionization cross sections of Rejoub R, Lindsay B G and Stebbings R F 2001 J. Chem. Phys. 115 5053
  are the alternative quoted by Jimenez-Redondo et al. for the NH3 ionization branches.

### 3. N atom, full set only

* Database: IST-Lisbon database, species e / N (van 't Veer et al. 2020, process G9).
* Process: ionization N -> N+ -> full row R026.
* Save as: N_IST-Lisbon.txt.

### Optional

* IST-Lisbon e / N2, if the N2 dissociation cross section of the IST-Lisbon set is preferred to the
  Phelps singlet sum used here (van 't Veer et al. 2020, G20). Not needed to run the mechanism.
