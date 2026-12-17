# Cross sections still to be downloaded from LXCat

The LXCat site (www.lxcat.net, served from nl.lxcat.net) was probed on 2026-12-03, and its data and download pages were protected by a Cloudflare Turnstile challenge, so no file could be fetched by script and nothing was downloaded from the site in this session. No cross-section data were written or edited by hand, and the files already present in this folder were copied unchanged from the two sources listed below, with their SHA-256 sums recorded in `SHA256SUMS`.

## Files already present

| File | Database and retrieval date printed in the file header | Copied from |
|---|---|---|
| air_Phelps.txt | Phelps database, N2 and O2, retrieved 22 Oct 2026 | the user's own LXCat download in OES/somafoam_airDBD_1D/template/constant/crossSections/ |
| IST-Lisbon_O2.txt | IST-Lisbon database, O2 complete set, retrieved 26 Oct 2022 | LoKI-B/LoKI-GM repository, Code/Input/Oxygen/O2_LXCat.txt, commit b93c971 |
| IST-Lisbon_N2.txt | IST-Lisbon database, N2 complete set, retrieved 23 Sep 2022 | LoKI-B repository, Code/Input/Nitrogen/N2_LXCat.txt |
| IST-Lisbon_O2_extra.txt | IST-Lisbon O2(a) and O2(b) processes and O2 dissociative ionization, not part of the complete set | LoKI-B repository, Code/Input/Oxygen/O2_LXCat_extra.txt |
| IST-Lisbon_O3_extra.txt | IST-Lisbon e + O3(X) -> e + O2(X) + O(3P), Gousset et al. 1991 | LoKI-B repository, Code/Input/Oxygen/O3_LXCat_extra.txt |
| IST-Lisbon_O.txt | IST-Lisbon atomic O set | LoKI-B repository, Code/Input/Oxygen/O_LXCat.txt |

`mechanism.csv` names its electron-table processes with the Phelps labels of `air_Phelps.txt`, which covers N2 and O2 in one file and therefore any O2/N2 ratio, and with the IST-Lisbon labels for the O3, O2(a) and O2(b) targets.

## Files to download by hand

Download each item from https://nl.lxcat.net/data/set_type.php, choosing "Cross sections", the database, the target and "electron" as projectile, and then export in the default LXCat text format. Record the download date that LXCat prints in the file header.

| Priority | Database | Target species | Processes to select | Purpose |
|---|---|---|---|---|
| 1 | IST-Lisbon, current version | O2 | all processes of the complete set, including O2(v=0-1)...(v=0-4), O2(a1Dg), O2(b1Sg+), O2(A3Su+,C3Du,c1Su-), O(3P)+O(3P), O(3P)+O(1D), O2(9.97eV), O2(14.7eV), O2+ and O- + O | refresh of the 2022 copy and check that the process labels are unchanged |
| 1 | IST-Lisbon, current version | N2 | complete set | refresh of the 2022 copy for O2/N2 mixtures |
| 2 | Itikawa | O2 | all processes offered, in particular total and partial ionization, total neutral dissociation, O2(a), O2(b) and vibrational excitation | cross-check of dissociation and ionization, from Itikawa 2009 J. Phys. Chem. Ref. Data 38 1, doi:10.1063/1.3025886 |
| 2 | Itikawa | N2 | all processes offered | consistent N2 partner for the Itikawa O2 set |
| 3 | Biagi (Magboltz) | O2 | complete set, noting the version printed in the header, for example v8.9 or later | sensitivity test of attachment and dissociation at 100-200 Td |
| 3 | Biagi (Magboltz) | N2 | complete set | partner set for the Biagi O2 test |
| 3 | Phelps, current version | O3 if offered, otherwise none | e + O3 dissociation and attachment | no measured O3 dissociation cross section is known (Eliasson et al. 1987), so any O3 set found should be compared with IST-Lisbon_O3_extra.txt |

The Itikawa O2 set gives a total dissociation cross section without a complete split into O(3P)+O(3P) and O(3P)+O(1D), so if it is used, the product mapping of the 6.0 and 8.4 eV Phelps channels in `mechanism.csv` has to be kept and only the magnitudes compared.
