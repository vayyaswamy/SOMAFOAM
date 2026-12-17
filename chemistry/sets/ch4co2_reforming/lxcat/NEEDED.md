# LXCat cross sections needed for the methane-reforming mechanism

No cross-section data were downloaded. The scripted request to nl.lxcat.net reached the process-selection step, but the download is released only after the LXCat terms of use have been accepted, and accepting them on the user's behalf was not permitted, so the files below must be downloaded manually from https://nl.lxcat.net/data/set_type.php after accepting the terms. The process labels listed here were copied from the LXCat selection page on 2026-12-02 and are the strings that appear in the `lxcat_process` column of `mechanism_core.csv` and `mechanism_full.csv`. The `lxcat_process` column must match the downloaded file exactly, so any difference in the downloaded labels should be corrected in `make_mechanism.py` and not in the CSV files.

Save each download under this folder with the suggested file name and keep the original LXCat header, which carries the reference and the date of retrieval.

| File name | Database | Target | Use |
|---|---|---|---|
| `CH4_SongBouwman.txt` | Community database, set Song-Bouwman | CH4 | EEDF and rates, core |
| `CO2_ISTLisbon.txt` | IST-Lisbon | CO2 | EEDF and rates, core |
| `O2_Phelps.txt` | Phelps | O2 | EEDF and rates, core |
| `CO_ISTLisbon.txt` | IST-Lisbon | CO | EEDF and rates, core |
| `H2_ISTLisbon.txt` | IST-Lisbon | H2 | EEDF and rates, core |
| `C2H6_Hayashi.txt` | Hayashi | C2H6 | rates, full set ionization and energy loss |
| `C2H4_Hayashi.txt` | Hayashi | C2H4 | rates, core ionization and energy loss |
| `C2H2_Hayashi.txt` | Hayashi | C2H2 | rates, core ionization and energy loss |
| `CHx_Morgan.txt` | Morgan | CH3, CH2, CH | rates only, full set ionization of radicals |

## Processes per set

**CH4, Community database, Song-Bouwman set.** References are Bouwman et al. 2021 PSST 30 075012, doi:10.1088/1361-6595/ac0b2b, and Song et al. 2015 JPCRD 44 023101, doi:10.1063/1.4918630. Select all processes, namely

- `E + CH4 -> CH3 H-, Attachment` and `E + CH4 -> H2 CH2-, Attachment`, both with threshold 5.808 eV
- `E + CH4 -> E + CH4, Elastic`
- `E + CH4 -> E + CH4(v2)` at 0.162 eV and `E + CH4 -> E + CH4(v1)` at 0.362 eV
- `E + CH4 -> E + CH3 H` at 7.5 eV, `E + CH4 -> E + CH2 H2` at 9.1 eV, `E + CH4 -> E + C H2 H2` at 15.5 eV and `E + CH4 -> E + CH H2 H` at 15.5 eV
- the ionizations to CH4+ at 12.63 eV, H CH3+ at 12.63 eV, H2 CH2+ at 16.2 eV, CH3 H+ at 21.1 eV, H2 H2 C+ at 22 eV, H H2 CH+ at 22.2 eV and CH2 H2+ at 22.3 eV

**CO2, IST-Lisbon set.** References are Grofulovic, Alves and Guerra 2016 J. Phys. D 49 395207 and Liu et al. 2025 PSST 34 035003. Select all processes, namely

- `E + CO2 -> CO(X) + O(-,X), Attachment` at 3.9 eV
- `E + CO2 -> E + CO2, Elastic`
- the vibrational processes v=010 at 0.083 eV with its superelastic partner, v=020, v=100, v=030+110, v=001, v=040+120+011, v=200, v=050+210+130+021+101, v=300, v=060+220+140 and v=0n0+n00
- `E + CO2 -> E + CO(X) + O(1D)` at 7 eV, `E + CO2 -> E + CO2(e1)` at 7 eV and `E + CO2 -> E + CO(a3P) + O(3P)` at 10.5 eV
- `E + CO2 -> E + E + CO2(+,X), Ionization` at 13.8 eV

**O2, Phelps set.** This is the same set as `air_Phelps.txt` of the air model and can be copied from there if that file is at hand. The rows use the ionization at 12.06 eV, the two-body attachment `O-+O`, the excitations O2(a1), O2(b1), O2(4.5eV), O2(6.0eV), O2(8.4eV) and O2(9.97eV), and the rotational and vibrational losses.

**CO, IST-Lisbon set.** The reference is Ogloblina et al. 2020 PSST 29 015002. Select the attachment to C + O- at 9.2 eV, the elastic process, the vibrational processes v0-1 to v0-10, the electronic states a3P, a'3Su+, A1P, b3Su+, B1Su+, C1Su+ and E1P, the dissociation to C(X) + O(3P) at 11.1 eV and the ionization at 14.01 eV.

**H2, IST-Lisbon set.** The reference is Baghel, Marques and Alves 2026 PSST 35 085023. Select the elastic process, v0-1 at 0.516 eV and the higher vibrational transitions, the b3Su state at 5.9 eV, the singlet and triplet states between 11.4 and 14.6 eV, the dissociative excitations to H(1s) plus H(2p), H(2s), H(n=3), H(n=4) and H(n=5), and the ionizations to H2+ at 15.4 eV and H + H+ at 18 eV.

**C2H6, C2H4 and C2H2, Hayashi sets.** Select all processes. Each set holds vibrational and electronic excitations without product labels and a total ionization, at 12.7, 10.507 and 11.43 eV respectively, and the C2H6 set also holds an attachment with a threshold of 7.44 eV, which is not used.

**CH3, CH2 and CH, Morgan sets.** Select the ionizations only, which are CH3+ at 10 eV and CH2+ at 15 eV from CH3, CH2+ at 11 eV and CH+ at 16 eV from CH2, and CH+ at 11 eV and C+ at 16 eV from CH. These targets are trace species and should not be added to the Boltzmann solution.

## Boltzmann solution

The EEDF should be computed for the CH4 and CO2 mixture at the reference composition with the CH4, CO2, O2, CO and H2 sets, with O2, CO and H2 added at their expected product fractions only if a two-term solution is repeated during the run. The Hayashi and Morgan sets are used only to evaluate rate coefficients from that EEDF.
