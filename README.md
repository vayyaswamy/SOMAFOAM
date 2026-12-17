# SOMAFOAM

This software consists of FOAM based FV method and other utilities designed and implemented for modular, multiphysics plasma fluid simulation.

The foam-extend snapshot used in this project corresponds to following,
```
commit efcc2b1b7df8543c7873f89a6f50c30e047b1b11
Date:   Thu Apr 12 14:05:28 2018 +0100
```
There were certain changes made to the foam-extend base depending on our needs.
The code compiles on newer gcc versions (including 10.2.1)

## Building and running

The repository contains sources only; libraries and applications are built on
each machine. Requirements: gcc/g++, make, flex, Python 3 and OpenMPI with its
development headers.

```
git clone https://github.com/vayyaswamy/SOMAFOAM
cd SOMAFOAM
scripts/somafoam build                   # build everything (log in logs/)
scripts/somafoam test                    # run the test cases, PASS/FAIL for each
scripts/somafoam list                    # list the examples
scripts/somafoam run zeroD/ArgonGlobal   # copy an example to ./runs and run it
scripts/somafoam submit run plasma/2DAdaptiveMeshArgon --np 8   # same, as a SLURM job
```

## Setting up a case: one file

A case is described by one file, `case.yaml`, and `somafoam` writes everything else: the meshes of
all regions, the chemistry, every dictionary and the initial and boundary conditions.

```
scripts/somafoam new dbd mycase          # or ccp, icp: a commented case.yaml to start from
scripts/somafoam run mycase/case.yaml    # writes the case, meshes it and runs it
scripts/somafoam submit run mycase/case.yaml --time 1-00:00:00 --cpus 8    # the same as a SLURM job
```

A one-dimensional air DBD, complete:

```yaml
geometry:
  type: 1D
  cell: 1um
  wall: {first: 0.25um, growth: 1.1}
  layers:
    - {name: quartz, material: dielectric, epsr: 3.8, thickness: 3mm, cells: 60}
    - {name: gap, material: plasma, thickness: 300um}
  ends: [electrode, ground]
gas: {chemistry: air_ozone_nox, pressure: 1atm, temperature: 300K}
patches:
  electrode: {drive: {waveform: sine, amplitude: 8.45kV, frequency: 30kHz}}
  ground: {role: ground}
run: {end: 2000 cycles, write: 50 cycles}
features:
  replay: {startCycles: 3, stride: 1}
```

The geometry is drawn from rectangles with materials (plasma, dielectric, metal, and for an ICP the
space of the inductive field), in 1D, 2D or axisymmetric r-z; the builder makes conforming block
meshes for every region. A mesh of your own (polyMesh, blockMeshDict or gmsh) can be given instead.
Drives are voltage waveforms, a set power with PI control, or a source behind an external circuit;
an ICP coil is given by its turns. Every entry is described in
[`scripts/somacase/README.md`](scripts/somacase/README.md), and any dictionary entry that has no
name in the file is set in its `foam` section. The examples in `examples/ccp`, `examples/dbd` and
`examples/icp` are case files.

`scripts/somafoam` loads the environment itself. To use the applications
directly, `source etc/bashrc` first. The **[user guide](doc/USER_GUIDE.md)**
explains building, running, testing, clusters and post-processing; the
reference manual [`doc/manual/somafoam_manual.pdf`](doc/manual/somafoam_manual.pdf)
describes the equations, schemes and dictionary entries.

## Plasma chemistry database

Every plasma chemistry is kept once, as data, in [`chemistry/sets`](chemistry/README.md), and
`scripts/plasmachem` writes it into a case, either for SOMAFOAM (somaFoam) or for the
OpenFOAM-10 plasma solvers (plasmaFoam_HB_log). Thirteen sets are included: dry air with O3/NOx,
reduced air, O2/N2 ozonizer, humid air with HNOx, CO2 splitting with and without vibrational
kinetics, CO2 at Martian pressure, N2/H2 ammonia, CH4/CO2 reforming, two argon sets, Ar/O2,
helium and CF4/O2.

```
cd scripts
python3 -m plasmachem list                                    # sets, variants and status
python3 -m plasmachem info co2_splitting --variant vib        # species and reactions of a set
python3 -m plasmachem somafoam ../runs/myCase air_ozone_nox --p 1atm --Tg 300
python3 -m plasmachem of10 ../runs/myHBCase co2_splitting --variant novib --p 100Torr
python3 -m plasmachem tables o2n2_ozone --gas O2=0.9,N2=0.1   # Boltzmann tables from LXCat files
python3 -m plasmachem check                                   # charge and element balance of every set
```

The pressure, gas temperature and composition are given when the chemistry is written into a
case; the sets themselves hold rates in SI units at reference conditions (see "Pressure, gas
temperature and composition" in [`chemistry/README.md`](chemistry/README.md)). LXCat cross
sections may not be redistributed and are not in the repository: each set lists what it needs in
`lxcat/NEEDED.md` and the checksums in `lxcat/SHA256SUMS`.

## Features

Options are set in the case dictionaries; the examples show them in use.

| Feature | Where |
|---|---|
| Plasma with dielectric regions: `somaFoam` (coupled) or `plasmaMultiRegionFoam` (iterated) | `examples/dbd/argonTwoBarriers`, `examples/dbd/water1GHz` |
| Scharfetter-Gummel fluxes: `fluxScheme scharfetterGummel;` in `constant/plasmaProperties` | `examples/ccp/argon1Torr` |
| Inner iterations, limits on the variables, acceleration of slow species: `innerIterations`, `limits`, `slowSpeciesAcceleration` in `constant/plasmaProperties` | `examples/dbd/water1GHz` (inner iterations, limits) |
| Adaptive mesh refinement (1D, 2D, 3D): `constant/dynamicMeshDict`; `rebalancePar` for parallel runs | `examples/plasma/2DAdaptiveMeshArgon` |
| Initial fields from formulas of x, y, z or as Gaussians: `setExpressionFields` | `examples/plasma/2DAdaptiveMeshArgon/system/setExpressionFieldsDict` |
| Stop at a steady or periodic state when window-averaged fields stop changing: `convergenceStop` in `system/controlDict` (fields, window, tolerance, nWindows, startTime) | `applications/somaFoam/convergenceStop.H` |
| Electrode voltage and current: `electrodeVoltageCurrent` function object | `system/controlDict` of the examples |
| DBD additions, each off unless switched on: phase-resolved replay of the neutrals, slow-species jumps, cycle jumps, residence time, gas heating, step windows, rate tally, Henry exchange with a liquid, lossy dielectrics (formerly the separate solver dbdFoam; `dbdFoam` is now a link to `somaFoam`) | [`applications/somaFoam/FEATURES.md`](applications/somaFoam/FEATURES.md), `features:` of a case file |
| Inductively coupled plasma: azimuthal vector potential on an `em` region, coil current scaled to a set power | `examples/icp/planarCoilArgon`, `examples/verification/icpSkinEffect` |
| RF electrode at a given mean power (constant or a profile in time) with a blocking capacitor and sine, multi-harmonic or tabulated voltage waveforms: `rfPowerElectrode` condition for `Phi` | `doc/manual` |
| Electron transport and rate tables from cross sections (LXCat format), two-term or Monte Carlo: `electronBoltzmann`; run by `somaFoam` at start-up with `electronBoltzmann yes;` in `constant/plasmaProperties` | step-by-step guide: [`applications/preProcessing/electronBoltzmann/README.md`](applications/preProcessing/electronBoltzmann/README.md); case `examples/electronBoltzmann/Argon` |
| Ion energy and angular distributions at the walls from the fields of a run (Monte Carlo ion tracking): `ionTracker` | `examples/plasma/HeliumIonDistribution`, `doc/manual/ion_distribution_workflow.pdf` |
| Gas flow driven by the plasma, with the equations of `rhoSimpleFoam` (steady, at the start) or `rhoPimpleFoam` (transient) and the compressible turbulence models; species carried by the gas: `constant/flowProperties` | `examples/flow` (verification cases with analytic solutions and the known limitations), `applications/somaFoam/flow/createFlowFields.H` |
| Zero-dimensional (global) model on one cell driven by a prescribed E/N(t) or Te(t): `plasmaModel zeroD<constGasThermoPhysics>;` with `zeroDDrive`, `plasmaChemistryModel temporal;` and `poissonEquationSolver none;` | `examples/zeroD/ArgonGlobal` |
| Plasma chemistry evaluated field by field (faster; same reactions file): `psiChemistryModel plasmaFieldChemistryModel<constGasThermoPhysics>;` in `constant/chemistryProperties` | `src/thermophysicalModels/chemistryModel/chemistryModel/plasmaFieldChemistryModel` |
| Electron energy as the energy density 3/2 n_e kB Te with the energy flux in drift-diffusion form (Hagelaar), conservative by construction: `electron eEnergyDensity;` in `energyModel` of `constant/plasmaProperties` (default `efullImplicit`, Te) | `src/plasmaCookBook/plasmaEnergyModels/eTemperature/eEnergyDensity` |
| Drift fluxes through the faces from the potential difference across each face, `driftFlux face;` in `constant/plasmaProperties` (default `cell`, interpolated drift velocity) | `src/plasmaCookBook/multiSpeciesPlasmaModels/multiSpeciesPlasmaModel/multiSpeciesPlasmaModelNumerics.C` |
| Electron wall conditions (`driftDiffusionElectronDensity`, `electronTemperature`): thermal speed of the wall flux from the wall-cell temperature, `thermalSpeed cell;` (default `wall`), and ion flux of secondary emission computed at the wall from the ion densities, `emissionIonFlux wall; emissionIons (Arp1);` (default `field`) | `src/plasmaCookBook/plasmaBoundaryConditions/plasmaWallFluxes.H` |
| Interpolation of tabulated rates: `rateInterpolation logarithmic;` (default, ln k linear in Te) or `linear` (k linear in Te) in `constant/chemistryProperties` | `src/thermophysicalModels/specie/reaction/reactionRate/TabularReactionRate` |
| Faster time steps: reaction rates of the species equations `speciesChemistry perSpecies;` (default), `perPass` or `perStep` (rates of the start of the step), and `electronTemperature 1;` (one pass), in `innerIterations` of `constant/plasmaProperties`. With `perStep`, one pass, `Gauss linear` convection and `runTimeModifiable no;`, a 1D argon CCP takes as long per step as a single-pass time-marching solver | `src/plasmaCookBook/multiSpeciesPlasmaModels/multiSpeciesPlasmaModel/multiSpeciesPlasmaModelNumerics.C` |
| Non-orthogonal correctors for the potential, species and electron energy equations, `nonOrthogonalCorrectors 2;` in `innerIterations` of `constant/plasmaProperties` (default 0) | `src/plasmaCookBook/multiSpeciesPlasmaModels/multiSpeciesPlasmaModel/multiSpeciesPlasmaModelNumerics.C` |
| Terms of the electron energy equation (storage, heating, chemistry, convection, conduction, residual) in W/m3 at the write times, `writeEnergyBudget yes;` in `system/controlDict` (efullImplicit) | `src/plasmaCookBook/plasmaEnergyModels/eTemperature/efullImplicit/efullImplicit.C` |
| Plasma chemistry database and writers for SOMAFOAM and OpenFOAM-10 cases | `chemistry/README.md`, `scripts/plasmachem` |
| Python plotting scripts | `postprocessing/README.md` |

Contributors:
1) Venkattraman Ayyaswamy (https://me.ucmerced.edu/content/venkattraman-venkatt-ayyaswamy)
2) Abhishek Kumar Verma 
3) Saurav Gautam (https://me.ucmerced.edu/content/saurav-gautam)
4) Jose Alfredo Millan Higuera (https://www.linkedin.com/in/jmillanhiguera/)

For research conducted using SOMAFOAM please cite this paper: https://doi.org/10.1016/j.cpc.2021.107855

Paper that compares SOMAFOAM results with experiment: 
https://doi.org/10.1063/5.0041386
