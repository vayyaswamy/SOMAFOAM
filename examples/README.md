# Examples

Every example is a complete case. Examples with an `Allrun` script are also tests: `Allrun`
makes the mesh, runs the solver, and compares the result with its reference, printing the
error and PASS or FAIL. Run all of them, or a subset, with

    source etc/bashrc
    python3 test/runExamples.py            # all examples with an Allrun
    python3 test/runExamples.py flow icp   # paths containing flow or icp
    python3 test/runExamples.py --short    # short versions for quick checks

`--short` sets `SOMAFOAM_TEST_SHORT=1`, which an `Allrun` may use to run fewer steps.

## Layout of a test case

| File | Content |
|---|---|
| `Allrun` | mesh, run, post-processing, comparison |
| `verify.py` or `compare.py` | error against the reference, last line PASS or FAIL |
| `reference/` | analytic solution, benchmark data, or digitized published data with its source |
| `README.md` | what the case tests, the reference, and the paper section and figure |

## Cases of the SOMAFOAM 2.0 paper

Release tag `v2.0.0`. Entries marked *planned* are being added for the release.

| Paper case | Directory | Reference |
|---|---|---|
| Manufactured solution, order of accuracy | `verification/manufacturedSolution2D` | manufactured solution; second order on a uniform mesh, first order on a distorted one |
| Adaptive refinement following a moving pulse | `verification/adaptiveFront1D` | Gaussian solution; 630 adaptive cells nearly as accurate as 1000 uniform |
| Electron energy relaxation and energy budget | `verification/electronEnergyRelaxation0D` | exact relaxation; 1.6e-3 of the rise, first order in the step, budget to 1e-13 |
| Electron avalanche in a uniform field | `verification/townsendAvalanche1D` | Gaussian solution; growth and drift to 2e-4, numerical diffusion v^2 dt/2 |
| Coaxial capacitor with a dielectric layer, curved interface | `verification/coaxialDielectric2D` | logarithmic solution; second order, 2.9e-4 of the voltage |
| Ambipolar decay of an afterglow | `verification/ambipolarDecay1D` | ambipolar diffusion; error falls with the Debye length and the cell size, 1.1 % on the finest run |
| External circuit, RC charging of an empty gap | `verification/externalCircuitRC` | backward Euler and exact RC solutions; 2e-5 of the source |
| Gas flow: advection-diffusion, channel start-up, transient Poiseuille profile | `flow/advectionDiffusion`, `flow/channelStartup`, `flow/channelStartupProfile` | analytic |
| Flowing afterglow | `flow/flowingAfterglow` (planned) | eigenfunction series |
| Inductive field in a uniform plasma | `verification/icpSkinEffect` | Bessel solution; second order, power to 3e-5 on a 0.25 degree wedge |
| Serial and parallel adaptive runs | `plasma/2DAdaptiveMeshArgon` | serial run; round-off on a fixed mesh, 1e-4 in current with refinement |
| Argon global model, steady and pulsed | `zeroD/ArgonGlobal`, `zeroD/ArgonPulsed` (planned) | published global models |
| CF4/O2 chemistry | `zeroD/CF4O2` | Cantera |
| Electron transport tables | `verification/boltzmannModelGas` | exact Davydov and Maxwellian distributions of model gases; order 1.5, 5e-4 on 800 cells |
| Low-pressure CCP benchmark | `plasma/TurnerBenchmark` (planned) | Turner et al. 2013 |
| Positive streamer in air | `streamer/BagheriCase1` to `Case3` (planned) | Bagheri et al. 2018 |
| Helium DBD and period multiplication | `dielectricCases/sinusoidal-helium`, `plasmaDielectric/heliumPeriodMultiplication` (planned) | published fluid results |
| Ion distributions | `plasma/HeliumIonDistribution` | WarpX PIC |
| Planar-coil argon ICP | `icp/GodyakPlanarCoil` (planned) | Godyak et al. 2002 |
| GEC ICP reference cell | `icp/GECICPCell` (planned) | Miller et al. 1995 |
| Surface DBD actuator | `flow/surfaceDBDActuator` (planned) | published power, force, and velocity |
| Positive streamer against experiment | `streamer/airExperiment` (planned) | published measurements |

## Case files

The examples in `ccp/`, `dbd/`, `icp/`, the new `zeroD/` cases and `benchmarks/lietzKushner2016Gas` are written as one case file each, `case.yaml`
(see [`scripts/somacase/README.md`](../scripts/somacase/README.md)); `somafoam run <dir>/case.yaml`
writes the case and runs it. They are also regression tests: their `Allrun` writes the case in
`runs/r`, runs the first steps and compares the potential, the electron density and Te with
`reference/fields.json` to a relative 1e-6 (`test/regression.py`); `./Allrun store` writes new
references after an intended change of the results.

| Example | Case | Notes |
|---|---|---|
| `ccp/argon1Torr` | 1D argon CCP, 1 Torr, 40 MHz, Scharfetter-Gummel fluxes | the former `plasma/1TorrArgonPlasma/scharfetterGummel` |
| `ccp/argon100Torr` | 1D argon CCP, 100 Torr, 40 MHz with bias, default fluxes | the former `plasma/100TorrArgonPlasma` |
| `ccp/externalCircuitDC` | DC glow behind a 200 kOhm resistor, electron transport from E/N tables | the former `plasma/ExternalCircuitDC` |
| `ccp/curvedElectrode2D` | 2D argon CCP with a needle electrode, gmsh mesh (316k cells) | the former `plasma/2DCurvedElectrodeReactor`; a gmsh mesh given by the user, its symmetry patch now typed `symmetryPlane` |
| `dbd/argonTwoBarriers` | 1D argon DBD between two dielectric layers, 76 Torr | replaces `plasmaDielectric/ArgonDBD` (its own chemistry is in the database as `argon_dbd`); written with the standard low-pressure numerics, so it has a new reference |
| `dbd/water1GHz` | air DBD over water, 1 GHz, PI power control, uptake at the water, replay | the dbdkit preset `water_1GHz`, with no secondary emission from the water |
| `dbd/ozoneQuartz30kHz` | quartz-barrier air DBD for ozone, 30 kHz, replay | the dbdkit preset `ozone_quartz_kHz` |
| `dbd/waterQuartzDeionized` | air DBD over 1 mm of deionized water (1e-4 S/m) on a 100 um quartz plate, 0.5 mm gap, 4 kV at 25 kHz, uptake at the water, replay | new; the quartz and the water are one dielectric region with epsilon and sigma per cell |
| `dbd/waterQuartzTap` | the same with tap water (1e-2 S/m) | new |
| `dbd/regimeMultiPulse`, `dbd/regimeSinglePulse`, `dbd/regimeRFGlow` | discharge regime in 1D: 150 um air gap, reduced air chemistry, a 1.5 mm quartz barrier at 10 kHz, a 150 um barrier at 10 kHz and at 2 MHz, gas-voltage amplitude 1.5 times breakdown | new starting cases of the 1D regime map; `dbd/pulses.py <run>` counts the pulses per half cycle and gives the half period over the ion transit time and the space-charge over the breakdown field |
| `zeroD/oxygenOzonizer` | pure O2, 10 ns pulses of 100 J/m3 at 1 kHz, ozonizer chemistry | new; `zeroD/yield.py <run> O3` gives density, G value and g/kWh against specific energy |
| `zeroD/co2Splitting` | pure CO2, the same pulses, CO2 chemistry without vibrational kinetics | new; for low conversion, since CO2 is held fixed |
| `benchmarks/lietzKushner2016Gas` | gas phase of the Lietz and Kushner (2016) base case: humid air, 10 ns pulses at 500 Hz, 5000 pulses | new; `compare.py <run>` against the O3, NO2 and HNO2 densities stated in the paper; a comparison, since their mechanism and pulse energy are not published |
| `zeroD/airPulsesNOx` | dry air in a closed volume, 10 ns triangular pulses of 100 J/m3 at 1 kHz, O3/NOx chemistry | new; the regression compares the electron density, Te, O3, NO and NO2 after 5 pulses |
| `icp/planarCoilArgon` | axisymmetric argon ICP, planar coil above a quartz window, 30 W | replaces `icp/planarCoilArgon/makeCase.py` (its Maxwellian rate option is not carried over) |

The case writer was checked against the cases it replaces, first dictionary by dictionary and then
by running both on Pinnacles with the merged somaFoam. With the inputs of the originals (set
through `foam` overrides), the one-dimensional argon cases gave the same fields to 6e-8 to 2e-7 and
passed their stored references; the dictionaries differ only in the names of the rate-table files,
the precision of a few printed numbers, unused entries (`work_function` without field emission)
and the decomposition. For the air DBD presets of dbdkit the further differences are the
energy-loss rows R024 to R026 of the air chemistry, which the database takes as stated. The
shipped case files leave out those overrides, because the originals had inconsistent inputs
(a 100 Torr pressure field with a 1 Torr argon density, a 100 Torr metastable diffusion
coefficient at 1 Torr), so every reference was written again from the case file.

The remaining feature examples (`plasma/2DAdaptiveMeshArgon`, `plasma/HeliumIonDistribution`,
`dielectricCases/sinusoidal-helium`) are complete case directories that run as before with
`somafoam run`.
