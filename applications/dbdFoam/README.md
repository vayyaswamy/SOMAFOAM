# dbdFoam

somaFoam with the additions used for the atmospheric-pressure dielectric barrier discharge (DBD) and ozone work.
Every addition is off unless its controlDict dictionary (or `0/<dielectric>/sigma`) is present, and with all of them
off dbdFoam gives the same fields and electrode currents as somaFoam.

| feature | switch | file |
|---|---|---|
| slow-species acceleration: long-lived neutrals extrapolated over many periods, fixed or steady mode | `slowJump { ... }` | `features/createSlowJump.H`, `features/slowJump.H` |
| residence time: loss of every neutral at the rate 1/tau, as in a flowing reactor | `residence { active yes; tau ...; }` | `features/createResidence.H`, `features/residence.H` |
| lumped gas temperature, cell-local, with a cooling time to the wall | `gasHeating { ... }` | `features/createGasHeating.H`, `features/gasHeating.H` |
| step windows: time-step limits over parts of the period | `stepWindows { ... }` | `features/createStepWindows.H`, `features/stepWindows.H` |
| cycle jump of the whole state between periodic cycles | `cycleJump { ... }` | `features/createCycleJump.H`, `features/cycleJump.H` |
| reaction-rate tally per period | `rateTally { ... }` | `features/createRateTally.H`, `features/rateTally.H` |
| lossy dielectric (conductivity of the barrier) | `0/<dielectric>/sigma` | `createDielectricFields.H`, `solvePoissonD.H`, `surfaceCharge.H`, `postStepTotalCurrent.H` |

The usage and the entries of each dictionary are described at the top of its `create*.H` file.
The volume-integrated plasma power (`plasmaPowerOutput yes;`) and photoionization
(`constant/photoionizationProperties`) are shared with somaFoam.
