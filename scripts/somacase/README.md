# somacase: a whole SOMAFOAM case from one file

A case is described by one file, `case.yaml`. The command

    somafoam new dbd mycase            # or ccp, icp: a commented case.yaml to start from
    somafoam setup mycase/case.yaml    # writes the case next to case.yaml
    somafoam run mycase/case.yaml      # sets up (if needed), meshes and runs; --np N for parallel
    somafoam submit run mycase/case.yaml --time 1-00:00:00     # the same as a SLURM job

writes every file of the case: the region meshes (from the geometry section, or the meshes you give),
the chemistry (from the database in `chemistry/sets`, through `scripts/plasmachem`), all
dictionaries of `system/` and `constant/`, and the initial and boundary conditions in `0/`. The
generated files are not edited by hand; change `case.yaml` and set the case up again. Anything the
sections below do not name is set in the `foam` section.

Quantities take units: `150um`, `1.5mm`, `13.56MHz`, `3.3kV`, `30W`, `1.5kW/m2` (per electrode area
of a 1D column), `100mTorr`, `1atm`, `300K`, `2eV`, `200kOhm`, `1nF`. A bare number is SI. Times in
`run` may also be given in drive periods, `20 cycles`.

## profile

`dbd` (default above 10 kPa) or `lowPressure`. A profile holds the numerics and solver settings of a
case type: `dbd` comes from the production air DBD cases (adaptive step with a current-based limit,
converged outer iterations, photoionization), `lowPressure` from the argon CCP examples. The files
are in `profiles/<name>/`.

## geometry

The reactor as rectangles with materials, or as a stack of layers in 1D. The builder cuts the domain
at every shape edge, so that the meshes of the regions conform, grades the plasma cells toward every
wall, and writes one block mesh per region and an `Allmesh` script.

    geometry:
      type: axisymmetric          # 1D | planar | axisymmetric (r-z wedge, axis at r = 0)
      cell: 1mm                   # largest cell
      wall: {first: 50um, growth: 1.2}
      shapes:                     # painted in order
        - {name: chamber, material: plasma, rect: [0, 8cm, 0, 4.5cm]}
        - {name: electrode, material: metal, rect: [0, 5cm, 0, 1cm]}
        - {name: ring, material: dielectric, epsr: 3.8, sigma: 0, rect: [5cm, 6cm, 0, 1cm]}
        - {name: air, material: em, rect: [...]}     # ICP only: space seen by the inductive field
      boundaries: {default: walls, top: lid}        # names of the domain edges (left right bottom top)
      labels: [{name: coil, shape: window, box: [r0, r1, z0, z1]}]   # name a part of a boundary
      wedge: 5                    # degrees (axisymmetric)
      depth: 1mm                  # thickness in the empty direction (1D, planar)
      grid: {r: [{to: 1.5cm, cells: 5}, {to: 10cm, cells: 14, grading: 0.02}], z: [...]}   # explicit grid lines

Materials: `plasma` (the discharge, one region however many shapes), `dielectric` (each shape its
own region `dielectric_N`, with `epsr` and optionally `sigma` [S/m] for a lossy barrier), `metal` (not
meshed; its faces are a patch named after the shape), `em` (ICP only). A shape may set `cell` or
`cells` (a fixed count across it). Patch names: a metal face takes the metal's name, a domain edge
the name under `boundaries`, a plasma-dielectric interface is addressed by the dielectric's name.

1D: `layers` from the bottom up, each `{name, material, thickness, cells or cell, epsr, sigma}`,
and `ends: [bottom, top]` for the names of the two ends. y = 0 is the bottom of the first plasma
layer.

## mesh (instead of geometry)

    mesh:
      plasma: mesh/gap            # a polyMesh folder, a blockMeshDict, or a gmsh .msh / .msh.gz
      dielectrics:
        water: {mesh: mesh/water, epsr: 80, sigma: 1e-4, interface: [waterTop, plasmaSide]}
      em: mesh/em                 # ICP
      patchTypes: {otherfaces: empty, symmetry: symmetryPlane}
      firstCell: 0.25um           # for the uptake boundary condition

`interface` names the two patches that meet (plasma side, dielectric side); they are renamed to the
SOMAFOAM convention after the conversion (`fixMesh.py`, called by `Allmesh`).

## gas

    gas:
      chemistry: air_ozone_nox    # python3 -m plasmachem list
      variant: default            # a variant of the set
      options: []                 # optional reaction groups of the set
      pressure: 1atm
      temperature: 300K
      composition: {N2: 0.79, O2: 0.21}
      initial: {electron: 1e10, default: 1e4, O3: 1e18}    # [1/m3]; default applies to every other solved species
      electronTemperature: 1eV    # initial Te

How the pressure and temperature enter the chemistry is described in `chemistry/README.md`.

## patches

Each patch of the mesh by name (an interface by the dielectric's name):

    patches:
      electrode:
        role: electrode           # electrode | ground | wall | symmetry | insulator | open (default ground,
                                  # electrode if a drive is given, insulator toward the em space)
        drive: {waveform: sine, amplitude: 3.3kV, frequency: 25kHz, bias: 0V}
        emission: {seec: 0.05, ionSeec: 0.05, workFunction: 4.6, fieldEmission: false, fieldEnhancement: 1, Tse: 1000}
        ionWall: zeroGradient     # positive ions leave freely instead of the drift-diffusion wall condition
        uptake: default           # neutral uptake at a liquid surface: default (NO2 NO3 N2O5 O3), a list, or {NO2: 0.02}
        bc: {Arm: {type: fixedValue, value: uniform 1e6}}    # any field's condition on this patch, written as is

Drives: `waveform` sine, cosine, dc, chirp (with `frequencyTable`, `envelopeTable`) or table (with
`voltageTable` or `voltageTableFile`); `power: 30W` (or `W/m2` in 1D) with `frequency` and a start
`amplitude` gives the PI power controller (`rfPowerElectrode`; `controller`, `blockingCapacitor`,
`plantMemory`, `sensitivity`, `pole`, `forgetting`, `maxChange` are optional); `circuit: {R: 200kOhm,
C: 1nF, gapCapacitance: ...}` puts the source behind an external circuit. Any other key is written
into the boundary condition as it is.

Defaults by profile: `dbd` gives metal walls seec 0.05 and dielectrics 0.02; `lowPressure` 0.05 for
both. A water surface should get `emission: {seec: 0}`.

## icp

    icp:
      frequency: 13.56MHz
      power: 30W
      coil:
        planar: {z: 11.85cm, r: [2cm, 3.5cm, 5cm]}
        # helical: {r: 6cm, z0: 3cm, pitch: 1.5cm, turns: 4}
        # turns: [[r, z], ...]
        width: 4mm                # square conductors
      updateInterval: 20          # steps between field solves (adaptive, see updateTolerance)
      updateTolerance: 0.01
      powerRampTime: 5us
      powerRelaxation: 0.5

Needs an axisymmetric geometry with an `em` shape (or `mesh: em`). The coil current is scaled to
the set power; the coil is not meshed (its current is spread over the em cells by exact overlap).

## run

    run: {end: 20 cycles, write: 1 cycle, np: 4, startFrom: latestTime}

## models

    models:
      flux: scharfetterGummel     # or fvSchemes (constant/plasmaProperties fluxScheme)
      transport: mixed            # plasmaModel
      electronEnergy: efullImplicit
      ionTemperature: gasCorrectedTemp      # Wannier ion temperature (dbd) or gasTemp
      ionSpecies: O2m             # the ion of the Wannier temperature
      photoionization: true       # dbd default, needs N2 and O2 ionization tables in the chemistry
      electronBoltzmann: false    # run electronBoltzmann before the solver

## numerics

    numerics:
      dt: 1e-12                   # first step
      dtMin: 1e-12
      dtMax: 2e-9                 # (dbd: also at most a 400th of the period)
      dtDischarge: 1e-10          # largest step while the current exceeds dischargeCurrent (dbd)
      currentFloor: 2e-6          # [A] of the current-based step control (dbd: 15 % of the capacitive current)
      dischargeCurrent: 1e-4
      currentControl: {patch: electrode, maxRelChange: 0.05, maxIncrease: 1.2, sampleInterval: 1e-10}
      maxIonizationNumber: 0.2
      maxCo: 10
      outerIterations: 50
      chargedSpeciesTolerance: 1e-6
      densityFloor: 1e4

## features

The somaFoam additions, each off unless listed (details at the top of each
`applications/somaFoam/features/create*.H`):

    features:
      replay: {startCycles: 3, stride: 1}       # phase-resolved replay of the neutrals
      slowJump: {species: [O3, NO], mode: steady, relaxCycles: 5, averageCycles: 5}
      cycleJump: {}
      residence: {tau: 1ms}
      gasHeating: {}
      stepWindows: {}
      rateTally: {interval: 1 cycle}
      henryExchange: {}

The period is taken from the drive frequency.

## output

    output:
      plasmaPower: true           # volume integral of J.E per step
      average: [N_electron, Te]   # time averages over each write interval
      probes: {fields: [Phi, N_electron], locations: [[0, 1mm, 0]]}

## files and foam

    files:                        # copied into the case last (case path: file next to case.yaml)
      constant/mu_electron: mu_electron_EON
    foam:                         # any entry of any dictionary of the case; null deletes it
      system/fvSolution/solvers/Phi_Phi/tolerance: 1e-14
      constant/plasmaProperties/fluxScheme: null
      0/dielectric_1/Phi/boundaryField/electrode/timeStepControl/maxRelChange: 0.02

## Checks

The writer reproduces the production DBD presets of dbdkit (`water_1GHz`, `ozone_quartz_kHz`) and the
argon CCP examples dictionary by dictionary; the differences are listed in `examples/README.md`.
