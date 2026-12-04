// Power dissipated in the gas (postStepPlasmaPower.H), for rfPowerElectrode
// with powerSource volume
IOdictionary plasmaPower
(
    IOobject
    (
        "plasmaPower",
        runTime.constant(),
        runTime,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    )
);

plasmaPower.set("power", scalar(0));

// Potential at the end of the previous accepted step
volScalarField PhiPower
(
    IOobject
    (
        "PhiPower",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE,
        false
    ),
    Phi
);

// Per-step output: every stepsPerPowerLine steps (0 = off)
autoPtr<OFstream> plasmaPowerFile;

if (runTime.controlDict().lookupOrDefault<Switch>("plasmaPowerOutput", false) && Pstream::master())
{
    const fileName dir
    (
        (Pstream::parRun() ? runTime.path()/".." : runTime.path())
       /"plasmaPower"/runTime.timeName()
    );

    mkDir(dir);
    plasmaPowerFile.reset(new OFstream(dir/"plasmaPower.dat"));
    plasmaPowerFile().precision(10);
    plasmaPowerFile() << "# t [s]\tdeltaT [s]\tP [W]" << endl;
}
