    PtrList<volScalarField> PhiD(dielectricRegions.size());
    PtrList<volScalarField> PhiDOld(dielectricRegions.size());
    PtrList<volVectorField> ED(dielectricRegions.size());
    PtrList<volVectorField> JtotD(dielectricRegions.size());
    PtrList<volScalarField> epsD(dielectricRegions.size());
    PtrList<volVectorField> ddtED(dielectricRegions.size());

    forAll(dielectricRegions, i)
    {
        PhiD.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "Phi",
                    runTime.timeName(),
                    dielectricRegions[i],
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                dielectricRegions[i]
            )
        );


        ED.set
        (
            i,
            new volVectorField
            (
                IOobject
                (
                    "E",
                    runTime.timeName(),
                    dielectricRegions[i],
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                ),
                dielectricRegions[i],
                dimensionedVector("E", dimensionSet(0, 0, 0, 1, 0), vector(0.0, 0.0, 0.0))
            )
        );

        JtotD.set
        (
            i,
            new volVectorField
            (
                IOobject
                (
                    "JtotD",
                    runTime.timeName(),
                    dielectricRegions[i],
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                ),
                dielectricRegions[i],
                dimensionedVector("JtotD", dimensionSet(0, 0, 0, 1, 0), vector(0.0, 0.0, 0.0))
            )
        );

        epsD.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "epsilon",
                    runTime.timeName(),
                    dielectricRegions[i],
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                dielectricRegions[i]
            )
        );
    }

    // Lossy dielectrics: conductivity [S/m] (optional file 'sigma') and volume free charge [C/m3]
    PtrList<volScalarField> sigmaD(dielectricRegions.size());
    PtrList<volScalarField> rhoD(dielectricRegions.size());
    List<bool> lossyD(dielectricRegions.size(), false);
    bool anyLossy = false;

    forAll(dielectricRegions, i)
    {
        IOobject sigmaHeader("sigma", runTime.timeName(), dielectricRegions[i], IOobject::MUST_READ, IOobject::AUTO_WRITE);

        if (sigmaHeader.headerOk())
        {
            sigmaD.set(i, new volScalarField(sigmaHeader, dielectricRegions[i]));
        }
        else
        {
            sigmaD.set(i, new volScalarField
            (
                IOobject("sigma", runTime.timeName(), dielectricRegions[i], IOobject::NO_READ, IOobject::NO_WRITE),
                dielectricRegions[i], dimensionedScalar("sigma", dimless, 0.0)
            ));
        }

        IOobject rhoHeader("rhoD", runTime.timeName(), dielectricRegions[i], IOobject::MUST_READ, IOobject::AUTO_WRITE);

        if (rhoHeader.headerOk())
        {
            rhoD.set(i, new volScalarField(rhoHeader, dielectricRegions[i]));
        }
        else
        {
            rhoD.set(i, new volScalarField
            (
                IOobject("rhoD", runTime.timeName(), dielectricRegions[i], IOobject::NO_READ, IOobject::AUTO_WRITE),
                dielectricRegions[i], dimensionedScalar("rhoD", dimless, 0.0)
            ));
        }

        lossyD[i] = gMax(sigmaD[i].internalField()) > 0;
        anyLossy = anyLossy || lossyD[i];

        if (lossyD[i])
        {
            Info<< "Dielectric " << dielectricRegions[i].name() << " is lossy: sigma max "
                << gMax(sigmaD[i].internalField()) << " S/m, eps/sigma min "
                << gMin(epsD[i].internalField()/max(sigmaD[i].internalField(), SMALL)) << " s" << endl;
        }
    }
