/*---------------------------------------------------------------------------*\
Copyright (C) 2018 by the LUEUR authors

License
This project is licensed under The 3-Clause BSD License. For further information
look for license file include with distribution.

\*---------------------------------------------------------------------------*/

#include "multiSpeciesPlasmaModel.H"
#include "zeroGradientFvPatchFields.H"
#include "fvMesh.H"
#include "fvm.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

    defineTypeNameAndDebug(multiSpeciesPlasmaModel, 0);
    defineRunTimeSelectionTable(multiSpeciesPlasmaModel, fvMesh);
}

double Foam::multiSpeciesPlasmaModel::chemistryWallTime = 0;

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //
void Foam::multiSpeciesPlasmaModel::updateChemistry
(
    psiChemistryModel& chemistry
)
{
    if (plasmaChemistry == "temporal")
    {
        chemistry.solve
        (
            runTime_.value() - runTime_.deltaT().value(),
            runTime_.deltaT().value()
        );
    }
    else if (plasmaChemistry == "directSolution")
    {
        chemistry.calculate();
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::multiSpeciesPlasmaModel::multiSpeciesPlasmaModel
(
    hsCombustionThermo& thermo
)
:
    IOdictionary
    (
        IOobject
        (
            "plasmaProperties",
            thermo.T().mesh().time().constant(),
            thermo.T().mesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),

    thermo_(thermo),

    mesh_(thermo.T().mesh()),

    runTime_(const_cast<Time&>(mesh_.time())),

    activeSpecies_(readInt(IOdictionary::lookup("activeSpecies"))),

    multiTimeStep(IOdictionary::lookupOrDefault("multiTimeStep", false)),

    STScounter(runTime_.deltaT().value()),

    MTScounter(IOdictionary::lookupOrDefault<scalar>("MTSvalue", 0.0)),

    LTScounter(IOdictionary::lookupOrDefault<scalar>("LTSvalue", 0.0)),

    eSpecie("electron"),

    eIndex_(species()[eSpecie]),

    bGas(IOdictionary::lookup("backgroundGas")),

    bIndex_(species()[bGas]),

    plasmaChemistry("directSolution"),

    restartcapabale(runTime_.controlDict().lookup("restartCapable")),

    eonCalculation(false),

    NG_
    (
        IOobject
        (
            "NG_",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimMass/dimTime/dimVolume, 0.0)
    ),

    nCorrCharged_(4),
    nCorrNeutral_(2),
    nCorrTe_(6),
    nNonOrthCorr_(0),
    innerTolerance_(1e-5),
    reportUnconverged_(true),
    chemistryPerPass_(false),
    chemistryPerStep_(false),
    chemistryCurrent_(false),
    scharfetterGummel_(species().size(), false),
    driftFluxFace_(false),
    faceFlux_(species().size()),
    postSolveCharge_(0),
    chargedSpeciesChange_(0),

    densityFloor_(1e4),
    TeMin_(300),
    TeMax_(GREAT),
    limitsTime_(0),

    accelerate_(false),
    accSpecies_(0),
    accStartTime_(0),
    accBlockTime_(0),
    accAverageTime_(0),
    accSteady_(false),
    accDeltaT_(0),
    accNSteps_(0),
    accRelaxation_(1),
    accMaxChangeFactor_(2),
    accTolerance_(0),
    accBlockStart_(-GREAT),
    accAveragedTime_(0),
    accLastTime_(-GREAT),
    accConverged_(false)
{
    readNumericalControls();

    graphDiffData_.setSize(species().size());

    graphMuData_.setSize(activeSpecies_);

    z_.setSize(activeSpecies_);

    diffusionModel_.setSize(species().size());

    mobilityModel_.setSize(activeSpecies_);

    collisionFrequency_.setSize(activeSpecies_);

    transportModel_.setSize(species().size());

    speciesSolution_.setSize(species().size());

    timeS_.setSize(species().size());

    Sy_.setSize(species().size());

    D_.setSize(species().size());

    mu_.setSize(activeSpecies_);

    T_.setSize(species().size());

    J_.setSize(activeSpecies_);

    N_.setSize(species().size());

    collFrequency_.setSize(activeSpecies_);

    forAll(thermo.composition().Y(), i)
    {
        Sy_.set
        (
            i, new volScalarField
            (
                IOobject
                (
                    "Sy_" + species()[i],
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("zero", dimMass/dimTime/dimVolume, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );

        D_.set
        (
            i, new volScalarField
            (
                IOobject
                (
                    "D_" + species()[i],
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("zero", dimensionSet(1, -1, -1, 0, 0, 0, 0), 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );


        N_.set
        (
            i, new volScalarField
            (
                IOobject
                (
                    species()[i],
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh_
            )
        );

        N_[i].rename("N_" + species()[i]);


        T_.set
        (
            i, new volScalarField
            (
                IOobject
                (
                    "T_" + species()[i],
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("zero", dimensionSet(0, 0, 0, 1, 0, 0, 0), 0.0)
            )
        );

        if ( i < activeSpecies_)
        {
            mu_.set
            (
                i, new volScalarField
                (
                    IOobject
                    (
                        "mu_" + species()[i],
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh_,
                    dimensionedScalar("zero", dimensionSet(1, -1, -1, 0, 0, 0, 0), 0.0)
                )
            );

            collFrequency_.set
            (
                i, new volScalarField
                (
                    IOobject
                    (
                        "collFrequency_" + species()[i],
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh_,
                    dimensionedScalar("zero", dimensionSet(1, -1, -1, 0, 0, 0, 0), 0.0)
                )
            );

            // Read on restart: the wall boundary conditions need the ion
            // flux (secondary emission) from the first step on
            J_.set
            (
                i, new volVectorField
                (
                    IOobject
                    (
                        "J_" + species()[i],
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::READ_IF_PRESENT,
                        IOobject::NO_WRITE
                    ),
                    mesh_,
                    dimensionedVector("zero", dimensionSet(1, -1, -1, 0, 0), vector::zero)
                )
            );
        }
    }
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void Foam::multiSpeciesPlasmaModel::input
()
{
    IOdictionary diffDict
    (
        IOobject
        (
            "plasmaProperties",
            mesh_.time().constant(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    IOdictionary chemDict
    (
        IOobject
        (
            "chemistryProperties",
            mesh_.time().constant(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    plasmaChemistry = (chemDict.lookupOrDefault<word>("plasmaChemistryModel", "directSolution"));

    if ((plasmaChemistry != "temporal") && (plasmaChemistry != "directSolution"))
    {
        WarningIn
        (
            "plasmaChemistry"
        )   << "in chemistryProperties, unknown plasmaChemistry type."
            << endl;
    }

    int a(0);

    forAll(species(), i)
    {
        const word& currentSpecie = species()[i];
        const dictionary& subDict = diffDict.subDict(currentSpecie);

        diffusionModel_.set
        (
             i,
             new word("none")
        );

        diffusionModel_[i] =
        (
            subDict.lookupOrDefault<word>("diffusionModel", "none")
        );

        if ((diffusionModel_[i] != "EON") && (diffusionModel_[i] != "eTemp") && (diffusionModel_[i] != "constant") && (diffusionModel_[i] != "pressureScaled") && (diffusionModel_[i] != "einsteinRelation") && (diffusionModel_[i] != "none"))
        {
            WarningIn
            (
                "diffusionModel"
            )   << "unknown diffusionModel type."
                << endl;
        }

        speciesSolution_.set
        (
             i,
             new Switch(subDict.lookup("speciesSolution"))
        );

        if (multiTimeStep)
        {
            timeS_.set
            (
                 i,
                 new word(subDict.lookup("timeScale"))
            );
        }

        if (diffusionModel_[i] == "constant")
        {
            tmp<volScalarField> d_
            (
                new volScalarField
                (
                    IOobject
                    (
                        "d_",
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh_,
                    dimensionedScalar("d_", dimensionSet(1, -1, -1, 0, 0, 0, 0), subDict.lookup("D"))
                )
            );

            D_[i] = d_;

            D_[i].correctBoundaryConditions();
        }
        else if (diffusionModel_[i] == "pressureScaled")
        {
            // D = pD/p: pD [Pa m^2/s] is given, so D follows the gas pressure
            // (pD = kB T (D N), D N being the usual tabulated product)
            const scalar pD(readScalar(subDict.lookup("pD")));

            D_[i] =
                dimensionedScalar("pD", dimensionSet(1, -1, -1, 0, 0, 0, 0), pD)
               /(thermo_.p()/dimensionedScalar("p1", thermo_.p().dimensions(), 1.0));

            D_[i].correctBoundaryConditions();

            Info<< "Species " << currentSpecie << ": pressureScaled diffusion, pD = "
                << pD << " Pa m^2/s, D = " << gMin(D_[i].internalField()) << " - "
                << gMax(D_[i].internalField()) << " m^2/s" << endl;
        }
        else if (diffusionModel_[i] == "eTemp" || diffusionModel_[i] == "EON")
        {
            IFstream file_D(thermo_.T().mesh().time().constant()/"D_" + species()[i]);

            graphDiffData_.set(i, new graph("D_data_file","inter_data","D_data", file_D));;
        }


        if ( i < activeSpecies_)
        {
            z_.set
            (
                 i,
                 new scalar(0.0)
            );

            z_[i] = (subDict.lookupOrDefault<scalar>("charge", 0.0));

            collisionFrequency_.set
            (
                 i,
                 new word("none")
            );

            collisionFrequency_[i] = (subDict.lookupOrDefault<word>("collisionFrequency", "none"));

            if ((collisionFrequency_[i] != "muBased") && (collisionFrequency_[i] != "rrBased") && (collisionFrequency_[i] != "none"))
            {
                WarningIn
                (
                    "collisionFrequency"
                )   << "unknown collisionFrequency type."
                    << endl;
            }

            mobilityModel_.set
            (
                 i,
                 new word("none")
            );

            mobilityModel_[i] =
            (
                subDict.lookupOrDefault<word>("mobilityModel", "none")
            );

            if ((mobilityModel_[i] != "EON") && (mobilityModel_[i] != "eTemp") && (mobilityModel_[i] != "constant") && (mobilityModel_[i] != "none"))
            {
                WarningIn
                (
                    "mobilityModel"
                )   << "unknown mobilityModel type."
                    << endl;
            }

            if (mobilityModel_[i] == "constant")
            {
                tmp<volScalarField> mui_
                (
                    new volScalarField
                    (
                        IOobject
                        (
                            "mui_",
                            mesh_.time().timeName(),
                            mesh_,
                            IOobject::NO_READ,
                            IOobject::NO_WRITE
                        ),
                        mesh_,
                        dimensionedScalar("mui_", dimensionSet(1, -1, -1, 0, 0, 0, 0), subDict.lookup("mu"))
                    )
                );

                forAll(mu_[i], celli)
                {
                    mu_[i][celli] = mui_()[celli];
                }

                forAll(mu_[i].boundaryField(), patchi)
                {
                    const fvPatchScalarField& pmu =
                        mui_().boundaryField()[patchi];

                    fvPatchScalarField& pmui = mu_[i].boundaryField()[patchi];

                    forAll(pmui, facei)
                    {
                        pmui[facei] = pmu[facei];
                    }
                }
            }
            else if (mobilityModel_[i] == "eTemp" || mobilityModel_[i] == "EON")
            {
                IFstream file_mu(thermo_.T().mesh().time().constant()/"mu_" + species()[i]);

                graphMuData_.set(i, new graph("mu_data_file","inter_data","mu_data", file_mu));
            }
        }

        if ((diffusionModel_[i] == "EON") || (i < activeSpecies_ && mobilityModel_[i] == "EON"))
        {
            a++;
        }
    }

    if(a!=0)
    {
        eonCalculation=true;
    }
}

Foam::scalar Foam::multiSpeciesPlasmaModel::correct
(
    PtrList<volScalarField>& Y,
    const volVectorField& E,
    psiChemistryModel& chemistry,
    multivariateSurfaceInterpolationScheme<scalar>::fieldTable& fields
)
{
    updateTemperature();

    // The rates of the end of the last time step hold, unless the mesh has
    // changed since or the gas flows (the flow changes its density and
    // temperature)
    if
    (
        !chemistryCurrent_
     || mesh_.changing()
     || mesh_.foundObject<surfaceScalarField>("phiGas")
    )
    {
        updateChemistryCollFreq(chemistry);
    }

    chemistryCurrent_ = false;

    forAll(Sy_, i)
    {
        Sy_[i] = chemistry.RR(i);
    }

    NG_ = thermo_.p()/plasmaConstants::boltzC/thermo_.T();

    NG_.correctBoundaryConditions();

    // With a gas flow the pressure changes: D = pD/p follows it
    if (mesh_.foundObject<surfaceScalarField>("phiGas"))
    {
        forAll(species(), i)
        {
            if (diffusionModel_[i] == "pressureScaled")
            {
                const scalar pD
                (
                    readScalar(subDict(species()[i]).lookup("pD"))
                );

                D_[i] =
                    dimensionedScalar
                    (
                        "pD",
                        dimensionSet(1, -1, -1, 0, 0, 0, 0),
                        pD
                    )
                   /(
                        thermo_.p()
                       /dimensionedScalar("p1", thermo_.p().dimensions(), 1.0)
                    );

                D_[i].correctBoundaryConditions();
            }
        }
    }

    readLimitsIfModified();

    const scalar result = correct(chemistry, E, fields);

    accelerateSlowSpecies(chemistry);

    return result;
}

Foam::scalar
Foam::multiSpeciesPlasmaModel::divFe()
{
    // No transport on a mesh without solution directions (zeroD): no limit
    if (mesh_.nSolutionD() == 0)
    {
        return 0;
    }

    tmp<volScalarField> tdivFe
    (
        new volScalarField
        (
            IOobject
            (
                "tdivFe",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("zero", dimensionSet(0, 0, -1, 0, 0), 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );


    volScalarField& divFe = tdivFe();


    divFe = mag(0.5*fvc::div(F_[eIndex_]));
    tdivFe().correctBoundaryConditions();


    scalar maxdivFe = gMax(divFe);

    return maxdivFe;

}

Foam::surfaceScalarField
Foam::multiSpeciesPlasmaModel::meshParameter()
{

    surfaceScalarField gradNeOverNe
    (
            IOobject
            (
                "gradNeOverNeDelta",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            (fvc::interpolate(fvc::grad(N_[eIndex_])/N_[eIndex_]) & mesh_.Sf())/mesh_.magSf()
    );


    return gradNeOverNe;

}

inline Foam::tmp<Foam::volScalarField>
Foam::multiSpeciesPlasmaModel::RR
(
    const word Yname,
    const psiChemistryModel& chemistry,
    const label i
) const
{
    tmp<volScalarField> tRR
    (
        new volScalarField
        (
            IOobject
            (
                "RR(" + Yname + ')',
                chemistry.time().timeName(),
                chemistry.mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            chemistry.mesh(),
            dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    scalarField& Su = tRR();

    if (chemistry.chemistry())
    {
        forAll(Su, celli)
        {
            Su[celli] = chemistry.RR(i)()[celli];
        }

        tRR().correctBoundaryConditions();
    }
    return tRR;
}

Foam::tmp<Foam::volScalarField>
Foam::multiSpeciesPlasmaModel::electronTempSource
(
    const psiChemistryModel& chemistry
)
{
    tmp<volScalarField> tEts
    (
        new volScalarField
        (
            IOobject
            (
                "electronTempSource",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("zero", dimensionSet(1, -1, -3, 0, 0), 0.0)
        )
    );

    volScalarField& ets = tEts();

    volScalarField pets = 0.0*ets;

    pets = (chemistry.eChemSource()())*plasmaConstants::A/W(eIndex_);

    // Elastic electron-neutral energy loss, counted once: from the electron-impact
    // elastic reactions (in eChemSource) when the mechanism has them, otherwise
    // estimated from the electron mobility (collision frequency e/(m_e mu_e))
    if
    (
        collisionFrequency_[eIndex_] == "muBased"
     && !chemistry.electronElasticLoss()
    )
    {
        pets += (3*plasmaConstants::boltzC*plasmaConstants::eChargeA*(thermo_.Te()-thermo_.T())*N(eIndex_)/mu_[eIndex_]/W(bIndex_));
    }

    forAll(ets, celli)
    {
        ets[celli] = pets[celli];
    }

    forAll(ets.boundaryField(), patchi)
    {
        const fvPatchScalarField& ppets =
            pets.boundaryField()[patchi];

        fvPatchScalarField& pppets = ets.boundaryField()[patchi];

        forAll(pppets, facei)
        {
            pppets[facei] = ppets[facei];
        }
    }

    return tEts;
}

Foam::tmp<Foam::volScalarField>
Foam::multiSpeciesPlasmaModel::dElectronTempSourceDTe
(
    const psiChemistryModel& chemistry
)
{
    tmp<volScalarField> tEts
    (
        new volScalarField
        (
            IOobject
            (
                "dElectronTempSource",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("zero", dimensionSet(1, -1, -3, 0, 0), 0.0)
        )
    );

    volScalarField& ets = tEts();

    volScalarField pets = 0.0*ets;

    pets = (chemistry.dEChemSourceDTe()())*plasmaConstants::A/W(eIndex_);

    // Derivative of the elastic loss, counted once as in electronTempSource
    if
    (
        collisionFrequency_[eIndex_] == "muBased"
     && !chemistry.electronElasticLoss()
    )
    {
        pets += (3*plasmaConstants::boltzC*plasmaConstants::eChargeA*N(eIndex_)/mu_[eIndex_]/W(bIndex_));
    }

    forAll(ets, celli)
    {
        ets[celli] = pets[celli];
    }

    forAll(ets.boundaryField(), patchi)
    {
        const fvPatchScalarField& ppets =
            pets.boundaryField()[patchi];

        fvPatchScalarField& pppets = ets.boundaryField()[patchi];

        forAll(pppets, facei)
        {
            pppets[facei] = ppets[facei];
        }
    }

    return tEts;
}

Foam::tmp<Foam::volScalarField>
Foam::multiSpeciesPlasmaModel::ionTempSource
(
    const psiChemistryModel& chemistry,
    const volVectorField& E
)
{
    tmp<volScalarField> tIts
    (
        new volScalarField
        (
            IOobject
            (
                "ionTempSource",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("zero", dimensionSet(1, -1, -3, 0, 0), 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    volScalarField& its = tIts();

    forAll(species(), i)
    {
        if (i != eIndex_ && i < activeSpecies_)
        {
            its += plasmaConstants::eCharge*(J(i) & E);

            if (collisionFrequency_[i] == "muBased")
            {
                its += (0.75*plasmaConstants::boltzC*plasmaConstants::eChargeA*(thermo_.Tion()-thermo_.T())*N(i)/mu_[i]/W(i));
            }
            else if (collisionFrequency_[i] == "rrBased")
            {
                its += (0.75*plasmaConstants::boltzC*(thermo_.Tion()-thermo_.T())*N(i)*chemistry.collFreq(i));
            }
        }
    }

    tIts().correctBoundaryConditions();

    return tIts;
}

Foam::tmp<Foam::fvScalarMatrix>
Foam::multiSpeciesPlasmaModel::gasConvection
(
    volScalarField& N,
    const word& scheme
) const
{
    if (mesh_.foundObject<surfaceScalarField>("phiGas"))
    {
        return fvm::div
        (
            mesh_.lookupObject<surfaceScalarField>("phiGas"),
            N,
            scheme
        );
    }

    return tmp<fvScalarMatrix>
    (
        new fvScalarMatrix(N, N.dimensions()*dimVolume/dimTime)
    );
}


void Foam::multiSpeciesPlasmaModel::addGasFlux(const label i)
{
    if
    (
        mesh_.foundObject<surfaceScalarField>("phiGas")
     && mesh_.foundObject<volVectorField>("U")
    )
    {
        J_[i] += N_[i]*mesh_.lookupObject<volVectorField>("U");
    }
}


Foam::tmp<Foam::volScalarField>
Foam::multiSpeciesPlasmaModel::netCharge()
{
    tmp<volScalarField> tPs
    (
        new volScalarField
        (
            IOobject
            (
                "netCharge",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("zero", dimensionSet(1, -1, -3, 0, 0), 0.0)
        )
    );

    volScalarField& ps = tPs();

    volScalarField pps = 0.0*ps;

    forAll(species(), i)
    {
        if (i < activeSpecies_)
        {
            pps += z_[i]*N(i);
        }
    }

    forAll(ps, celli)
    {
        ps[celli] = pps[celli];
    }

    forAll(ps.boundaryField(), patchi)
    {
        const fvPatchScalarField& ppps =
            pps.boundaryField()[patchi];

        fvPatchScalarField& pppps = ps.boundaryField()[patchi];

        forAll(pppps, facei)
        {
            pppps[facei] = ppps[facei];
        }
    }

    return tPs;
}


Foam::tmp<Foam::volVectorField>
Foam::multiSpeciesPlasmaModel::gradTe()
{
    tmp<volVectorField> tgradTe
    (
        new volVectorField
        (
            IOobject
            (
                "gradTe",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedVector("zero", dimensionSet(0, 0, 0, 1, 0), vector::zero)
        )
    );

    volVectorField& gradTe = tgradTe();

    gradTe = fvc::grad((thermo_.Te()));

    return tgradTe;
}

Foam::tmp<Foam::volScalarField>
Foam::multiSpeciesPlasmaModel::potentialImpSource()
{
    tmp<volScalarField> tPis
    (
        new volScalarField
        (
            IOobject
            (
                "potentialImpSource",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("zero", dimensionSet(1, -1, -3, 0, 0), 0.0)
        )
    );

    volScalarField& pis = tPis();

    forAll(species(), i)
    {
        if (i < activeSpecies_)
        {
            volScalarField netImpSource = sign(z_[i])*z_[i]*mu_[i]*N(i);

            forAll(pis, celli)
            {
                pis[celli] += netImpSource[celli];
            }

            forAll(pis.boundaryField(), patchi)
            {
                const fvPatchScalarField& pnetImpSource =
                    netImpSource.boundaryField()[patchi];

                fvPatchScalarField& ppis = pis.boundaryField()[patchi];

                forAll(ppis, facei)
                {
                    ppis[facei] += pnetImpSource[facei];
                }
            }
        }
    }
    return tPis;
}

Foam::tmp<Foam::volScalarField>
Foam::multiSpeciesPlasmaModel::potentialExpSource()
{
    tmp<volScalarField> tPes
    (
        new volScalarField
        (
            IOobject
            (
                "potentialExpSource",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("zero", dimensionSet(1, -1, -3, 0, 0), 0.0)
        )
    );

    volScalarField& pes = tPes();

    forAll(species(), i)
    {
        if (i < activeSpecies_)
        {
            volScalarField netExpSource
            = z_[i]*(N(i).oldTime()
            + runTime_.deltaT().value()*((Sy_[i]*plasmaConstants::A/W(i))
            + fvc::laplacian(D_[i], N(i), "laplacian(D,Ni)")));

            // Thermal diffusion, where the flux of the species has it
            if (thermalDiffusion(i))
            {
                netExpSource +=
                    z_[i]*runTime_.deltaT().value()
                   *fvc::laplacian
                    (
                        (mu_[i]*plasmaConstants::KBE*N(i)),
                        T_[i],
                        "laplacian(D,T)"
                    );
            }

            forAll(pes, celli)
            {
                pes[celli] += netExpSource[celli];
            }
        }
    }
    return tPes;
}

Foam::tmp<Foam::surfaceScalarField>
Foam::multiSpeciesPlasmaModel::netChargeFaceFlux() const
{
    tmp<surfaceScalarField> tIc
    (
        new surfaceScalarField
        (
            IOobject
            (
                "netChargeFaceFlux",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh_,
            dimensionedScalar("zero", dimensionSet(0, 0, 0, 0, 0, 1, 0), 0.0)
        )
    );

    surfaceScalarField& Ic = tIc();

    const scalar e = plasmaConstants::eCharge.value();

    forAll(species(), i)
    {
        if (i < activeSpecies_ && faceFlux_.set(i))
        {
            Ic.internalField() += e*z_[i]*faceFlux_[i].internalField();

            forAll(Ic.boundaryField(), patchi)
            {
                Ic.boundaryField()[patchi] +=
                    e*z_[i]*faceFlux_[i].boundaryField()[patchi];
            }
        }
    }

    return tIc;
}


Foam::scalar Foam::multiSpeciesPlasmaModel::chargedSpeciesResidual() const
{
    scalarField chargedDensity(mesh_.nCells(), 0.0);

    forAll(species(), i)
    {
        if (i < activeSpecies_)
        {
            chargedDensity += mag(z_[i])*N(i).internalField();
        }
    }

    return chargedSpeciesChange_/max(gMax(chargedDensity), VSMALL);
}


Foam::scalar Foam::multiSpeciesPlasmaModel::totalCharge() const
{
    scalarField rho(mesh_.nCells(), 0.0);

    forAll(species(), i)
    {
        if (i < activeSpecies_)
        {
            rho += z_[i]*N(i).internalField();
        }
    }

    return plasmaConstants::eCharge.value()*gSum(rho*mesh_.V());
}


Foam::tmp<Foam::volVectorField>
Foam::multiSpeciesPlasmaModel::netChargeFlux()
{
    tmp<volVectorField> tNcf
    (
        new volVectorField
        (
            IOobject
            (
                "netChargeFlux",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedVector("zero", dimensionSet(1, -1, -3, 0, 0), vector::zero)
        )
    );

    volVectorField& ncf = tNcf();

    volVectorField pNcf = 0.0*ncf;

    forAll(species(), i)
    {
        if (i < activeSpecies_)
        {
            pNcf += z_[i]*J(i);
        }
    }

    pNcf*= plasmaConstants::eCharge;

    forAll(ncf, celli)
    {
        ncf[celli] = pNcf[celli];
    }

    forAll(ncf.boundaryField(), patchi)
    {
        const fvPatchVectorField& ppncf =
            pNcf.boundaryField()[patchi];

        fvPatchVectorField& pppncf = ncf.boundaryField()[patchi];

        forAll(pppncf, facei)
        {
            pppncf[facei] = ppncf[facei];
        }
    }

    return tNcf;
}


Foam::tmp<Foam::volVectorField>
Foam::multiSpeciesPlasmaModel::totalIonFlux()
{
    tmp<volVectorField> tIf
    (
        new volVectorField
        (
            IOobject
            (
                "totalIonFlux",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedVector("zero", dimensionSet(1, -1, -3, 0, 0), vector::zero)
        )
    );

    volVectorField& If = tIf();

    volVectorField pIf = 0.0*If;

    // The ions that release secondary electrons where they hit a wall: the
    // positive ions. J is a number flux, so a negative ion flowing into the
    // anode would otherwise count as ion bombardment, and one drifting away
    // from the cathode would cancel part of the positive ion flux there
    forAll(species(), i)
    {
        if (i != eIndex_ && i < activeSpecies_ && z_[i] > 0)
        {
            pIf += J(i);
        }
    }

    forAll(If, celli)
    {
        If[celli] = pIf[celli];
    }

    forAll(If.boundaryField(), patchi)
    {
        const fvPatchVectorField& ppIf =
            pIf.boundaryField()[patchi];

        fvPatchVectorField& pppIf = If.boundaryField()[patchi];

        forAll(pppIf, facei)
        {
            pppIf[facei] = ppIf[facei];
        }
    }

    return tIf;
}

Foam::tmp<Foam::volVectorField>
Foam::multiSpeciesPlasmaModel::electronConvectiveFlux()
{
    tmp<volVectorField> tEcf
    (
        new volVectorField
        (
            IOobject
            (
                "electronConvectiveFlux",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedVector("zero", dimensionSet(1, -1, -3, 0, 0), vector::zero)
        )
    );

    volVectorField& ecf = tEcf();

    volVectorField pEcf = F_[eIndex_];

    forAll(ecf, celli)
    {
        ecf[celli] = pEcf[celli];
    }

    forAll(ecf.boundaryField(), patchi)
    {
        const fvPatchVectorField& ppEcf =
            pEcf.boundaryField()[patchi];

        fvPatchVectorField& pppEcf = ecf.boundaryField()[patchi];

        forAll(pppEcf, facei)
        {
            pppEcf[facei] = ppEcf[facei];
        }
    }

    return tEcf;
}

Foam::tmp<Foam::volScalarField>
Foam::multiSpeciesPlasmaModel::electronConductivity
(
    const psiChemistryModel& chemistry
)
{
    tmp<volScalarField> tEc
    (
        new volScalarField
        (
            IOobject
            (
                "electronConductivity",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("zero", dimensionSet(1, -1, -3, 0, 0), 0.0)
        )
    );

    volScalarField& ec = tEc();

    volScalarField collFreqT = 0.0*ec;

    if (collisionFrequency_[eIndex_] == "rrBased")
    {
        collFreqT = chemistry.collFreq(eIndex_)*W(eIndex_)*plasmaConstants::rA;
    }
    else if (collisionFrequency_[eIndex_] == "muBased")
    {
        collFreqT = plasmaConstants::eCharge/mu_[eIndex_];
    }

    volScalarField ptEc = 2.5*plasmaConstants::boltzCsqr*T_[eIndex_]*N(eIndex_)/collFreqT;

    // electronConductivity tabulated: K_e = 5/2 k n_e D_e with the
    // diffusivity of the electron table instead of mu_e k T_e/e
    if
    (
        IOdictionary::lookupOrDefault<word>("electronConductivity", "einstein")
     == "tabulated"
    )
    {
        // Field values only: the dimensions are those of the Einstein form
        const scalar kbe = plasmaConstants::KBE.value();
        const volScalarField& De = D_[eIndex_];
        const volScalarField& mue = mu_[eIndex_];
        const volScalarField& Te = T_[eIndex_];

        ptEc.internalField() *=
            De.internalField()/(mue.internalField()*kbe*Te.internalField());

        forAll(ptEc.boundaryField(), patchi)
        {
            ptEc.boundaryField()[patchi] *=
                De.boundaryField()[patchi]
               /(
                    mue.boundaryField()[patchi]*kbe
                   *max(Te.boundaryField()[patchi], SMALL)
                );
        }
    }

    forAll(ec, celli)
    {
        ec[celli] = ptEc[celli];
    }

    forAll(ec.boundaryField(), patchi)
    {
        const fvPatchScalarField& pptEc =
            ptEc.boundaryField()[patchi];

        fvPatchScalarField& ppEc = ec.boundaryField()[patchi];

        forAll(ppEc, facei)
        {
            ppEc[facei] = pptEc[facei];
        }
    }
    return tEc;
}

bool Foam::multiSpeciesPlasmaModel::read()
{
    return regIOobject::read();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
