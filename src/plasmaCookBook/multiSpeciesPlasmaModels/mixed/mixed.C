/*---------------------------------------------------------------------------*\
Copyright (C) 2018 by the LUEUR authors

License
This project is licensed under The 3-Clause BSD License. For further information
look for license file include with distribution.

\*---------------------------------------------------------------------------*/

#include "mixed.H"
// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //
template<class ThermoType>
void Foam::mixed<ThermoType>::mixedModelInput
()
{
    IOdictionary diffDict
    (
        IOobject
        (
            "plasmaProperties",
            thermo_.T().mesh().time().constant(),
            thermo_.T().mesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    thermalDiffusion_.setSize(species().size(), true);

    forAll(species(), i)
    {
        const word& currentSpecie = species()[i];
        const dictionary& subDict = diffDict.subDict(currentSpecie);

        thermalDiffusion_[i] =
            subDict.lookupOrDefault<Switch>("thermalDiffusion", true);

        if (!thermalDiffusion_[i])
        {
            Info<< "Species " << currentSpecie
                << ": no thermal diffusion in the drift flux" << endl;
        }

        transportModel_.set
        (
             i,
             new word("none")
        );

        transportModel_[i] =
        (
            subDict.lookupOrDefault<word>("transportModel", "none")
        );

        if (i < activeSpecies_)
        {
            if (transportModel_[i] == "momentum")
            {
                momentumCount++;
            }
            else if (transportModel_[i] == "driftDiffusion")
            {
                ddCount++;
            }
        }
    }
}


template<class ThermoType>
inline void Foam::mixed<ThermoType>::updateVelocity
(
    const psiChemistryModel& chemistry,
    const volVectorField& E,
    const label i
)
{
    const volScalarField& Ti = T_[i];

    const volScalarField& Ni = N_[i];

    volScalarField Yi = thermo_.rho()*thermo_.composition().Y(i);

    volVectorField& Ui = U_[i];

    surfaceScalarField Jif = fvc::interpolate(Ni*Ui) & mesh_.Sf();

    if (collisionFrequency_[i] == "rrBased")
    {
        collFrequency_[i] = chemistry.collFreq(i);
    }
    else if (collisionFrequency_[i] == "muBased")
    {
        collFrequency_[i] = plasmaConstants::eChargeA/mu_[i]/W(i);
    }

    tmp<fv::convectionScheme<vector> > pConvection
    (
        fv::convectionScheme<vector>::New
        (
            mesh_,
            Jif,
            mesh_.schemesDict().divScheme("div(flux,Ui_h)")
        )
    );

    // Momentum equation divided by the particle mass m = W/A
    tmp<fvVectorMatrix> uEqn
    (
        fvm::ddt(Ni, Ui)
        + pConvection->fvmDiv(Jif, Ui)
        + fvm::Sp((Ni*collFrequency_[i]), Ui)
        ==
        (
            - fvc::grad(plasmaConstants::boltzC*Ti*Ni)
            + z_[i]*plasmaConstants::eCharge*Ni*E
        )*plasmaConstants::A/W(i)
    );

    uEqn->relax();

    uEqn->solve(mesh_.solutionDict().solver("Ui"));

    if (restartcapabale && runTime_.write())
    {
        Ui.write();
    }
}

template<class ThermoType>
inline void Foam::mixed<ThermoType>::updateFlux
(
    const label i,
    const volVectorField& E
)
{
    volVectorField& Fi = F_[i];


    if (thermalDiffusion_[i])
    {
        Fi = mu_[i]*(z_[i]*E - plasmaConstants::KBE*fvc::grad(T_[i]));
    }
    else
    {
        Fi = mu_[i]*z_[i]*E;
    }


}


template<class ThermoType>
inline void Foam::mixed<ThermoType>::transportCoeffInterpolate
(
    const label i
)
{


    if ((i < activeSpecies_ && transportModel_[i] != "momentum") || (transportModel_[i] == "momentum" && collisionFrequency_[i] == "muBased"))
    {
        if (mobilityModel_[i] == "eTemp")
        {
            mu_[i].field() = (1/NG_)*plasmaInterpolateXY
            (
                thermo_.Te().field(),
                graphMuData_[i].x(),
                graphMuData_[i].y()
            );

            forAll(mu_[i].boundaryField(), patchI)
            {
                mu_[i].boundaryField()[patchI] = (1/NG_.boundaryField()[patchI])*plasmaInterpolateXY
                (
                    thermo_.Te().boundaryField()[patchI],
                    graphMuData_[i].x(),
                    graphMuData_[i].y()
                );
            }
        }
        else if(mobilityModel_[i] == "EON")
        {
            mu_[i].field() = (1/NG_)*plasmaInterpolateXY
            (
                EON.field(),
                graphMuData_[i].x(),
                graphMuData_[i].y()
            );

            forAll(mu_[i].boundaryField(), patchI)
            {
                mu_[i].boundaryField()[patchI] = (1/NG_.boundaryField()[patchI])*plasmaInterpolateXY
                (
                    EON.boundaryField()[patchI],
                    graphMuData_[i].x(),
                    graphMuData_[i].y()
                );
            }
        }
    }

    if(transportModel_[i] != "momentum")
    {
        if(diffusionModel_[i] == "eTemp")
        {
            D_[i].field() = (1/NG_)*plasmaInterpolateXY
            (
                thermo_.Te().field(),
                graphDiffData_[i].x(),
                graphDiffData_[i].y()
            );
            D_[i].correctBoundaryConditions();
        }
        else if(diffusionModel_[i] == "EON")
        {
            D_[i].field() = (1/NG_)*plasmaInterpolateXY
            (
                EON.field(),
                graphDiffData_[i].x(),
                graphDiffData_[i].y()
            );
            D_[i].correctBoundaryConditions();
        }
        else if(diffusionModel_[i] == "einsteinRelation")
        {
            D_[i] == mu_[i]*plasmaConstants::KBE*T_[i];
        }

    }


}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ThermoType>
Foam::mixed<ThermoType>::mixed
(
    hsCombustionThermo& thermo
)
:
    multiSpeciesPlasmaModel(thermo),

    speciesThermo_
    (
        dynamic_cast<const reactingMixture<ThermoType>&>
            (this->thermo_).speciesData()
    ),

    momentumCount(0.0),

    ddCount(0.0),

    EON
    (
        IOobject
        (
            "EON",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("zero", dimensionSet(1, -1, -1, 0, 0), 0.0)
    )
{
    transportModel_.setSize(species().size());

    mixedModelInput();

    // Indexed by specie, so sized for all charged species
    U_.setSize(activeSpecies_);

    F_.setSize(activeSpecies_);

    updateTemperature();

    forAll(species(), i)
    {
        if (i < activeSpecies_)
        {
            if( transportModel_[i] != "zeroD" )
            {
                IOobject headerU
                (
                    "U_" + species()[i],
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ
                );

                IOobject headerF
                (
                    "F_" + species()[i],
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ
                );

                if( transportModel_[i] == "momentum" )
                {
                    if (headerU.headerOk())
                    {
                        U_.set
                        (
                            i, new volVectorField
                            (
                                IOobject
                                (
                                    "U_" + species()[i],
                                    mesh_.time().timeName(),
                                    mesh_,
                                    IOobject::MUST_READ,
                                    IOobject::AUTO_WRITE
                                ),
                                mesh_
                            )
                        );
                    }
                    else
                    {
                        volVectorField Udefault
                        (
                            IOobject
                            (
                                "Udefault",
                                mesh_.time().timeName(),
                                mesh_,
                                IOobject::MUST_READ,
                                IOobject::NO_WRITE
                            ),
                            mesh_
                        );

                        U_.set
                        (
                            i, new volVectorField
                            (
                                IOobject
                                (
                                    "U_" + species()[i],
                                    mesh_.time().timeName(),
                                    mesh_,
                                    IOobject::NO_READ,
                                    IOobject::AUTO_WRITE
                                ),
                                Udefault
                            )
                        );
                    }
                }
                else if( transportModel_[i] == "driftDiffusion" )
                {
                    if (headerF.headerOk())
                    {
                        F_.set
                        (
                            i, new volVectorField
                            (
                                IOobject
                                (
                                    "F_" + species()[i],
                                    mesh_.time().timeName(),
                                    mesh_,
                                    IOobject::NO_READ,
                                    IOobject::NO_WRITE
                                ),
                                mesh_,
                                dimensionedVector("zero", dimensionSet(0, 0, 0, 1, 0), vector::zero)
                            )
                        );
                    }
                    else
                    {
                        volVectorField Fdefault
                        (
                            IOobject
                            (
                                "Fdefault",
                                mesh_.time().timeName(),
                                mesh_,
                                IOobject::NO_READ,
                                IOobject::NO_WRITE
                            ),
                            mesh_,
                            dimensionedVector("zero", dimensionSet(0, 0, 0, 1, 0), vector::zero)
                        );

                        F_.set
                        (
                            i, new volVectorField
                            (
                                IOobject
                                (
                                    "F_" + species()[i],
                                    mesh_.time().timeName(),
                                    mesh_,
                                    IOobject::NO_READ,
                                    IOobject::NO_WRITE
                                ),
                                Fdefault
                            )
                        );
                    }
                }
            }
        }
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

template<class ThermoType>
inline Foam::scalar Foam::mixed<ThermoType>::correct
(
    psiChemistryModel& chemistry,
    const volVectorField& E,
    multivariateSurfaceInterpolationScheme<scalar>::fieldTable& fields
)
{


    if(eonCalculation)
    {
        EON = mag(E)*1E21/NG_;

        EON.correctBoundaryConditions();
    }

    scalar initialResidual = 1.0;

    // Charge balance and outer-loop convergence of the charged species
    this->postSolveCharge_ = 0;
    this->chargedSpeciesChange_ = 0;

    volScalarField yt = 0.0*thermo_.composition().Y(0);

    if (multiTimeStep)
    {
        forAll(species(), i)
        {
            if (i != bIndex_ && speciesSolution_[i])
            {
                if ((timeS_[i] == "LTS") && (fmod(runTime_.deltaT().value(),LTScounter) < SMALL))
                {
                    LTSset();
                }

                else if ((timeS_[i] == "MTS") && (fmod(runTime_.deltaT().value(),MTScounter) < SMALL))
                {
                    MTSset();
                }

                volScalarField& yi = thermo_.composition().Y(i);

                volScalarField& Ni = N_[i] ;

                if( transportModel_[i] != "zeroD")
                {
                    transportCoeffInterpolate(i);
                }

                if (i < activeSpecies_)
                {
                    if( transportModel_[i] == "driftDiffusion")
                    {
                        updateFlux(i, E);

                        const volScalarField& Ti = T_[i];
                        tmp<fvScalarMatrix> NEqn
                        (
                            fvm::ddt(Ni)
                            + this->driftDiffusionTerms(i, F_[i], D_[i], Ni)
                            - (thermalDiffusion_[i] ? 1.0 : 0.0)*fvc::laplacian((mu_[i]*plasmaConstants::KBE*Ni), Ti, "laplacian(D,T)")
                            + fvm::SuSp((-Sy_[i]*plasmaConstants::A/W(i)/Ni), Ni)
                        );
                        NEqn->relax();
                        NEqn->solve(mesh_.solutionDict().solver("Ni"));
                        this->limitField(N_[i], 1e6);

                        yi = N_[i]*W(i)/thermo_.rho()/plasmaConstants::A;

                        if(diffusionModel_[i] == "einsteinRelation")
                        {
                            J_[i] == (-mu_[i]*(Ti*fvc::grad(plasmaConstants::KBE*N_[i]) + (thermalDiffusion_[i] ? 1.0 : 0.0)*plasmaConstants::KBE*N_[i]*fvc::grad(Ti) - N_[i]*z_[i]*E));
                        }
                        else
                        {
                            J_[i] == (-D_[i]*fvc::grad(N_[i]) - (thermalDiffusion_[i] ? 1.0 : 0.0)*plasmaConstants::KBE*mu_[i]*N_[i]*fvc::grad(Ti) + N_[i]*mu_[i]*z_[i]*E);
                        }
                    }
                    else if( transportModel_[i] == "momentum")
                    {
                        updateVelocity(chemistry, E, i);

                        tmp<fvScalarMatrix> NEqn
                        (
                            fvm::ddt(Ni)
                            + fvm::div((fvc::interpolate(U_[i]) & mesh_.Sf()),Ni, "div(U,Ni)")
                            + fvm::SuSp((-Sy_[i]*plasmaConstants::A/W(i)/Ni), Ni)
                        );

                        NEqn->relax();

                        NEqn->solve(mesh_.solutionDict().solver("Ni"));

                        this->limitField(N_[i], 1e6);

                        yi = N_[i]*W(i)/thermo_.rho()/plasmaConstants::A;

                        J_[i] == N_[i]*U_[i];
                    }
                    else if( transportModel_[i] == "zeroD")
                    {
                        tmp<fvScalarMatrix> yEqn
                        (
                            fvm::ddt(thermo_.rho(),yi) == Sy_[i]
                        );

                        yEqn->solve(mesh_.solutionDict().solver("Yi"));

                        yi.max(0.0);


                        N_[i] == thermo_.rho()*(thermo_.composition().Y(i)*plasmaConstants::A)/W(i);

                        this->limitField(N_[i], 1e10);
                    }
                }
                else
                {
                    if( transportModel_[i] == "zeroD")
                    {
                        tmp<fvScalarMatrix> ynEqn
                        (
                            fvm::ddt(thermo_.rho(),yi) == Sy_[i]
                        );

                        ynEqn->solve(mesh_.solutionDict().solver("Yin"));

                        yi.max(0.0);

                        N_[i] == thermo_.rho()*(thermo_.composition().Y(i)*plasmaConstants::A)/W(i);

                        this->limitField(N_[i], 1e10);
                    }
                    else
                    {

                        // timeAcceleration > 1 in the species dictionary scales the time derivative of
                        // a slow neutral species by 1/timeAcceleration; the steady state is unchanged
                        const dimensionedScalar accInv
                        (
                            "accInv", dimless,
                            1.0/IOdictionary::subDict(species()[i]).lookupOrDefault<scalar>("timeAcceleration", 1.0)
                        );
                        tmp<fvScalarMatrix> NnEqn
                        (
                            accInv*fvm::ddt(Ni)
                            - fvm::laplacian(D_[i],Ni, "laplacian(D,Nin)")
                            + fvm::SuSp((-Sy_[i]*plasmaConstants::A/W(i)/Ni), Ni)
                        );

                        NnEqn->relax();
                        NnEqn->solve(mesh_.solutionDict().solver("Nin"));
                        this->limitField(N_[i], 1e6);

                        yi = N_[i]*W(i)/thermo_.rho()/plasmaConstants::A;
                    }
                }
                yt += yi;
            }
        }

        // Species held fixed (speciesSolution false) are part of the gas too:
        // without them the background gas takes their share
        forAll(species(), i)
        {
            if (i != bIndex_ && !speciesSolution_[i])
            {
                yt += N_[i]*W(i)/thermo_.rho()/plasmaConstants::A;
            }
        }

        volScalarField& yBgas = thermo_.composition().Y()[bIndex_];

        yBgas = scalar(1.0) - yt;

        N_[bIndex_] == thermo_.rho()*thermo_.composition().Y(bIndex_)*plasmaConstants::A/W(bIndex_);
    }
    else
    {

        lduSolverPerformance solverPerf;

        // The last species solved: after it the rates are not recalculated
        // here (the electron energy equation needs only its source, and all
        // rates are recalculated after it)
        label lastSolved = -1;

        forAll(species(), j)
        {
            if (j != bIndex_ && speciesSolution_[j])
            {
                lastSolved = j;
            }
        }

        forAll(species(), i)
        {

            if (i != bIndex_ && speciesSolution_[i])
            {
                volScalarField& yi = thermo_.composition().Y(i);

                volScalarField& Ni = N_[i] ;


                if(transportModel_[i] != "zeroD")
                {
                    transportCoeffInterpolate(i);
                }

                if (i < activeSpecies_)
                {
                    if( transportModel_[i] == "driftDiffusion")
                    {
                        updateFlux(i, E);
                        const volScalarField& Ti = T_[i];
                        int icorr = 0;

                        // Density of the last outer iteration
                        const scalarField NOuterPrev(N_[i].internalField());

                        N_[i].storePrevIter();

                        initialResidual = 1.0;

                        // Density before each pass (see passChange)
                        scalarField NPass(N_[i].internalField());

                        // With the reaction rates held, the equation is
                        // linear in Ni and one pass solves it
                        const label nPass =
                            chemistryPerPass_ ? nCorrCharged_ : 1;

                        while
                        (
                            (initialResidual >= innerTolerance_)
                         && (icorr++ < nPass)
                        )
                        {

                            // Density about which the chemistry source is
                            // linearised, kept through the non-orthogonal
                            // correctors
                            const volScalarField NiLin("NiLin", Ni);

                            for
                            (
                                label nonOrth = 0;
                                nonOrth <= nNonOrthCorr_;
                                nonOrth++
                            )
                            {
                                tmp<fvScalarMatrix> NEqn
                                (
                                    fvm::ddt(Ni)
                                  + this->driftDiffusionTerms(i, F_[i], D_[i], Ni)
                                  + gasConvection(Ni, "div(phiGas,Ni)")
                                  - chemistry.RR(i)*plasmaConstants::A/W(i)
                                  + chemistry.dRRDi(i)*NiLin
                                  - fvm::Sp(chemistry.dRRDi(i),Ni)
                                );

                                // Photoionization of O2 (somaFoam,
                                // photoionization.H): electron and O2p
                                if
                                (
                                    (species()[i] == "electron" || species()[i] == "O2p")
                                 && mesh_.foundObject<volScalarField>("Sph")
                                )
                                {
                                    NEqn() -= mesh_.lookupObject<volScalarField>("Sph");
                                }

                                solverPerf = NEqn->solve(mesh_.solutionDict().solver("Ni"));
                            }

                            initialResidual =
                                this->passChange(N_[i].internalField(), NPass);

                            yi = N_[i]*W(i)/thermo_.rho()/plasmaConstants::A;

                            if (chemistryPerPass_)
                            {
                                updateChemistryCollFreq(chemistry);
                            }
                        }

                        if (chemistryPerPass_)
                        {
                            reportInnerIterations
                            (
                                species()[i],
                                nCorrCharged_,
                                initialResidual
                            );
                        }

                        // Density from the solution, before relaxation and
                        // limits
                        const scalarField NSolved(N_[i].internalField());

                        relaxFinal(N_[i]);

                        this->limitField(N_[i], densityFloor_);

                        this->postSolveCharge_ +=
                            z_[i]*plasmaConstants::eCharge.value()
                           *gSum((N_[i].internalField() - NSolved)*mesh_.V());

                        this->chargedSpeciesChange_ =
                            max
                            (
                                this->chargedSpeciesChange_,
                                gMax(mag(N_[i].internalField() - NOuterPrev))
                            );

                        yi = N_[i]*W(i)/thermo_.rho()/plasmaConstants::A;

                        if
                        (
                            chemistryPerPass_
                         || (!chemistryPerStep_ && i != lastSolved)
                        )
                        {
                            updateChemistryCollFreq(chemistry);
                        }

                        // The cell-based flux; correctDriftDiffusionFlux
                        // below replaces it by the face fluxes of the
                        // equation, except for its tangential component on
                        // the boundary, which a one-dimensional mesh does not
                        // have
                        if (mesh_.nSolutionD() > 1)
                        {
                        if(diffusionModel_[i] == "einsteinRelation")
                        {
                            J_[i] == (-mu_[i]*(Ti*fvc::grad(plasmaConstants::KBE*N_[i]) + (thermalDiffusion_[i] ? 1.0 : 0.0)*plasmaConstants::KBE*N_[i]*fvc::grad(Ti) - N_[i]*sign(z_[i])*E));
                        }
                        else
                        {
                            J_[i] == (-D_[i]*fvc::grad(N_[i]) - (thermalDiffusion_[i] ? 1.0 : 0.0)*plasmaConstants::KBE*mu_[i]*N_[i]*fvc::grad(Ti) + N_[i]*mu_[i]*sign(z_[i])*E);
                        }
                        }

                        this->correctDriftDiffusionFlux(i, F_[i], D_[i], N_[i]);

                        addGasFlux(i);

                    }
                    else if( transportModel_[i] == "momentum")
                    {
                        updateVelocity(chemistry, E, i);


                        tmp<fvScalarMatrix> NEqn
                        (
                            fvm::ddt(Ni)
                            + fvm::div((fvc::interpolate(U_[i]) & mesh_.Sf()),Ni, "div(U,Ni)")
                            + fvm::SuSp((-Sy_[i]*plasmaConstants::A/W(i)/Ni), Ni)
                        );

                        NEqn->solve(mesh_.solutionDict().solver("Ni"));

                        this->limitField(N_[i], 1e6);

                        yi = N_[i]*W(i)/thermo_.rho()/plasmaConstants::A;

                        J_[i] == N_[i]*U_[i];

                    }
                    else if( transportModel_[i] == "zeroD")
                    {
                        tmp<fvScalarMatrix> yEqn
                        (
                            fvm::ddt(thermo_.rho(),yi) == Sy_[i]
                        );

                        yEqn->solve(mesh_.solutionDict().solver("Yi"));


                        N_[i] == thermo_.rho()*(thermo_.composition().Y(i)*plasmaConstants::A)/W(i);

                        this->limitField(N_[i], 1e6);
                    }
                }
                else
                {
                    if( transportModel_[i] == "zeroD")
                    {
                        tmp<fvScalarMatrix> ynEqn
                        (
                            fvm::ddt(thermo_.rho(),yi) == Sy_[i]
                        );

                        ynEqn->solve(mesh_.solutionDict().solver("Yin"));

                        yi.max(0.0);

                        N_[i] == thermo_.rho()*(thermo_.composition().Y(i)*plasmaConstants::A)/W(i);
                    }
                    else
                    {


                        int icorr = 0;

                        initialResidual = 1.0;

                        N_[i].storePrevIter();

                        // Density before each pass (see passChange)
                        scalarField NPass(N_[i].internalField());

                        const label nPass =
                            chemistryPerPass_ ? nCorrNeutral_ : 1;

                        while
                        (
                            (initialResidual >= innerTolerance_)
                         && (icorr++ < nPass)
                        )
                        {
                            const volScalarField NiLin("NiLin", Ni);

                            for
                            (
                                label nonOrth = 0;
                                nonOrth <= nNonOrthCorr_;
                                nonOrth++
                            )
                            {
                                // timeAcceleration > 1 in the species dictionary scales the time derivative of
                                // a slow neutral species by 1/timeAcceleration; the steady state is unchanged
                                const dimensionedScalar accInv
                                (
                                    "accInv", dimless,
                                    1.0/IOdictionary::subDict(species()[i]).lookupOrDefault<scalar>("timeAcceleration", 1.0)
                                );
                                tmp<fvScalarMatrix> NnEqn
                                (
                                    accInv*fvm::ddt(Ni)
                                  - fvm::laplacian(D_[i],Ni, "laplacian(D,Nin)")
                                  + gasConvection(Ni, "div(phiGas,Nin)")
                                  - chemistry.RR(i)*plasmaConstants::A/W(i)
                                  + chemistry.dRRDi(i)*NiLin
                                  - fvm::Sp(chemistry.dRRDi(i),Ni)
                                );

                                solverPerf = NnEqn->solve(mesh_.solutionDict().solver("Nin"));

                                this->limitField(N_[i], densityFloor_);
                            }

                            initialResidual =
                                this->passChange(N_[i].internalField(), NPass);


                            yi = N_[i]*W(i)/thermo_.rho()/plasmaConstants::A;

                            if (chemistryPerPass_)
                            {
                                updateChemistryCollFreq(chemistry);
                            }
                        }

                        if (chemistryPerPass_)
                        {
                            reportInnerIterations
                            (
                                species()[i],
                                nCorrNeutral_,
                                initialResidual
                            );
                        }

                        relaxFinal(N_[i]);


                        this->limitField(N_[i], densityFloor_);

                        yi = N_[i]*W(i)/thermo_.rho()/plasmaConstants::A;

                        if
                        (
                            chemistryPerPass_
                         || (!chemistryPerStep_ && i != lastSolved)
                        )
                        {
                            updateChemistryCollFreq(chemistry);
                        }
                    }
                }
                yt += yi;
            }
        }


        // Species held fixed (speciesSolution false) are part of the gas too:
        // without them the background gas takes their share
        forAll(species(), i)
        {
            if (i != bIndex_ && !speciesSolution_[i])
            {
                yt += N_[i]*W(i)/thermo_.rho()/plasmaConstants::A;
            }
        }

        volScalarField& yBgas = thermo_.composition().Y()[bIndex_];

        yBgas = scalar(1.0) - yt;

        N_[bIndex_] == thermo_.rho()*thermo_.composition().Y(bIndex_)*plasmaConstants::A/W(bIndex_);

        if (chemistryPerPass_)
        {
            updateChemistryCollFreq(chemistry);
        }
    }
    return 0;
}

template<class ThermoType>
bool Foam::mixed<ThermoType>::read()
{
    if (regIOobject::read())
    {
        return true;
    }
    else
    {
        return false;
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
