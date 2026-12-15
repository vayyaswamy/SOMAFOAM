

    // Once per step, from the state of its start (solvers that declare photo)
#ifdef SOMAFOAM_PHOTOIONIZATION
    photo.correct(mspm(), thermo.Te(), thermo.p());
#endif

    ionFlux = mspm().totalIonFlux();
    mspm().correct(Y, E, chemistry, fields);


    kappa_e = mspm().electronConductivity(chemistry);


    if (!gasThermoFixed)
    {
        thermo.correct();

        // With a gas flow its continuity equation sets the density
        if (!flowOn)
        {
            rho = thermo.rho();
        }
    }

    gradTe = mspm().gradTe();


    pem.icorrect(chemistry);
    mspm().limitField(thermo.Tion());

    Info << "About to gcorrect " << endl;

    pem.gcorrect(chemistry, E);
    mspm().limitField(thermo.T());


    Jnet = mspm().netChargeFlux();

    // Compute total current density (conduction + displacement) in plasma region
    Jtot = Jnet + eps*(E - E.oldTime())/runTime.deltaT().value();

    if (emcModelRef == "power")
    {
        ddtE = fvc::ddt(E);
    }
