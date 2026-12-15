// Power dissipated in the gas in the step: conduction current of each face
// (species equations) times the potential difference across it, with the
// mean of the potentials at the start and the end of the step. No
// displacement current, so no reactive power.
{
    const volScalarField PhiMid("PhiMid", 0.5*(Phi + PhiPower));
    const surfaceScalarField IcP(mspm().netChargeFaceFlux());

    const unallocLabelList& own = mesh.owner();
    const unallocLabelList& nei = mesh.neighbour();
    const scalarField& PhiI = PhiMid.internalField();

    scalar P = 0;

    forAll(own, facei)
    {
        P += IcP.internalField()[facei]*(PhiI[own[facei]] - PhiI[nei[facei]]);
    }

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        const unallocLabelList& fc = p.faceCells();
        const scalarField& Icp = IcP.boundaryField()[patchi];

        // On a processor patch the patch value is that of the cell of the
        // other side, and both sides add the face
        const scalar w = p.type() == "processor" ? 0.5 : 1.0;

        // Mean of the boundary values, not evaluated on PhiMid
        forAll(Icp, k)
        {
            const scalar PhiB =
                0.5*(Phi.boundaryField()[patchi][k]
              + PhiPower.boundaryField()[patchi][k]);

            P += w*Icp[k]*(PhiI[fc[k]] - PhiB);
        }
    }

    reduce(P, sumOp<scalar>());

    plasmaPower.set("power", P);

    if (plasmaPowerFile.valid())
    {
        plasmaPowerFile()
            << runTime.value() << tab << runTime.deltaTValue() << tab << P
            << endl;
    }

    PhiPower.internalField() = Phi.internalField();

    forAll(PhiPower.boundaryField(), patchi)
    {
        PhiPower.boundaryField()[patchi] == Phi.boundaryField()[patchi];
    }
}
