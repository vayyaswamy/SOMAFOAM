{
    forAll(dielectricRegions, i)
    {

        label patchID = mesh.boundaryMesh().findPatchID(rp.dielectricRegionNames()[i]);

        surfC.boundaryField()[patchID] = surfC.oldTime().boundaryField()[patchID] + (Jnet.boundaryField()[patchID] & mesh.Sf().boundaryField()[patchID]) / mesh.magSf().boundaryField()[patchID] *runTime.deltaT().value();


    }
}


// Lossy dielectrics: charge moved by conduction inside each dielectric over the step,
// recomputed from the old time at every outer iteration with the latest potential
if (anyLossy)
{
    const scalar dtL = runTime.deltaT().value();

    forAll(dielectricRegions, i)
    {
        if (!lossyD[i]) continue;

        const fvMesh& dm = dielectricRegions[i];
        const scalarField& sg = sigmaD[i].internalField();
        const scalarField& ph = PhiD[i].internalField();
        scalarField dq(dm.nCells(), 0.0);

        const unallocLabelList& own = dm.owner();
        const unallocLabelList& nei = dm.neighbour();
        const scalarField& dc = dm.deltaCoeffs().internalField();
        const scalarField& msf = dm.magSf().internalField();

        forAll(own, f)
        {
            const scalar a = sg[own[f]], b = sg[nei[f]];
            const scalar sf = (a + b > 0) ? 2*a*b/(a + b) : 0.0;
            const scalar fl = sf*(ph[nei[f]] - ph[own[f]])*dc[f]*msf[f]*dtL;
            dq[own[f]] += fl;
            dq[nei[f]] -= fl;
        }

        const label plasmaPatch = mesh.boundaryMesh().findPatchID(rp.dielectricRegionNames()[i]);

        forAll(dm.boundary(), pi)
        {
            const fvPatch& p = dm.boundary()[pi];
            if (!p.size()) continue;

            const unallocLabelList& fc = p.faceCells();
            const scalarField& pf = PhiD[i].boundaryField()[pi];
            const scalarField pdc(p.deltaCoeffs());
            const scalarField& pms = p.magSf();
            const bool iface = (PhiD[i].boundaryField()[pi].type() == "coupledPotential");

            if (iface && plasmaPatch >= 0 && surfC.boundaryField()[plasmaPatch].size() != p.size())
            {
                FatalErrorIn("surfaceCharge.H") << "interface face counts differ" << exit(FatalError);
            }

            forAll(fc, k)
            {
                const scalar fl = sg[fc[k]]*(pf[k] - ph[fc[k]])*pdc[k]*pms[k]*dtL;
                dq[fc[k]] += fl;

                if (iface && plasmaPatch >= 0)
                {
                    surfC.boundaryField()[plasmaPatch][k] -= fl/pms[k];
                }
            }
        }

        scalarField& rr = rhoD[i].internalField();
        const scalarField& r0 = rhoD[i].oldTime().internalField();
        const scalarField& vv = dm.V();
        forAll(rr, c) { rr[c] = r0[c] + dq[c]/vv[c]; }
    }
}
