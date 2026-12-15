// Phase-resolved replay: write a complete restart set at the end of a replayed cycle.
// Each runTime++ in the replay resets the write flag, so the solver's own write block never
// sees a write time crossed inside a replay. This file writes the same fields as that block,
// for both solution domains: the auto-written fields (writeNow), Te, T, Tion, p, Phi, eps and
// surfC where they exist, every species density with its boundary conditions, and all fields
// of the other mesh regions (the dielectrics). It is called only at a period boundary, after
// the end-of-record state has been restored, so the written state is a clean restart point.
{
    runTime.writeNow();
    thermo.Te().write();
    thermo.T().write();
    thermo.Tion().write();
    thermo.p().write();
    Phi.write();
    {
        const char* extra[] = {"eps", "epsilon", "surfC"};
        for (int j = 0; j < 3; j++)
        {
            if (mesh.foundObject<volScalarField>(extra[j]))
            {
                mesh.lookupObject<volScalarField>(extra[j]).write();
            }
        }
    }
    forAll(composition.Y(), i)
    {
        volScalarField specN
        (
            IOobject(composition.species()[i], runTime.timeName(), mesh),
            mspm().N(i)
        );
        specN.write();
    }
    {
        HashTable<const fvMesh*> meshes = runTime.lookupClass<fvMesh>();
        forAllConstIter(HashTable<const fvMesh*>, meshes, mIter)
        {
            const fvMesh& m = *mIter();
            if (&m == &mesh) { continue; }
            HashTable<const volScalarField*> sf = m.lookupClass<volScalarField>();
            forAllConstIter(HashTable<const volScalarField*>, sf, it)
            {
                { const word& n = it()->name(); if (n.size() < 2 || n.substr(n.size() - 2) != "_0") { it()->write(); } }
            }
            HashTable<const volVectorField*> vf = m.lookupClass<volVectorField>();
            forAllConstIter(HashTable<const volVectorField*>, vf, it)
            {
                { const word& n = it()->name(); if (n.size() < 2 || n.substr(n.size() - 2) != "_0") { it()->write(); } }
            }
        }
    }
    Info<< "replay: wrote the state at " << runTime.timeName() << endl;
}
