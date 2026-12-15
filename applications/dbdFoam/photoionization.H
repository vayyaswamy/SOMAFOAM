#ifndef photoionization_H
#define photoionization_H

// Photoionization of O2 in N2-O2 mixtures: Zheleznyak model in Helmholtz form
//     lap(S_j) - (lambda_j pO2)^2 S_j = -A_j pO2^2 I,   Sph = sum_j S_j,
//     I = efficiency*pq/(p + pq)*ne*(k_N2 n_N2 + k_O2 n_O2)
// (Bourdon et al., Plasma Sources Sci. Technol. 16 (2007) 656). The default
// A_j, lambda_j are a four-term refit of the Zheleznyak kernel, within
// 0.74..1.14 of it for 0.1 < pO2 R < 150 Torr cm (the three-term fit of
// Bourdon et al. is 10 times low at 0.1 and up to 1.6 times off above 1).
//
// constant/photoionizationProperties (absent: no photoionization):
//     efficiency      0.075;   // xi nu_u/nu_i
//     quenchingPressure 4000;  // pq [Pa] (30 Torr)
//     oxygenFraction  0.21;
//     ionizationRates ((N2 "file") (O2 "file")); // ln(k [m3/kmol/s]) of Te
//     updateInterval  1;       // steps
//     minIonization   0;       // [1/m3/s], smaller I is set to zero
//     A      (...);  lambda (...);   // optional, cm^-2 Torr^-2 and cm^-1 Torr^-1
// The boundary values of S_j are zero on the walls, zeroGradient elsewhere
// (open boundaries: photons leave freely only as far as the domain is large).

#include "fvCFD.H"
#include "plasmaInterpolateXY.H"
#include "multiSpeciesPlasmaModel.H"
#include "wallFvPatch.H"

namespace Foam
{

class photoionization
{
    const fvMesh& mesh_;
    bool active_;
    scalar eff_, pq_, xO2_, minI_;
    label interval_, lastStep_;
    scalarField A_, L_;
    wordList gas_;
    PtrList<scalarField> Tx_, Ky_;
    PtrList<volScalarField> S_;
    autoPtr<volScalarField> Sph_;

    static scalarField column(const fileName& f, const label c)
    {
        fileName ff(f);
        ff.expand();
        IFstream is(ff);
        List<vector2D> t(is);
        scalarField r(t.size());
        forAll(t, i) { r[i] = (c == 0) ? t[i].x() : t[i].y(); }
        return r;
    }

public:

    photoionization(const fvMesh& mesh)
    :
        mesh_(mesh), active_(false), eff_(0.075), pq_(4000), xO2_(0.21),
        minI_(0), interval_(1), lastStep_(-1)
    {
        IOobject io
        (
            "photoionizationProperties", mesh.time().constant(), mesh,
            IOobject::MUST_READ, IOobject::NO_WRITE
        );
        if (!io.headerOk()) return;

        const IOdictionary dict(io);
        active_ = dict.lookupOrDefault<Switch>("active", true);
        if (!active_) return;

        eff_ = dict.lookupOrDefault<scalar>("efficiency", eff_);
        pq_ = dict.lookupOrDefault<scalar>("quenchingPressure", pq_);
        xO2_ = dict.lookupOrDefault<scalar>("oxygenFraction", xO2_);
        minI_ = dict.lookupOrDefault<scalar>("minIonization", 0);
        interval_ = dict.lookupOrDefault<label>("updateInterval", 1);

        const scalar a0[4] = {2.97622e-4, 1.10373e-2, 3.82189e-1, 5.08978};
        const scalar l0[4] = {0.05897, 0.19331, 0.97666, 5.26544};
        scalarField A(4), L(4);
        forAll(A, i) { A[i] = a0[i]; L[i] = l0[i]; }
        A_ = dict.lookupOrDefault<scalarField>("A", A);
        L_ = dict.lookupOrDefault<scalarField>("lambda", L);

        const List<Tuple2<word, fileName> > rates(dict.lookup("ionizationRates"));
        gas_.setSize(rates.size());
        Tx_.setSize(rates.size());
        Ky_.setSize(rates.size());
        forAll(rates, i)
        {
            gas_[i] = rates[i].first();
            Tx_.set(i, new scalarField(column(rates[i].second(), 0)));
            Ky_.set(i, new scalarField(column(rates[i].second(), 1)));
        }

        wordList bt(mesh.boundary().size(), zeroGradientFvPatchScalarField::typeName);
        forAll(mesh.boundary(), p)
        {
            const fvPatch& fp = mesh.boundary()[p];
            if (polyPatch::constraintType(fp.type())) { bt[p] = fp.type(); }
            else if
            (
                isA<wallFvPatch>(fp) || fp.type() == "regionCouple"
            )
            {
                bt[p] = fixedValueFvPatchScalarField::typeName;
            }
        }

        S_.setSize(A_.size());
        forAll(S_, j)
        {
            S_.set(j, new volScalarField
            (
                IOobject("photoS" + Foam::name(j + 1), mesh.time().timeName(), mesh,
                    IOobject::READ_IF_PRESENT, IOobject::AUTO_WRITE),
                mesh, dimensionedScalar("0", dimless, 0.0), bt
            ));
        }
        Sph_.reset(new volScalarField
        (
            IOobject("Sph", mesh.time().timeName(), mesh,
                IOobject::NO_READ, IOobject::AUTO_WRITE),
            mesh, dimensionedScalar("0", dimless, 0.0)
        ));

        Info<< "Photoionization: " << A_.size() << " Helmholtz terms, efficiency "
            << eff_ << ", quenching pressure " << pq_ << " Pa, O2 fraction "
            << xO2_ << endl;
    }

    //- Solve with the state of the start of the step, once per step. The
    //  source is explicit (one step late), so its time error is first order.
    //  Called before the step snapshot, so that a rejected step restores
    //  the source of its start.
    void correct
    (
        const multiSpeciesPlasmaModel& mspm,
        const volScalarField& Te,
        const volScalarField& p
    )
    {
        if (!active_) return;

        const label step = mesh_.time().timeIndex();
        if (lastStep_ >= 0 && step - lastStep_ < interval_) return;
        lastStep_ = step;

        const scalar pPa = gAverage(p.internalField());
        const scalar pO2 = xO2_*pPa/133.322368;        // Torr
        const scalar fq = pq_/(pPa + pq_);

        volScalarField I
        (
            IOobject("photoI", mesh_.time().timeName(), mesh_),
            mesh_, dimensionedScalar("0", dimless, 0.0)
        );
        scalarField& If = I.internalField();
        const scalarField& ne = mspm.N("electron").internalField();
        const scalarField& TeI = Te.internalField();

        forAll(gas_, g)
        {
            const scalarField& ng = mspm.N(gas_[g]).internalField();
            forAll(If, c)
            {
                const scalar lnk = plasmaInterpolateXY
                    (TeI[c], Tx_[g], Ky_[g]);
                If[c] += ne[c]*ng[c]*Foam::exp(lnk)/6.02214e26;
            }
        }
        forAll(If, c) { If[c] = (If[c] > minI_) ? eff_*fq*If[c] : 0; }

        scalarField tot(mesh_.nCells(), 0.0);
        forAll(S_, j)
        {
            const scalar k2 = sqr(L_[j]*pO2*100);       // 1/m2
            const scalar a2 = A_[j]*sqr(pO2)*1e4;       // 1/m2

            fvScalarMatrix SEqn
            (
                fvm::laplacian(S_[j]) - fvm::Sp(dimensionedScalar("k2", dimless, k2), S_[j])
             == -a2*I
            );
            SEqn.solve(mesh_.solutionDict().solver("Sph"));
            tot += S_[j].internalField();
        }
        Sph_().internalField() = max(tot, scalar(0));
        Sph_().correctBoundaryConditions();

        Info<< "Photoionization: max I " << gMax(If) << ", max Sph "
            << gMax(Sph_().internalField()) << " 1/m3/s" << endl;
    }
};

} // End namespace Foam

#endif
