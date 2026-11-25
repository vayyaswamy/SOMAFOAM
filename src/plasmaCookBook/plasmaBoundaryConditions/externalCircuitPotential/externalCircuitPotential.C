/*---------------------------------------------------------------------------*\
Copyright (C) 2018 by the LUEUR authors

License
This project is licensed under The 3-Clause BSD License. For further information
look for license file include with distribution.

\*---------------------------------------------------------------------------*/

#include "externalCircuitPotential.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "mathematicalConstants.H"
#include "foamTime.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "OSspecific.H"
#include "Switch.H"

#include <fstream>
#include <iomanip>
#include <cmath>
#include <sstream>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::externalCircuitPotential::externalCircuitPotential
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    amplitude_(p.size(), 0),
    modelName_("directCurrent"),
    frequency_(0.0),
    harmonics_(0),
    bias_(0.0),
    R_(0.0),
    C_(1e20),
    rampTime_(0),
    gapCapacitance_(0),
    QC_(0),
    Qe_(0),
    I_(0),
    timeIndex_(-1),
    QeSet_(false),
    lastPhiP_(GREAT),
    perturbation_(),
    log_(false),
    L_(0),
    Cm_(0),
    Cp_(0),
    vm_(0),
    Vn_(0),
    IL_(0),
    pulse_()
{}


Foam::externalCircuitPotential::externalCircuitPotential
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF),
    amplitude_("amplitude", dict, p.size()),
    modelName_(dict.lookupOrDefault<word>("model", "directCurrent")),
    frequency_(dict.lookupOrDefault<scalar>("frequency", 0.0)),
    harmonics_(dict.lookupOrDefault<List<vector> >("harmonics", List<vector>(0))),
    bias_(dict.lookupOrDefault<scalar>("bias", 0.0)),
    R_(dict.lookupOrDefault<scalar>("R", 0.0)),
    C_(dict.lookupOrDefault<scalar>("C", 1e20)),
    rampTime_(dict.lookupOrDefault<scalar>("rampTime", 0)),
    gapCapacitance_(dict.lookupOrDefault<scalar>("gapCapacitance", 0)),
    QC_(dict.lookupOrDefault<scalar>("QC", 0)),
    Qe_(dict.lookupOrDefault<scalar>("Qe", 0)),
    I_(dict.lookupOrDefault<scalar>("I", 0)),
    timeIndex_(-1),
    QeSet_(dict.found("Qe")),
    lastPhiP_(GREAT),
    perturbation_
    (
        dict.found("perturbation")
      ? dict.subDict("perturbation")
      : dictionary()
    ),
    log_(dict.lookupOrDefault<Switch>("log", false)),
    L_(dict.lookupOrDefault<scalar>("L", 0)),
    Cm_(dict.lookupOrDefault<scalar>("Cm", 0)),
    Cp_(dict.lookupOrDefault<scalar>("Cp", 0)),
    vm_(dict.lookupOrDefault<scalar>("vm", 0)),
    Vn_(dict.lookupOrDefault<scalar>("Vn", 0)),
    IL_(dict.lookupOrDefault<scalar>("IL", I_)),
    pulse_(dict.found("pulse") ? dict.subDict("pulse") : dictionary())
{
    if
    (
        modelName_ != "directCurrent"
     && modelName_ != "sinFrequencyModulated"
     && modelName_ != "cosFrequencyModulated"
    )
    {
        FatalIOErrorIn("externalCircuitPotential", dict)
            << "Unknown model " << modelName_ << "; valid models are "
            << "directCurrent, sinFrequencyModulated and "
            << "cosFrequencyModulated" << exit(FatalIOError);
    }

    if (!perturbation_.empty())
    {
        const word type(perturbation_.lookup("type"));
        const scalar width = perturbation_.lookupOrDefault<scalar>("width", 0);

        if (type != "step" && type != "gaussian" && type != "multisine")
        {
            FatalIOErrorIn("externalCircuitPotential", dict)
                << "Unknown perturbation type " << type << "; valid types "
                << "are step, gaussian and multisine" << exit(FatalIOError);
        }
        if (type == "gaussian" && width <= 0)
        {
            FatalIOErrorIn("externalCircuitPotential", dict)
                << "The gaussian perturbation needs width > 0"
                << exit(FatalIOError);
        }
        if (type == "multisine" && !perturbation_.found("frequencies"))
        {
            FatalIOErrorIn("externalCircuitPotential", dict)
                << "The multisine perturbation needs frequencies"
                << exit(FatalIOError);
        }
        if (modelName_ == "cosFrequencyModulated")
        {
            FatalIOErrorIn("externalCircuitPotential", dict)
                << "A perturbation needs a circuit model (directCurrent or "
                << "sinFrequencyModulated)" << exit(FatalIOError);
        }
    }

    if (L_ < 0 || Cm_ < 0 || Cp_ < 0)
    {
        FatalIOErrorIn("externalCircuitPotential", dict)
            << "Need L, Cm and Cp >= 0" << exit(FatalIOError);
    }
    if (Cp_ > 0 && !dict.found("Vn") && dict.found("value"))
    {
        Vn_ = gAverage(scalarField("value", dict, p.size()));
    }
    if (Cm_ > 0 && R_ <= 0)
    {
        FatalIOErrorIn("externalCircuitPotential", dict)
            << "A shunt capacitor Cm needs a source resistance R > 0"
            << exit(FatalIOError);
    }
    if (modelName_ == "cosFrequencyModulated" && (L_ > 0 || Cm_ > 0 || Cp_ > 0))
    {
        FatalIOErrorIn("externalCircuitPotential", dict)
            << "A matching network needs a circuit model (directCurrent or "
            << "sinFrequencyModulated)" << exit(FatalIOError);
    }
    if (!pulse_.empty())
    {
        const scalar fp = readScalar(pulse_.lookup("frequency"));
        const scalar D = readScalar(pulse_.lookup("duty"));
        const scalar tr = pulse_.lookupOrDefault<scalar>("rise", 0);
        const scalar tf = pulse_.lookupOrDefault<scalar>("fall", 0);
        if (fp <= 0 || D <= 0 || D > 1 || tr < 0 || tf < 0 || tr > D/fp)
        {
            FatalIOErrorIn("externalCircuitPotential", dict)
                << "pulse needs frequency > 0, 0 < duty <= 1, rise and fall "
                << ">= 0 and rise <= duty/frequency" << exit(FatalIOError);
        }
    }
    if (dict.found("value"))
    {
        fvPatchField<scalar>::operator=(scalarField("value", dict, p.size()));
    }
    else
    {
        fvPatchField<scalar>::operator=(patchInternalField());
    }
}


Foam::externalCircuitPotential::externalCircuitPotential
(
    const externalCircuitPotential& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    amplitude_(ptf.amplitude_, mapper),
    modelName_(ptf.modelName_),
    frequency_(ptf.frequency_),
    harmonics_(ptf.harmonics_),
    bias_(ptf.bias_),
    R_(ptf.R_),
    C_(ptf.C_),
    rampTime_(ptf.rampTime_),
    gapCapacitance_(ptf.gapCapacitance_),
    QC_(ptf.QC_),
    Qe_(ptf.Qe_),
    I_(ptf.I_),
    timeIndex_(ptf.timeIndex_),
    QeSet_(ptf.QeSet_),
    lastPhiP_(ptf.lastPhiP_),
    perturbation_(ptf.perturbation_),
    log_(ptf.log_),
    L_(ptf.L_),
    Cm_(ptf.Cm_),
    Cp_(ptf.Cp_),
    vm_(ptf.vm_),
    Vn_(ptf.Vn_),
    IL_(ptf.IL_),
    pulse_(ptf.pulse_)
{}


Foam::externalCircuitPotential::externalCircuitPotential
(
    const externalCircuitPotential& ptf
)
:
    fixedValueFvPatchScalarField(ptf),
    amplitude_(ptf.amplitude_),
    modelName_(ptf.modelName_),
    frequency_(ptf.frequency_),
    harmonics_(ptf.harmonics_),
    bias_(ptf.bias_),
    R_(ptf.R_),
    C_(ptf.C_),
    rampTime_(ptf.rampTime_),
    gapCapacitance_(ptf.gapCapacitance_),
    QC_(ptf.QC_),
    Qe_(ptf.Qe_),
    I_(ptf.I_),
    timeIndex_(ptf.timeIndex_),
    QeSet_(ptf.QeSet_),
    lastPhiP_(ptf.lastPhiP_),
    perturbation_(ptf.perturbation_),
    log_(ptf.log_),
    L_(ptf.L_),
    Cm_(ptf.Cm_),
    Cp_(ptf.Cp_),
    vm_(ptf.vm_),
    Vn_(ptf.Vn_),
    IL_(ptf.IL_),
    pulse_(ptf.pulse_)
{}


Foam::externalCircuitPotential::externalCircuitPotential
(
    const externalCircuitPotential& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF),
    amplitude_(ptf.amplitude_),
    modelName_(ptf.modelName_),
    frequency_(ptf.frequency_),
    harmonics_(ptf.harmonics_),
    bias_(ptf.bias_),
    R_(ptf.R_),
    C_(ptf.C_),
    rampTime_(ptf.rampTime_),
    gapCapacitance_(ptf.gapCapacitance_),
    QC_(ptf.QC_),
    Qe_(ptf.Qe_),
    I_(ptf.I_),
    timeIndex_(ptf.timeIndex_),
    QeSet_(ptf.QeSet_),
    lastPhiP_(ptf.lastPhiP_),
    perturbation_(ptf.perturbation_),
    log_(ptf.log_),
    L_(ptf.L_),
    Cm_(ptf.Cm_),
    Cp_(ptf.Cp_),
    vm_(ptf.vm_),
    Vn_(ptf.Vn_),
    IL_(ptf.IL_),
    pulse_(ptf.pulse_)
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::externalCircuitPotential::electrodeCharge() const
{
    // Q = sum eps dPhi/dn A, n out of the domain: positive on an electrode
    // above the potential of the cells next to it
    const volScalarField& eps =
        db().objectRegistry::lookupObject<volScalarField>("epsilon");

    const scalarField epsP(eps.boundaryField()[patch().index()]);

    return gSum(epsP*snGrad()*patch().magSf());
}


Foam::scalar Foam::externalCircuitPotential::conductionCurrent() const
{
    if (!db().objectRegistry::foundObject<volVectorField>("Jnet"))
    {
        return 0;
    }

    const volVectorField& Jnet =
        db().objectRegistry::lookupObject<volVectorField>("Jnet");

    // From the electrode into the discharge: against the outward normal
    return -gSum(Jnet.boundaryField()[patch().index()] & patch().Sf());
}


Foam::scalar Foam::externalCircuitPotential::gapCapacitance() const
{
    if (gapCapacitance_ > 0)
    {
        return gapCapacitance_;
    }

    const fvMesh& mesh = patch().boundaryMesh().mesh();

    if (mesh.nGeometricD() != 1)
    {
        FatalErrorIn("externalCircuitPotential::gapCapacitance()")
            << "Patch " << patch().name() << ": set gapCapacitance [F], "
            << "the capacitance between the electrode and the other "
            << "electrodes, on a mesh that is not one-dimensional"
            << exit(FatalError);
    }

    // A/sum(dx/eps) along the plasma mesh
    const volScalarField& eps =
        db().objectRegistry::lookupObject<volScalarField>("epsilon");

    const scalar A = gSum(patch().magSf());
    const scalarField& V = mesh.V();

    scalar sumDxEps = 0;
    forAll(V, cellI)
    {
        sumDxEps += V[cellI]/A/eps[cellI];
    }
    reduce(sumDxEps, sumOp<scalar>());

    return A/sumDxEps;
}


Foam::scalar Foam::externalCircuitPotential::sourceVoltage
(
    const scalar t
) const
{
    const scalar a = gAverage(amplitude_);

    if (modelName_ == "directCurrent")
    {
        const scalar ramp =
            (rampTime_ > 0) ? 1 - Foam::exp(-t/rampTime_) : 1;

        return a*ramp*pulseEnvelope(t) + bias_ + perturbationVoltage(t);
    }
    else if (modelName_ == "sinFrequencyModulated")
    {
        const scalar twoPi = 2*mathematicalConstant::pi;
        scalar g = 0;

        if (harmonics_.empty())
        {
            g = Foam::sin(twoPi*frequency_*t);
        }
        else
        {
            forAll(harmonics_, i)
            {
                const vector& h = harmonics_[i];
                g += h.y()*Foam::sin(twoPi*h.x()*frequency_*t + h.z()*twoPi/360.0);
            }
        }

        return a*pulseEnvelope(t)*g + bias_ + perturbationVoltage(t);
    }

    return a*Foam::cos(2*mathematicalConstant::pi*frequency_*t) + bias_;
}


Foam::scalar Foam::externalCircuitPotential::perturbationVoltage
(
    const scalar t
) const
{
    if (perturbation_.empty())
    {
        return 0;
    }

    const word type(perturbation_.lookup("type"));
    const scalar dV = readScalar(perturbation_.lookup("amplitude"));
    const scalar t0 = perturbation_.lookupOrDefault<scalar>("start", 0);
    const scalar w = perturbation_.lookupOrDefault<scalar>("width", 0);

    if (t < t0)
    {
        return 0;
    }

    const scalar tau = t - t0;

    if (type == "step")
    {
        return (w > 0) ? dV*(1 - Foam::exp(-tau/w)) : dV;
    }
    else if (type == "gaussian")
    {
        return dV*Foam::exp(-0.5*sqr((tau - 4*w)/w));
    }

    // multisine with Schroeder phases, ramped up over the width
    const scalarList f(perturbation_.lookup("frequencies"));
    const label N = f.size();
    const scalar pi = mathematicalConstant::pi;

    scalar v = 0;
    forAll(f, k)
    {
        const scalar phase = -pi*k*(k + 1)/N;
        v += Foam::sin(2*pi*f[k]*tau + phase);
    }

    const scalar ramp = (w > 0) ? 1 - Foam::exp(-tau/w) : 1;

    return dV*ramp*v;
}


Foam::scalar Foam::externalCircuitPotential::pulseEnvelope
(
    const scalar t
) const
{
    if (pulse_.empty())
    {
        return 1;
    }

    const scalar start = pulse_.lookupOrDefault<scalar>("start", 0);

    if (t < start)
    {
        return 1;
    }

    const scalar Tp = 1/readScalar(pulse_.lookup("frequency"));
    const scalar Ton = readScalar(pulse_.lookup("duty"))*Tp;
    const scalar tr = pulse_.lookupOrDefault<scalar>("rise", 0);
    const scalar tf = pulse_.lookupOrDefault<scalar>("fall", 0);
    const scalar off = pulse_.lookupOrDefault<scalar>("offLevel", 0);

    const scalar tau = std::fmod(t - start, Tp);

    scalar m = 0;
    if (tau < tr)
    {
        m = tau/tr;
    }
    else if (tau < Ton)
    {
        m = 1;
    }
    else if (tau < Ton + tf)
    {
        m = 1 - (tau - Ton)/tf;
    }

    return off + (1 - off)*m;
}


void Foam::externalCircuitPotential::networkCoeffs
(
    const scalar t,
    const scalar dt,
    scalar& a,
    scalar& b
) const
{
    // Source side: i_s = (Vs - v_m)/R, Cm (v_m - v_m^n)/dt = i_s - I
    const scalar Vs = sourceVoltage(t);

    if (Cm_ > 0)
    {
        const scalar k = Cm_/dt + 1/R_;
        a = (Cm_*vm_/dt + Vs/R_)/k;
        b = 1/k;
    }
    else
    {
        a = Vs;
        b = R_;
    }
}


void Foam::externalCircuitPotential::writeLog
(
    const scalar t,
    const scalar V,
    const scalar Ic
) const
{
    if (!log_)
    {
        return;
    }

    // Collective reductions first, on every processor
    const scalar Vs = sourceVoltage(t);
    const scalar a = gAverage(amplitude_);

    if (!Pstream::master())
    {
        return;
    }

    // Lines are collected in memory and appended to the file in blocks (at
    // the writes of the field, when the buffer is large and at the end), so
    // that a network file system is not opened at every time step
    std::ostringstream line;
    line << std::setprecision(14)
        << t << ' ' << Vs << ' ' << V << ' ' << I_ << ' ' << Ic << ' '
        << QC_ << ' ' << vm_ << ' ' << a << '\n';
    logBuffer_ += line.str();

    if (logBuffer_.size() > 4*1024*1024)
    {
        flushLog();
    }
}


void Foam::externalCircuitPotential::flushLog() const
{
    if (logBuffer_.empty() || !Pstream::master())
    {
        return;
    }

    const Time& runTime = db().time();
    const fileName dir =
        (
            runTime.processorCase()
          ? runTime.path()/".."
          : runTime.path()
        )/"postProcessing";

    if (!isDir(dir))
    {
        mkDir(dir);
    }

    const fileName file = dir/("externalCircuit_" + patch().name() + ".dat");
    const bool header = !isFile(file);

    std::ofstream os(file.c_str(), std::ios::app);

    if (header)
    {
        os << "# t Vs V I Ic QC vm a" << '\n';
    }

    os << logBuffer_;
    logBuffer_.clear();
}


Foam::externalCircuitPotential::~externalCircuitPotential()
{
    flushLog();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::externalCircuitPotential::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const Time& runTime = db().time();
    const scalar t = runTime.value();

    if (modelName_ == "cosFrequencyModulated")
    {
        operator==(sourceVoltage(t));
        fixedValueFvPatchScalarField::updateCoeffs();
        return;
    }

    // Solve the circuit once per Poisson solve: if the field next to the
    // electrode has not changed since the last evaluation in this step, the
    // charge would mix the new patch potential with the old field
    const scalar PhiP = gSum(patchInternalField());

    if (runTime.timeIndex() == timeIndex_ && PhiP == lastPhiP_)
    {
        fixedValueFvPatchScalarField::updateCoeffs();
        return;
    }

    lastPhiP_ = PhiP;

    // Present iterate: potential and charge of the electrode
    const scalar Vstar = gAverage(*this);
    const scalar Qstar = electrodeCharge();

    // First evaluation in a new time step: the field holds the solution of
    // the last step, whose charge and current close that step
    if (runTime.timeIndex() != timeIndex_)
    {
        if (QeSet_ && timeIndex_ >= 0)
        {
            const scalar dt0 = runTime.deltaT0Value();
            const scalar Ic0 = conductionCurrent();
            I_ = (Qstar - Qe_)/dt0 + Ic0;

            // State of the network at the end of the closed step
            IL_ = I_ + Cp_*(Vstar - Vn_)/dt0;
            Vn_ = Vstar;
            QC_ += IL_*dt0;
            scalar a0, b0;
            networkCoeffs(t - dt0, dt0, a0, b0);
            vm_ = a0 - b0*IL_;

            writeLog(t - dt0, Vstar, Ic0);
        }

        Qe_ = Qstar;
        QeSet_ = true;
        timeIndex_ = runTime.timeIndex();
    }

    const scalar dt = runTime.deltaTValue();
    const scalar Cg = gapCapacitance();
    const scalar Ic = conductionCurrent();

    // Backward Euler step of the network: series current
    // I_L = I + Cp (V - V^n)/dt, v_m = a - b I_L, and
    // L (I_L - I_L^n)/dt = v_m - (QC^n + I_L dt)/C - V
    scalar a, b;
    networkCoeffs(t, dt, a, b);

    const scalar Zeff = L_/dt + b + dt/C_;
    const scalar gamma = L_*IL_/dt + a - QC_/C_;

    const scalar V =
        (
            gamma
          - Zeff*((Qstar - Cg*Vstar - Qe_)/dt + Ic - Cp_*Vn_/dt)
        )
       /(1 + Zeff*(Cg + Cp_)/dt);

    // Current of this iterate, for output
    I_ = (Qstar + Cg*(V - Vstar) - Qe_)/dt + Ic;

    operator==(V);

    fixedValueFvPatchScalarField::updateCoeffs();
}


void Foam::externalCircuitPotential::write(Ostream& os) const
{
    flushLog();

    fvPatchScalarField::write(os);
    os.writeKeyword("model") << modelName_ << token::END_STATEMENT << nl;
    amplitude_.writeEntry("amplitude", os);
    os.writeKeyword("frequency") << frequency_ << token::END_STATEMENT << nl;
    if (harmonics_.size())
    {
        os.writeKeyword("harmonics") << harmonics_ << token::END_STATEMENT << nl;
    }
    os.writeKeyword("bias") << bias_ << token::END_STATEMENT << nl;
    os.writeKeyword("R") << R_ << token::END_STATEMENT << nl;
    os.writeKeyword("C") << C_ << token::END_STATEMENT << nl;
    os.writeKeyword("rampTime") << rampTime_ << token::END_STATEMENT << nl;
    if (gapCapacitance_ > 0)
    {
        os.writeKeyword("gapCapacitance")
            << gapCapacitance_ << token::END_STATEMENT << nl;
    }
    if (!perturbation_.empty())
    {
        os << indent << "perturbation";
        perturbation_.write(os, true);
    }
    if (log_)
    {
        os.writeKeyword("log") << Switch(log_) << token::END_STATEMENT << nl;
    }
    if (L_ > 0 || Cm_ > 0 || Cp_ > 0)
    {
        os.writeKeyword("L") << L_ << token::END_STATEMENT << nl;
        os.writeKeyword("Cm") << Cm_ << token::END_STATEMENT << nl;
        os.writeKeyword("Cp") << Cp_ << token::END_STATEMENT << nl;
        os.writeKeyword("vm") << vm_ << token::END_STATEMENT << nl;
        os.writeKeyword("IL") << IL_ << token::END_STATEMENT << nl;
        os.writeKeyword("Vn") << Vn_ << token::END_STATEMENT << nl;
    }
    if (!pulse_.empty())
    {
        os << indent << "pulse";
        pulse_.write(os, true);
    }
    os.writeKeyword("QC") << QC_ << token::END_STATEMENT << nl;
    os.writeKeyword("Qe") << Qe_ << token::END_STATEMENT << nl;
    os.writeKeyword("I") << I_ << token::END_STATEMENT << nl;
    writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField(fvPatchScalarField, externalCircuitPotential);
}

// ************************************************************************* //
