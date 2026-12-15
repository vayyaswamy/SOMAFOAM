/*---------------------------------------------------------------------------*\
Copyright (C) 2018 by the LUEUR authors

License
This project is licensed under The 3-Clause BSD License. For further information
look for license file include with distribution.

\*---------------------------------------------------------------------------*/

#include "rfPowerElectrodePI.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "mathematicalConstants.H"
#include "foamTime.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "IOdictionary.H"
#include "Switch.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::rfPowerElectrodePI::rfPowerElectrodePI
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    frequency_(0),
    power_(0),
    powerTable_(0),
    powerRepeat_(false),
    tracking_("feedback"),
    waveform_("sine"),
    harmonics_(0),
    waveformTable_(0),
    amplitudeMax_(GREAT),
    updateCycles_(5),
    relaxation_(0.3),
    maxChange_(0.1),
    blockingCapacitor_("ideal"),
    capacitance_(1e-12),
    area_(-1),
    powerSource_("electrode"),
    derivativeGain_(0),
    previousPower_(-1),
    amplitude_(0),
    bias_(0),
    charge_(0),
    lastVoltage_(0),
    cycle_(-1),
    cycleTime_(0),
    cycleCharge_(0),
    cycleEnergy_(0),
    updatePeriods_(0),
    updateTime_(0),
    updateEnergy_(0),
    updateTarget_(0),
    currentTarget_(-1),
    learned_(0),
    gain_(1),
    exponent_(0),
    lastAmplitude_(0),
    lastPower_(0),
    learningRelaxation_(0.8),
    gainRelaxation_(0.1),
    curTimeIndex_(-1),
    piMemory_(1),
    piSensitivity_(10),
    piPole_(0.6),
    piForgetting_(0.8),
    piSensitivityMin_(0.5),
    piSensitivityMax_(100),
    piBreakdownFraction_(1e-9),
    piCount_(0),
    piLnP_(0),
    piDLnP_(0),
    piDu_(0),
    piError_(0),
    piNum_(0),
    piDen_(0),
    piB_(10)
{}


Foam::rfPowerElectrodePI::rfPowerElectrodePI
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF),
    frequency_(readScalar(dict.lookup("frequency"))),
    power_(dict.lookupOrDefault<scalar>("power", 0)),
    powerTable_(0),
    powerRepeat_(dict.lookupOrDefault<Switch>("powerRepeat", false)),
    tracking_(dict.lookupOrDefault<word>("tracking", "feedback")),
    waveform_(dict.lookupOrDefault<word>("waveform", "sine")),
    harmonics_(0),
    waveformTable_(0),
    amplitudeMax_(dict.lookupOrDefault<scalar>("amplitudeMax", GREAT)),
    updateCycles_(dict.lookupOrDefault<label>("updateCycles", 5)),
    relaxation_(dict.lookupOrDefault<scalar>("relaxation", 0.3)),
    maxChange_(dict.lookupOrDefault<scalar>("maxChange", 0.1)),
    blockingCapacitor_(dict.lookupOrDefault<word>("blockingCapacitor", "ideal")),
    capacitance_(dict.lookupOrDefault<scalar>("capacitance", 1e-12)),
    area_(dict.lookupOrDefault<scalar>("area", -1)),
    powerSource_(dict.lookupOrDefault<word>("powerSource", "electrode")),
    derivativeGain_(dict.lookupOrDefault<scalar>("derivativeGain", 0)),
    previousPower_(dict.lookupOrDefault<scalar>("previousPower", -1)),
    amplitude_(readScalar(dict.lookup("amplitude"))),
    bias_(dict.lookupOrDefault<scalar>("bias", 0)),
    charge_(dict.lookupOrDefault<scalar>("charge", 0)),
    lastVoltage_(dict.lookupOrDefault<scalar>("lastVoltage", 0)),
    cycle_(dict.lookupOrDefault<label>("cycle", -1)),
    cycleTime_(dict.lookupOrDefault<scalar>("cycleTime", 0)),
    cycleCharge_(dict.lookupOrDefault<scalar>("cycleCharge", 0)),
    cycleEnergy_(dict.lookupOrDefault<scalar>("cycleEnergy", 0)),
    updatePeriods_(dict.lookupOrDefault<label>("updatePeriods", 0)),
    updateTime_(dict.lookupOrDefault<scalar>("updateTime", 0)),
    updateEnergy_(dict.lookupOrDefault<scalar>("updateEnergy", 0)),
    updateTarget_(dict.lookupOrDefault<scalar>("updateTarget", 0)),
    currentTarget_(dict.lookupOrDefault<scalar>("currentTarget", -1)),
    learned_(0),
    gain_(dict.lookupOrDefault<scalar>("gain", 1)),
    exponent_(0),
    lastAmplitude_(0),
    lastPower_(0),
    learningRelaxation_(dict.lookupOrDefault<scalar>("learningRelaxation", 0.8)),
    gainRelaxation_(dict.lookupOrDefault<scalar>("gainRelaxation", 0.1)),
    curTimeIndex_(-1),
    piMemory_(dict.lookupOrDefault<scalar>("plantMemory", 1)),
    piSensitivity_(dict.lookupOrDefault<scalar>("sensitivity", 10)),
    piPole_(dict.lookupOrDefault<scalar>("pole", 0.6)),
    piForgetting_(dict.lookupOrDefault<scalar>("forgetting", 0.8)),
    piSensitivityMin_(dict.lookupOrDefault<scalar>("sensitivityMin", 0.5)),
    piSensitivityMax_(dict.lookupOrDefault<scalar>("sensitivityMax", 100)),
    piBreakdownFraction_
    (
        dict.lookupOrDefault<scalar>("breakdownFraction", 1e-9)
    ),
    piCount_(dict.lookupOrDefault<label>("piCount", 0)),
    piLnP_(dict.lookupOrDefault<scalar>("piLnP", 0)),
    piDLnP_(dict.lookupOrDefault<scalar>("piDLnP", 0)),
    piDu_(dict.lookupOrDefault<scalar>("piDu", 0)),
    piError_(dict.lookupOrDefault<scalar>("piError", 0)),
    piNum_(dict.lookupOrDefault<scalar>("piNum", 0)),
    piDen_(dict.lookupOrDefault<scalar>("piDen", 0)),
    piB_(dict.lookupOrDefault<scalar>("piSensitivity", piSensitivity_))
{
    if (dict.found("powerTable"))
    {
        dict.lookup("powerTable") >> powerTable_;
    }

    if (dict.found("harmonics"))
    {
        dict.lookup("harmonics") >> harmonics_;
    }

    if (dict.found("waveformTable"))
    {
        dict.lookup("waveformTable") >> waveformTable_;
    }

    if (dict.found("learned"))
    {
        dict.lookup("learned") >> learned_;
    }

    if (dict.found("exponent"))
    {
        dict.lookup("exponent") >> exponent_;
        dict.lookup("lastAmplitude") >> lastAmplitude_;
        dict.lookup("lastPower") >> lastPower_;
    }

    if
    (
        (waveform_ != "sine" && waveform_ != "harmonics" && waveform_ != "table")
     || (waveform_ == "harmonics" && harmonics_.empty())
     || (waveform_ == "table" && waveformTable_.size() < 2)
    )
    {
        FatalIOErrorIn
        (
            "rfPowerElectrodePI::rfPowerElectrodePI(...)",
            dict
        )   << "waveform must be sine, harmonics (with the entry harmonics)"
            << " or table (with the entry waveformTable)"
            << exit(FatalIOError);
    }

    if
    (
        (
            tracking_ != "feedback" && tracking_ != "learning"
         && tracking_ != "pi"
        )
     || (
            tracking_ == "learning"
         && (
                !powerRepeat_
             || powerTable_.size() < 2
             || mag(powerTable_[0].first()) > SMALL
            )
        )
     || (powerTable_.empty() && power_ <= 0)
    )
    {
        FatalIOErrorIn
        (
            "rfPowerElectrodePI::rfPowerElectrodePI(...)",
            dict
        )   << "Need power > 0 or a powerTable; tracking must be feedback,"
            << " learning or pi, and learning needs a powerTable that starts"
            << " at time 0, with powerRepeat yes"
            << exit(FatalIOError);
    }

    if (tracking_ == "learning" && learned_.empty())
    {
        // One amplitude per period of the table, started from the
        // amplitude given for the largest power of the table
        const scalar tablePeriod = powerTable_[powerTable_.size() - 1].first();

        const label nPeriods = max(1, label(tablePeriod*frequency_ + 0.5));

        scalar maxPower = SMALL;

        forAll(powerTable_, i)
        {
            maxPower = max(maxPower, powerTable_[i].second());
        }

        learned_.setSize(nPeriods);

        forAll(learned_, i)
        {
            learned_[i] =
                amplitude_
               *Foam::sqrt
                (
                    max(targetPower((i + 0.5)/frequency_), scalar(0))/maxPower
                );
        }
    }

    if (tracking_ == "learning" && exponent_.size() != learned_.size())
    {
        exponent_.setSize(learned_.size());
        exponent_ = 2.0;

        lastAmplitude_.setSize(learned_.size());
        lastAmplitude_ = 0.0;

        lastPower_.setSize(learned_.size());
        lastPower_ = 0.0;
    }

    if
    (
        learningRelaxation_ <= 0 || learningRelaxation_ > 1
     || gainRelaxation_ < 0 || gainRelaxation_ > 1
    )
    {
        FatalIOErrorIn
        (
            "rfPowerElectrodePI::rfPowerElectrodePI(...)",
            dict
        )   << "Need 0 < learningRelaxation <= 1 and"
            << " 0 <= gainRelaxation <= 1" << exit(FatalIOError);
    }

    if
    (
        piMemory_ < 0 || piMemory_ > 1
     || piPole_ < 0 || piPole_ >= 1
     || piForgetting_ < 0 || piForgetting_ >= 1
     || piSensitivityMin_ <= 0 || piSensitivityMax_ < piSensitivityMin_
     || piSensitivity_ < piSensitivityMin_ || piSensitivity_ > piSensitivityMax_
    )
    {
        FatalIOErrorIn
        (
            "rfPowerElectrodePI::rfPowerElectrodePI(...)",
            dict
        )   << "Need 0 <= plantMemory <= 1, 0 <= pole < 1,"
            << " 0 <= forgetting < 1 and"
            << " 0 < sensitivityMin <= sensitivity <= sensitivityMax"
            << exit(FatalIOError);
    }

    if
    (
        (powerSource_ != "electrode" && powerSource_ != "volume")
     || (powerSource_ == "volume" && blockingCapacitor_ != "none")
     || derivativeGain_ < 0
    )
    {
        FatalIOErrorIn
        (
            "rfPowerElectrodePI::rfPowerElectrodePI(...)",
            dict
        )   << "powerSource must be electrode or volume (volume needs"
            << " blockingCapacitor none) and derivativeGain >= 0"
            << exit(FatalIOError);
    }

    if
    (
        blockingCapacitor_ != "ideal"
     && blockingCapacitor_ != "physical"
     && blockingCapacitor_ != "none"
    )
    {
        FatalIOErrorIn
        (
            "rfPowerElectrodePI::rfPowerElectrodePI(...)",
            dict
        )   << "Unknown blockingCapacitor " << blockingCapacitor_
            << "; valid entries are ideal, physical and none"
            << exit(FatalIOError);
    }

    if
    (
        frequency_ <= 0 || updateCycles_ < 1
     || relaxation_ <= 0 || relaxation_ > 1 || maxChange_ <= 0
     || capacitance_ <= 0
    )
    {
        FatalIOErrorIn
        (
            "rfPowerElectrodePI::rfPowerElectrodePI(...)",
            dict
        )   << "Need frequency > 0, updateCycles >= 1,"
            << " 0 < relaxation <= 1, maxChange > 0 and capacitance > 0"
            << exit(FatalIOError);
    }

    if (dict.found("value"))
    {
        fvPatchField<scalar>::operator=
        (
            scalarField("value", dict, p.size())
        );
    }
    else
    {
        fvPatchField<scalar>::operator=(bias_);
    }
}


Foam::rfPowerElectrodePI::rfPowerElectrodePI
(
    const rfPowerElectrodePI& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    frequency_(ptf.frequency_),
    power_(ptf.power_),
    powerTable_(ptf.powerTable_),
    powerRepeat_(ptf.powerRepeat_),
    tracking_(ptf.tracking_),
    waveform_(ptf.waveform_),
    harmonics_(ptf.harmonics_),
    waveformTable_(ptf.waveformTable_),
    amplitudeMax_(ptf.amplitudeMax_),
    updateCycles_(ptf.updateCycles_),
    relaxation_(ptf.relaxation_),
    maxChange_(ptf.maxChange_),
    blockingCapacitor_(ptf.blockingCapacitor_),
    capacitance_(ptf.capacitance_),
    area_(ptf.area_),
    powerSource_(ptf.powerSource_),
    derivativeGain_(ptf.derivativeGain_),
    previousPower_(ptf.previousPower_),
    amplitude_(ptf.amplitude_),
    bias_(ptf.bias_),
    charge_(ptf.charge_),
    lastVoltage_(ptf.lastVoltage_),
    cycle_(ptf.cycle_),
    cycleTime_(ptf.cycleTime_),
    cycleCharge_(ptf.cycleCharge_),
    cycleEnergy_(ptf.cycleEnergy_),
    updatePeriods_(ptf.updatePeriods_),
    updateTime_(ptf.updateTime_),
    updateEnergy_(ptf.updateEnergy_),
    updateTarget_(ptf.updateTarget_),
    currentTarget_(ptf.currentTarget_),
    learned_(ptf.learned_),
    gain_(ptf.gain_),
    exponent_(ptf.exponent_),
    lastAmplitude_(ptf.lastAmplitude_),
    lastPower_(ptf.lastPower_),
    learningRelaxation_(ptf.learningRelaxation_),
    gainRelaxation_(ptf.gainRelaxation_),
    curTimeIndex_(ptf.curTimeIndex_),
    piMemory_(ptf.piMemory_),
    piSensitivity_(ptf.piSensitivity_),
    piPole_(ptf.piPole_),
    piForgetting_(ptf.piForgetting_),
    piSensitivityMin_(ptf.piSensitivityMin_),
    piSensitivityMax_(ptf.piSensitivityMax_),
    piBreakdownFraction_(ptf.piBreakdownFraction_),
    piCount_(ptf.piCount_),
    piLnP_(ptf.piLnP_),
    piDLnP_(ptf.piDLnP_),
    piDu_(ptf.piDu_),
    piError_(ptf.piError_),
    piNum_(ptf.piNum_),
    piDen_(ptf.piDen_),
    piB_(ptf.piB_)
{}


Foam::rfPowerElectrodePI::rfPowerElectrodePI(const rfPowerElectrodePI& ptf)
:
    fixedValueFvPatchScalarField(ptf),
    frequency_(ptf.frequency_),
    power_(ptf.power_),
    powerTable_(ptf.powerTable_),
    powerRepeat_(ptf.powerRepeat_),
    tracking_(ptf.tracking_),
    waveform_(ptf.waveform_),
    harmonics_(ptf.harmonics_),
    waveformTable_(ptf.waveformTable_),
    amplitudeMax_(ptf.amplitudeMax_),
    updateCycles_(ptf.updateCycles_),
    relaxation_(ptf.relaxation_),
    maxChange_(ptf.maxChange_),
    blockingCapacitor_(ptf.blockingCapacitor_),
    capacitance_(ptf.capacitance_),
    area_(ptf.area_),
    powerSource_(ptf.powerSource_),
    derivativeGain_(ptf.derivativeGain_),
    previousPower_(ptf.previousPower_),
    amplitude_(ptf.amplitude_),
    bias_(ptf.bias_),
    charge_(ptf.charge_),
    lastVoltage_(ptf.lastVoltage_),
    cycle_(ptf.cycle_),
    cycleTime_(ptf.cycleTime_),
    cycleCharge_(ptf.cycleCharge_),
    cycleEnergy_(ptf.cycleEnergy_),
    updatePeriods_(ptf.updatePeriods_),
    updateTime_(ptf.updateTime_),
    updateEnergy_(ptf.updateEnergy_),
    updateTarget_(ptf.updateTarget_),
    currentTarget_(ptf.currentTarget_),
    learned_(ptf.learned_),
    gain_(ptf.gain_),
    exponent_(ptf.exponent_),
    lastAmplitude_(ptf.lastAmplitude_),
    lastPower_(ptf.lastPower_),
    learningRelaxation_(ptf.learningRelaxation_),
    gainRelaxation_(ptf.gainRelaxation_),
    curTimeIndex_(ptf.curTimeIndex_),
    piMemory_(ptf.piMemory_),
    piSensitivity_(ptf.piSensitivity_),
    piPole_(ptf.piPole_),
    piForgetting_(ptf.piForgetting_),
    piSensitivityMin_(ptf.piSensitivityMin_),
    piSensitivityMax_(ptf.piSensitivityMax_),
    piBreakdownFraction_(ptf.piBreakdownFraction_),
    piCount_(ptf.piCount_),
    piLnP_(ptf.piLnP_),
    piDLnP_(ptf.piDLnP_),
    piDu_(ptf.piDu_),
    piError_(ptf.piError_),
    piNum_(ptf.piNum_),
    piDen_(ptf.piDen_),
    piB_(ptf.piB_)
{}


Foam::rfPowerElectrodePI::rfPowerElectrodePI
(
    const rfPowerElectrodePI& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF),
    frequency_(ptf.frequency_),
    power_(ptf.power_),
    powerTable_(ptf.powerTable_),
    powerRepeat_(ptf.powerRepeat_),
    tracking_(ptf.tracking_),
    waveform_(ptf.waveform_),
    harmonics_(ptf.harmonics_),
    waveformTable_(ptf.waveformTable_),
    amplitudeMax_(ptf.amplitudeMax_),
    updateCycles_(ptf.updateCycles_),
    relaxation_(ptf.relaxation_),
    maxChange_(ptf.maxChange_),
    blockingCapacitor_(ptf.blockingCapacitor_),
    capacitance_(ptf.capacitance_),
    area_(ptf.area_),
    powerSource_(ptf.powerSource_),
    derivativeGain_(ptf.derivativeGain_),
    previousPower_(ptf.previousPower_),
    amplitude_(ptf.amplitude_),
    bias_(ptf.bias_),
    charge_(ptf.charge_),
    lastVoltage_(ptf.lastVoltage_),
    cycle_(ptf.cycle_),
    cycleTime_(ptf.cycleTime_),
    cycleCharge_(ptf.cycleCharge_),
    cycleEnergy_(ptf.cycleEnergy_),
    updatePeriods_(ptf.updatePeriods_),
    updateTime_(ptf.updateTime_),
    updateEnergy_(ptf.updateEnergy_),
    updateTarget_(ptf.updateTarget_),
    currentTarget_(ptf.currentTarget_),
    learned_(ptf.learned_),
    gain_(ptf.gain_),
    exponent_(ptf.exponent_),
    lastAmplitude_(ptf.lastAmplitude_),
    lastPower_(ptf.lastPower_),
    learningRelaxation_(ptf.learningRelaxation_),
    gainRelaxation_(ptf.gainRelaxation_),
    curTimeIndex_(ptf.curTimeIndex_),
    piMemory_(ptf.piMemory_),
    piSensitivity_(ptf.piSensitivity_),
    piPole_(ptf.piPole_),
    piForgetting_(ptf.piForgetting_),
    piSensitivityMin_(ptf.piSensitivityMin_),
    piSensitivityMax_(ptf.piSensitivityMax_),
    piBreakdownFraction_(ptf.piBreakdownFraction_),
    piCount_(ptf.piCount_),
    piLnP_(ptf.piLnP_),
    piDLnP_(ptf.piDLnP_),
    piDu_(ptf.piDu_),
    piError_(ptf.piError_),
    piNum_(ptf.piNum_),
    piDen_(ptf.piDen_),
    piB_(ptf.piB_)
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::rfPowerElectrodePI::advance()
{
    const Time& runTime = this->db().time();

    // The current and the voltage of the time step that has just been
    // completed: Jtot was evaluated at its end, with the voltage lastVoltage
    const scalar tLast = runTime.value() - runTime.deltaT().value();
    const scalar dtLast = runTime.deltaT0().value();

    if (cycle_ < 0)
    {
        // First call: nothing to add yet
        cycle_ = label(floor(tLast*frequency_ + 1e-9));
        currentTarget_ = targetPower((cycle_ + 0.5)/frequency_);

        if (tracking_ == "learning")
        {
            amplitude_ =
                min(gain_*learned_[cycle_ % learned_.size()], amplitudeMax_);
        }

        return;
    }

    const bool volumePower = powerSource_ == "volume";

    scalar scale = 1;

    if (area_ > 0)
    {
        scale = area_/gSum(patch().magSf());
    }

    // Total current from the electrode into the plasma
    scalar current = 0;

    if (!volumePower)
    {
        const volVectorField& Jtot =
            db().objectRegistry::lookupObject<volVectorField>("Jtot");

        current =
            -scale*gSum(Jtot.boundaryField()[patch().index()] & patch().Sf());
    }

    cycleTime_ += dtLast;
    cycleCharge_ += current*dtLast;
    if (volumePower)
    {
        // Set by somaFoam at the end of each accepted step
        cycleEnergy_ +=
            scale*dtLast
           *readScalar
            (
                runTime.lookupObject<IOdictionary>("plasmaPower").lookup
                (
                    "power"
                )
            );
    }
    else
    {
        cycleEnergy_ += lastVoltage_*current*dtLast;
    }

    if (blockingCapacitor_ == "physical")
    {
        charge_ += current*dtLast;
    }

    // Has the time step that was added completed a period?
    const label cycleNow = label(floor(tLast*frequency_ + 1e-9));

    if (cycleNow <= cycle_)
    {
        return;
    }

    // Target of the period that has ended and of the one that starts
    const scalar targetDone = targetPower((cycle_ + 0.5)/frequency_);
    const scalar targetNext = targetPower((cycleNow + 0.5)/frequency_);

    const label cycleDone = cycle_;
    cycle_ = cycleNow;

    const scalar meanCurrent = cycleCharge_/cycleTime_;
    const scalar meanPower = cycleEnergy_/cycleTime_;

    if (blockingCapacitor_ == "ideal")
    {
        // The mean current of the period charges the capacitor
        bias_ -= meanCurrent/frequency_/capacitance_;
    }

    if (tracking_ == "learning")
    {
        const label n = learned_.size();

        if (targetDone > 0)
        {
            const label b = cycleDone % n;

            // The amplitude that was applied in this period
            const scalar applied = amplitude_;

            const scalar lower = 1/(1 + maxChange_);
            const scalar upper = 1 + maxChange_;

            if (meanPower > 0)
            {
                // Exponent of the power law of this period from its last
                // two runs, if the amplitude changed enough to tell
                if (lastPower_[b] > 0 && lastAmplitude_[b] > 0)
                {
                    const scalar dLogA = Foam::log(applied/lastAmplitude_[b]);

                    if (mag(dLogA) > 2e-3)
                    {
                        const scalar estimate =
                            Foam::log(meanPower/lastPower_[b])/dLogA;

                        exponent_[b] =
                            0.5*exponent_[b]
                          + 0.5*max(min(estimate, scalar(4)), scalar(1));
                    }
                }

                lastAmplitude_[b] = applied;
                lastPower_[b] = meanPower;

                const scalar ratio = targetDone/meanPower;

                learned_[b] *=
                    max
                    (
                        min
                        (
                            pow(ratio, learningRelaxation_/exponent_[b]),
                            upper
                        ),
                        lower
                    );

                gain_ *=
                    max(min(pow(ratio, 0.5*gainRelaxation_), upper), lower);
            }
            else
            {
                learned_[b] *= upper;
            }
        }

        amplitude_ = min(gain_*learned_[cycleNow % n], amplitudeMax_);
    }
    else
    {
        if (targetDone > 0)
        {
            updatePeriods_++;
            updateTime_ += cycleTime_;
            updateEnergy_ += cycleEnergy_;
            updateTarget_ += targetDone*cycleTime_;
        }

        if (updatePeriods_ >= updateCycles_)
        {
            if (tracking_ == "pi")
            {
                amplitude_ *=
                    piStep
                    (
                        updateTarget_/updateTime_,
                        updateEnergy_/updateTime_
                    );
            }
            else if (derivativeGain_ <= 0)
            {
                amplitude_ *=
                    correction
                    (
                        updateTarget_/updateTime_,
                        updateEnergy_/updateTime_
                    );
            }

            if (tracking_ != "pi" && derivativeGain_ > 0)
            {
                const scalar P = updateEnergy_/updateTime_;

                if (P > 0 && previousPower_ > 0)
                {
                    scalar f =
                        pow(previousPower_/P, derivativeGain_)
                       *pow
                        (
                            updateTarget_/updateTime_/P,
                            0.5*relaxation_
                        );

                    f = max(min(f, 1 + maxChange_), 1/(1 + maxChange_));

                    amplitude_ *= f;
                }

                previousPower_ = P;
            }

            updatePeriods_ = 0;
            updateTime_ = 0;
            updateEnergy_ = 0;
            updateTarget_ = 0;
        }

        // Feed-forward for a change of the target
        if (targetDone > 0 && targetNext > 0)
        {
            amplitude_ *= Foam::sqrt(targetNext/targetDone);
        }

        if (tracking_ == "pi" && amplitude_ > amplitudeMax_ && piCount_ > 0)
        {
            // Anti-windup: remember the change that was really applied
            piDu_ -= Foam::log(amplitude_/amplitudeMax_);
        }

        amplitude_ = min(amplitude_, amplitudeMax_);
    }

    currentTarget_ = targetNext;

    Info<< "rfPowerElectrodePI " << patch().name()
        << ": t " << tLast
        << " A " << (targetNext > 0 ? amplitude_ : 0)
        << " Vdc "
        << (blockingCapacitor_ == "physical" ? bias_ - charge_/capacitance_ : bias_)
        << " P " << meanPower
        << " I " << meanCurrent
        << " target " << targetDone;

    if (tracking_ == "pi")
    {
        Info<< " b " << piB_ << " du " << piDu_;
    }

    Info<< endl;

    cycleTime_ = 0;
    cycleCharge_ = 0;
    cycleEnergy_ = 0;
}


Foam::scalar Foam::rfPowerElectrodePI::correction
(
    const scalar target,
    const scalar measured
) const
{
    scalar factor = 1 + maxChange_;

    if (measured > 0)
    {
        factor = pow(target/measured, 0.5*relaxation_);
        factor = max(min(factor, 1 + maxChange_), 1/(1 + maxChange_));
    }

    return factor;
}


Foam::scalar Foam::rfPowerElectrodePI::piStep
(
    const scalar target,
    const scalar measured
)
{
    // Velocity-form PI on u = ln A with e = ln(target/P), for the plant
    // dlnP_k = a dlnP_{k-1} + b du_{k-1}; the gains put both closed-loop
    // poles at p: b Kp = a - p^2, b Ki = (1 - p)^2. The sensitivity b is
    // learnt from the updates by least squares with forgetting.
    const scalar duMax = Foam::log(1 + maxChange_);

    if (measured <= piBreakdownFraction_*target || target <= 0)
    {
        // No discharge yet: raise the voltage and restart the history
        piCount_ = 0;
        piDu_ = duMax;
        return Foam::exp(piDu_);
    }

    const scalar lnP = Foam::log(measured);
    const scalar e = Foam::log(target/measured);

    if (piCount_ >= 2 && piForgetting_ > 0 && mag(piDu_) > 1e-3)
    {
        const scalar y = (lnP - piLnP_) - piMemory_*piDLnP_;
        piNum_ = piForgetting_*piNum_ + piDu_*y;
        piDen_ = piForgetting_*piDen_ + sqr(piDu_);

        const scalar w0 = 2e-5;
        piB_ = (piNum_ + w0*piSensitivity_)/(piDen_ + w0);
        piB_ = max(min(piB_, piSensitivityMax_), piSensitivityMin_);
    }

    const scalar Kp = (piMemory_ - sqr(piPole_))/piB_;
    const scalar Ki = sqr(1 - piPole_)/piB_;

    scalar du = Ki*e;

    if (piCount_ >= 1)
    {
        du += Kp*(e - piError_);
        piDLnP_ = lnP - piLnP_;
    }
    else
    {
        piDLnP_ = 0;
    }

    du = max(min(du, duMax), -duMax);

    piLnP_ = lnP;
    piError_ = e;
    piDu_ = du;
    piCount_++;

    return Foam::exp(du);
}


Foam::scalar Foam::rfPowerElectrodePI::interpolate
(
    const List<Tuple2<scalar, scalar> >& table,
    const scalar x
)
{
    const label n = table.size();

    if (x <= table[0].first())
    {
        return table[0].second();
    }

    for (label i = 1; i < n; i++)
    {
        if (x <= table[i].first())
        {
            const scalar dx = table[i].first() - table[i - 1].first();

            if (dx <= VSMALL)
            {
                return table[i].second();
            }

            const scalar w = (x - table[i - 1].first())/dx;

            return (1 - w)*table[i - 1].second() + w*table[i].second();
        }
    }

    return table[n - 1].second();
}


Foam::scalar Foam::rfPowerElectrodePI::targetPower(const scalar t) const
{
    if (powerTable_.empty())
    {
        return power_;
    }

    scalar tt = t;

    if (powerRepeat_)
    {
        const scalar tablePeriod = powerTable_[powerTable_.size() - 1].first();

        tt = t - tablePeriod*floor(t/tablePeriod);
    }

    return interpolate(powerTable_, tt);
}


Foam::scalar Foam::rfPowerElectrodePI::shape(const scalar t) const
{
    const scalar twoPi = 2*mathematicalConstant::pi;

    if (waveform_ == "sine")
    {
        return Foam::sin(twoPi*frequency_*t);
    }
    else if (waveform_ == "harmonics")
    {
        scalar g = 0;

        forAll(harmonics_, i)
        {
            const vector& h = harmonics_[i];

            g += h.y()*Foam::sin(twoPi*h.x()*frequency_*t + h.z()*twoPi/360.0);
        }

        return g;
    }

    const scalar x = frequency_*t;

    return interpolate(waveformTable_, x - floor(x));
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::rfPowerElectrodePI::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const Time& runTime = this->db().time();

    if (curTimeIndex_ != runTime.timeIndex())
    {
        advance();
        curTimeIndex_ = runTime.timeIndex();
    }

    scalar Vdc = bias_;

    if (blockingCapacitor_ == "physical")
    {
        Vdc -= charge_/capacitance_;
    }

    if (currentTarget_ < 0)
    {
        // Restart from a field written without it
        currentTarget_ = targetPower(runTime.value());
    }

    // No voltage in periods with zero target power
    lastVoltage_ =
        (currentTarget_ > 0 ? amplitude_*shape(runTime.value()) : 0) + Vdc;

    operator==(lastVoltage_);

    fixedValueFvPatchScalarField::updateCoeffs();
}


void Foam::rfPowerElectrodePI::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    os.writeKeyword("frequency") << frequency_ << token::END_STATEMENT << nl;
    if (powerTable_.empty())
    {
        os.writeKeyword("power") << power_ << token::END_STATEMENT << nl;
    }
    else
    {
        os.writeKeyword("powerTable")
            << powerTable_ << token::END_STATEMENT << nl;
        os.writeKeyword("powerRepeat")
            << Switch(powerRepeat_) << token::END_STATEMENT << nl;
    }

    os.writeKeyword("tracking") << tracking_ << token::END_STATEMENT << nl;
    os.writeKeyword("waveform") << waveform_ << token::END_STATEMENT << nl;

    if (waveform_ == "harmonics")
    {
        os.writeKeyword("harmonics")
            << harmonics_ << token::END_STATEMENT << nl;
    }
    else if (waveform_ == "table")
    {
        os.writeKeyword("waveformTable")
            << waveformTable_ << token::END_STATEMENT << nl;
    }

    if (amplitudeMax_ < GREAT)
    {
        os.writeKeyword("amplitudeMax")
            << amplitudeMax_ << token::END_STATEMENT << nl;
    }
    os.writeKeyword("updateCycles")
        << updateCycles_ << token::END_STATEMENT << nl;
    os.writeKeyword("relaxation") << relaxation_ << token::END_STATEMENT << nl;
    os.writeKeyword("maxChange") << maxChange_ << token::END_STATEMENT << nl;
    os.writeKeyword("blockingCapacitor")
        << blockingCapacitor_ << token::END_STATEMENT << nl;
    os.writeKeyword("capacitance")
        << capacitance_ << token::END_STATEMENT << nl;

    if (area_ > 0)
    {
        os.writeKeyword("area") << area_ << token::END_STATEMENT << nl;
    }

    if (powerSource_ != "electrode")
    {
        os.writeKeyword("powerSource")
            << powerSource_ << token::END_STATEMENT << nl;
    }

    if (derivativeGain_ > 0)
    {
        os.writeKeyword("derivativeGain")
            << derivativeGain_ << token::END_STATEMENT << nl;
        os.writeKeyword("previousPower")
            << previousPower_ << token::END_STATEMENT << nl;
    }

    // State, for restarts
    os.writeKeyword("amplitude") << amplitude_ << token::END_STATEMENT << nl;
    os.writeKeyword("bias") << bias_ << token::END_STATEMENT << nl;
    os.writeKeyword("charge") << charge_ << token::END_STATEMENT << nl;
    os.writeKeyword("lastVoltage")
        << lastVoltage_ << token::END_STATEMENT << nl;
    os.writeKeyword("cycle") << cycle_ << token::END_STATEMENT << nl;
    os.writeKeyword("cycleTime") << cycleTime_ << token::END_STATEMENT << nl;
    os.writeKeyword("cycleCharge")
        << cycleCharge_ << token::END_STATEMENT << nl;
    os.writeKeyword("cycleEnergy")
        << cycleEnergy_ << token::END_STATEMENT << nl;
    os.writeKeyword("updatePeriods")
        << updatePeriods_ << token::END_STATEMENT << nl;
    os.writeKeyword("updateTime") << updateTime_ << token::END_STATEMENT << nl;
    os.writeKeyword("updateEnergy")
        << updateEnergy_ << token::END_STATEMENT << nl;
    os.writeKeyword("updateTarget")
        << updateTarget_ << token::END_STATEMENT << nl;
    os.writeKeyword("currentTarget")
        << currentTarget_ << token::END_STATEMENT << nl;

    if (tracking_ == "pi")
    {
        os.writeKeyword("plantMemory") << piMemory_ << token::END_STATEMENT << nl;
        os.writeKeyword("sensitivity")
            << piSensitivity_ << token::END_STATEMENT << nl;
        os.writeKeyword("pole") << piPole_ << token::END_STATEMENT << nl;
        os.writeKeyword("forgetting")
            << piForgetting_ << token::END_STATEMENT << nl;
        os.writeKeyword("sensitivityMin")
            << piSensitivityMin_ << token::END_STATEMENT << nl;
        os.writeKeyword("sensitivityMax")
            << piSensitivityMax_ << token::END_STATEMENT << nl;
        os.writeKeyword("breakdownFraction")
            << piBreakdownFraction_ << token::END_STATEMENT << nl;
        os.writeKeyword("piCount") << piCount_ << token::END_STATEMENT << nl;
        os.writeKeyword("piLnP") << piLnP_ << token::END_STATEMENT << nl;
        os.writeKeyword("piDLnP") << piDLnP_ << token::END_STATEMENT << nl;
        os.writeKeyword("piDu") << piDu_ << token::END_STATEMENT << nl;
        os.writeKeyword("piError") << piError_ << token::END_STATEMENT << nl;
        os.writeKeyword("piNum") << piNum_ << token::END_STATEMENT << nl;
        os.writeKeyword("piDen") << piDen_ << token::END_STATEMENT << nl;
        os.writeKeyword("piSensitivity") << piB_ << token::END_STATEMENT << nl;
    }

    if (learned_.size())
    {
        os.writeKeyword("learningRelaxation")
            << learningRelaxation_ << token::END_STATEMENT << nl;
        os.writeKeyword("gainRelaxation")
            << gainRelaxation_ << token::END_STATEMENT << nl;
        os.writeKeyword("gain") << gain_ << token::END_STATEMENT << nl;
        os.writeKeyword("learned") << learned_ << token::END_STATEMENT << nl;
        os.writeKeyword("exponent")
            << exponent_ << token::END_STATEMENT << nl;
        os.writeKeyword("lastAmplitude")
            << lastAmplitude_ << token::END_STATEMENT << nl;
        os.writeKeyword("lastPower")
            << lastPower_ << token::END_STATEMENT << nl;
    }

    writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        rfPowerElectrodePI
    );
}

// ************************************************************************* //
