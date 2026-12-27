#include "../include/intake.h"
#include "../include/exhaust_system.h"

#include "../include/units.h"
#include "../include/constants.h"
#include "../include/engine.h"

#include <algorithm>
#include <cmath>

Intake::Intake() {
    m_inputFlowK = 0;
    m_idleFlowK = 0;
    m_flow = 0;
    m_audioVolume = 0;
    m_throttle = 1.0;
    m_idleThrottlePlatePosition = 0.0;
    m_crossSectionArea = 0.0;
    m_flowRate = 0;
    m_totalFuelInjected = 0;
    m_molecularAfr = 0;
    m_runnerLength = 0;
}

Intake::~Intake() {
    /* void */
}

void Intake::initialize(Parameters &params) {
    m_parameters = params;
    const double width = std::sqrt(params.CrossSectionArea);
    m_system.initialize(
        units::pressure(1.0, units::atm),
        params.volume,
        units::celcius(25.0));
    m_system.setGeometry(
        width,
        params.volume / params.CrossSectionArea,
        1.0,
        0.0);

    m_atmosphere.initialize(
        units::pressure(1.0, units::atm),
        units::volume(1000.0, units::m3),
        units::celcius(25.0));
    m_atmosphere.setGeometry(
        units::distance(100.0, units::m),
        units::distance(100.0, units::m),
        1.0,
        0.0);

    m_inputFlowK = params.InputFlowK;
    m_molecularAfr = params.MolecularAfr;
    m_idleFlowK = params.IdleFlowK;
    m_idleThrottlePlatePosition = params.IdleThrottlePlatePosition;
    m_runnerLength = params.RunnerLength;
    m_crossSectionArea = params.CrossSectionArea;
    m_velocityDecay = params.VelocityDecay;
    m_runnerFlowRate = params.RunnerFlowRate;

    m_audioVolume = params.AudioVolume;
    auto area = [](double diameter) { return constants::pi * diameter * diameter / 4; };
    m_airboxSections = {
        { params.TubeLength, area(params.TubeDiameter), 0.0 },
        { params.AirboxLength, area(params.AirboxDiameter), params.AirboxAbsorption },
        { params.SnorkelLength, area(params.SnorkelDiameter), 0.0 }
    };

    // The same ducts for the air, from the throttle out to the snorkel's mouth: the tube, the airbox and the
    // snorkel. An airbox with absorption is lined, like a silencer: a way through of the tube's width, and the
    // rest of the box behind it filled with fibre. An empty one lets the notes through whole of which half a
    // wave fits into it (some 450 Hz for one of 38 cm), and trumpets whenever the engine's orders pass there.
    const double airboxArea = area(params.AirboxDiameter);
    const double wayThrough = area(params.TubeDiameter);
    const bool lined = params.AirboxAbsorption > 0 && airboxArea > wayThrough;
    m_hasPipes = params.TubeLength > 0 && params.TubeDiameter > 0
        && params.TubeLength + params.AirboxLength + params.SnorkelLength <= ExhaustSystem::LongestPipe;
    m_pipeModel = !m_hasPipes ? PipeModel::Lumped : (m_engine != nullptr) ? m_engine->getPipeModel() : PipeModel::Euler;
    m_piped = m_pipeModel == PipeModel::Euler;
    resetCharge();
    if (m_pipeModel == PipeModel::Waveguide) {
        WaveguidePipe::Parameters pipe;
        WaveguidePipe::Section tube, airbox, snorkel;
        tube.length = params.TubeLength;
        tube.area = area(params.TubeDiameter);
        airbox.length = params.AirboxLength;
        airbox.area = lined ? wayThrough : airboxArea;
        if (lined) {
            airbox.kind = GasPipe::Kind::Packed;
            airbox.packingArea = airboxArea - wayThrough;
            airbox.packing = std::min(params.AirboxAbsorption, 1.0);
        }
        snorkel.length = params.SnorkelLength;
        snorkel.area = area(params.SnorkelDiameter);
        pipe.sections = { tube, airbox, snorkel };
        pipe.temperature = units::celcius(25.0);
        pipe.wallTemperature = units::celcius(40.0);
        pipe.jumpLoss = 1.0 / 3;
        m_wave.initialize(pipe);
    }
    if (m_piped) {
        auto plain = [](double length, double a) {
            GasPipe::Section x;
            x.length = length;
            x.area = a;
            return x;
        };
        GasPipe::Section airbox = plain(params.AirboxLength, lined ? wayThrough : airboxArea);
        if (lined) {
            airbox.kind = GasPipe::Kind::Packed;
            airbox.packingArea = airboxArea - wayThrough;
            airbox.packing = std::min(params.AirboxAbsorption, 1.0);
        }
        GasPipe::Parameters pipe;
        pipe.sections = {
            plain(params.TubeLength, area(params.TubeDiameter)),
            airbox,
            plain(params.SnorkelLength, area(params.SnorkelDiameter)) };
        pipe.cellLength = GasPipe::CellLength;
        pipe.temperature = units::celcius(25.0);
        pipe.wallTemperature = units::celcius(40.0);
        m_pipe.initialize(pipe);
    }
}

void Intake::setCharge(const Charge &charge) {
    m_isCharged = true;
    m_chargeParameters = charge;
    resetCharge();
}

void Intake::resetCharge() {
    if (!m_isCharged) return;
    const double pressure = units::pressure(1.0, units::atm), temperature = units::celcius(25.0);
    m_inlet.initialize(pressure, m_inletVolume, temperature);
    m_charge.initialize(pressure, m_chargeParameters.volume, temperature, mainMix());
    for (GasSystem *gas : { &m_inlet, &m_charge }) gas->setGeometry(0.1, 0.1, 1.0, 0.0);
    m_blowOff = 0;
}

GasSystem::Mix Intake::mainMix() const {
    const double afr = 0.8 * m_molecularAfr * 4;
    const double air = afr / (1 + afr);
    return { 1 - air, air * 0.75, air * 0.25 };
}

// The throttle and the blow-off valve, on air that a compressor has pushed. The fuel is in it already.
void Intake::processCharge(double dt) {
    const double outside = units::pressure(1.0, units::atm);
    GasSystem::FlowParameters flow;
    flow.crossSectionArea_0 = flow.crossSectionArea_1 = 0;
    flow.direction_x = 1.0;
    flow.direction_y = 0.0;
    flow.dt = dt;
    flow.system_0 = &m_charge;
    flow.system_1 = &m_system;
    flow.k_flow = std::cos(getThrottlePlatePosition() * constants::pi / 2) * m_inputFlowK + m_idleFlowK;
    m_pendingMainFuel = m_pendingIdleFuel = m_charge.mix().p_fuel;
    m_flow = m_system.flow(flow);

    // It opens in some 8 ms once its spring gives way, and shuts more slowly.
    const double pull = m_charge.pressure() - m_system.pressure();
    // The plenum's vacuum also holds it open on a trailing throttle, which keeps the compressor from fluttering.
    const double beyond = pull - m_chargeParameters.blowOffPressure;
    const double open = std::clamp(beyond / std::fmax(m_chargeParameters.blowOffSpan, 1.0), 0.0, 1.0);
    m_blowOff += (open - m_blowOff) * std::fmin(dt / (open > m_blowOff ? 0.008 : 0.04), 1.0);
    const double to = m_chargeParameters.blowOffToInlet ? m_inlet.pressure() : outside;
    if (m_blowOff > 1e-3 && m_chargeParameters.blowOffArea > 0 && m_charge.pressure() > to) {
        const double hcr = m_charge.heatCapacityRatio();
        const double k = m_blowOff * m_chargeParameters.blowOffArea / std::sqrt(GasPipe::molarMass());
        double moles = dt * std::fmax(GasSystem::flowRate(
            k, m_charge.pressure(), to, m_charge.temperature(), m_inlet.temperature(), hcr,
            GasSystem::chokedFlowLimitFor(hcr), GasSystem::chokedFlowRateFor(hcr)), 0.0);
        // It slows down as the two even out: past that point it would come back in the next step, which clicks.
        const double T = m_charge.temperature();
        const double evens = (m_charge.pressure() - to) / (constants::R * hcr * T)
            / (1 / m_charge.volume() + (m_chargeParameters.blowOffToInlet ? 1 / m_inlet.volume() : 0));
        moles *= evens / (moles + evens);
        const double enthalpy = m_charge.enthalpyPerMol();
        m_charge.loseN(moles, enthalpy);
        if (m_chargeParameters.blowOffToInlet) m_inlet.gainN(moles, enthalpy);
        // It pushes as much of the outside air away as it fills once it is out.
        else m_mouthMass += moles * GasPipe::molarMass();
    }
    finishProcess(dt, 0);
}

double Intake::takeMouthMass() {
    const double mass = m_mouthMass;
    m_mouthMass = 0;
    return mass;
}

void Intake::destroy() {
    /* void */
}

void Intake::process(double dt) {
    beginProcess(dt);
    if (m_piped) m_pipe.run();
    else if (m_pipeModel == PipeModel::Waveguide) m_wave.runAlone();
    endProcess(dt);
}

void Intake::beginProcess(double dt) {
    const double ideal_afr = 0.8 * m_molecularAfr * 4;

    const double p_air = ideal_afr / (1 + ideal_afr);
    GasSystem::Mix fuelAirMix;
    fuelAirMix.p_fuel = 1 - p_air;
    fuelAirMix.p_inert = p_air * 0.75;
    fuelAirMix.p_o2 = p_air * 0.25;

    const double idle_afr = 2.0;
    const double p_idle_air = idle_afr / (1 + idle_afr);
    GasSystem::Mix fuelMix;
    fuelMix.p_fuel = (1.0 - p_idle_air);
    fuelMix.p_inert = p_idle_air * 0.75;
    fuelMix.p_o2 = p_idle_air * 0.25;
    m_pendingMainFuel = fuelAirMix.p_fuel;
    m_pendingIdleFuel = fuelMix.p_fuel;

    const double throttle = getThrottlePlatePosition();
    const double flowAttenuation = std::cos(throttle * constants::pi / 2);

    if (m_isCharged) {
        GasPipe::End compressor, mouth;
        compressor.type = GasPipe::End::Type::Volume;
        compressor.volume = &m_inlet;
        mouth.type = GasPipe::End::Type::Open;
        if (m_piped) m_pipe.prepare(dt, compressor, mouth);
        else if (m_pipeModel == PipeModel::Waveguide) m_wave.prepare(dt, compressor, mouth);
        else m_inlet.reset(units::pressure(1.0, units::atm), units::celcius(25.0));
        return;
    }

    if (m_pipeModel != PipeModel::Lumped) {
        // The throttle and the idle circuit side by side, between the tube and the plenum; the fuel
        // joins the air there, as in engine-sim's carburettor.
        const double main = flowAttenuation * m_inputFlowK;
        const double total = main + m_idleFlowK;
        m_pendingMain = main;
        m_pendingIdle = m_idleFlowK;
        GasPipe::End throttle;
        throttle.type = GasPipe::End::Type::Orifice;
        throttle.volume = &m_system;
        throttle.flowK = total;
        if (total > 0) {
            const double a = main / total, b = m_idleFlowK / total;
            throttle.mix = {
                a * fuelAirMix.p_fuel + b * fuelMix.p_fuel,
                a * fuelAirMix.p_inert + b * fuelMix.p_inert,
                a * fuelAirMix.p_o2 + b * fuelMix.p_o2 };
        }
        GasPipe::End mouth;
        mouth.type = GasPipe::End::Type::Open;
        if (m_piped) m_pipe.prepare(dt, throttle, mouth);
        else m_wave.prepare(dt, throttle, mouth);
        return;
    }

    GasSystem::FlowParameters flowParams;
    flowParams.crossSectionArea_0 = units::area(10, units::m2);
    flowParams.crossSectionArea_1 = m_crossSectionArea;
    flowParams.direction_x = 0.0;
    flowParams.direction_y = -1.0;
    flowParams.dt = dt;

    m_atmosphere.reset(units::pressure(1.0, units::atm), units::celcius(25.0), fuelAirMix);
    flowParams.system_0 = &m_atmosphere;
    flowParams.system_1 = &m_system;
    flowParams.k_flow = flowAttenuation * m_inputFlowK;
    m_flow = m_system.flow(flowParams);

    m_atmosphere.reset(units::pressure(1.0, units::atm), units::celcius(25.0), fuelMix);
    flowParams.system_0 = &m_atmosphere;
    flowParams.system_1 = &m_system;
    flowParams.k_flow = m_idleFlowK;
    const double idleCircuitFlow = m_system.flow(flowParams);
    finishProcess(dt, idleCircuitFlow);
}

void Intake::endProcess(double dt) {
    if (m_isCharged) {
        if (m_piped) m_pipe.finish();
        else if (m_pipeModel == PipeModel::Waveguide) m_wave.finish();
        if (m_piped) m_mouthMass += m_pipe.endDisplaced();
        else if (m_pipeModel == PipeModel::Waveguide) m_mouthMass += m_wave.endDisplaced();
        processCharge(dt);
        return;
    }
    if (m_pipeModel == PipeModel::Lumped) return;
    if (m_piped) m_pipe.finish();
    else m_wave.finish();
    const double total = m_pendingMain + m_pendingIdle;
    const double moles = (m_piped ? m_pipe.startMass() : m_wave.startMass()) / GasPipe::molarMass();
    m_flow = (total > 0) ? moles * m_pendingMain / total : 0.0;
    const double idleCircuitFlow = (total > 0) ? moles * m_pendingIdle / total : 0.0;
    m_mouthMass += m_piped ? m_pipe.endDisplaced() : m_wave.endDisplaced();
    finishProcess(dt, idleCircuitFlow);
}

void Intake::finishProcess(double dt, double idleCircuitFlow) {
    m_system.dissipateExcessVelocity();
    m_system.updateVelocity(dt, m_velocityDecay);

    if (m_flow > 0) {
        m_totalFuelInjected += m_pendingMainFuel * m_flow;
    }

    if (idleCircuitFlow > 0) {
        m_totalFuelInjected += m_pendingIdleFuel * idleCircuitFlow;
    }
}
