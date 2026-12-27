#include "../include/exhaust_system.h"

#include "../include/units.h"
#include "../include/constants.h"
#include "../include/engine.h"
#include "../include/wall_heat.h"

#include <algorithm>
#include <cmath>

ExhaustSystem::ExhaustSystem() {
    m_primaryFlowRate = 0;
    m_outletFlowRate = 0;
    m_collectorCrossSectionArea = 0;
    m_length = 0;
    m_primaryTubeLength = 0;
    m_audioVolume = 0;
    m_pipeArea = 0;
    m_velocityDecay = 0;
    m_flow = 0;
    m_index = -1;
    m_impulseResponse = nullptr;
}

ExhaustSystem::~ExhaustSystem() {
    /* void */
}

namespace {
    // With simulated pipes, the collector is only the junction where the primaries meet; the pipes hold
    // the rest of the exhaust's gas.
    constexpr double JunctionLength = 0.15;
    // A catalyst of 400 cells per square inch: channels about 1.1 mm wide.
    constexpr double CatalystChannel = 0.0011;
    // A straight-through resonator's core is about as open into its packing as a sport silencer's.
    constexpr double ResonatorPacking = 0.5;
}

void ExhaustSystem::initialize(const Parameters &params) {
    m_parameters = params;
    const bool hasPipes = params.mufflerLength > 0 && params.pipeDiameter > 0;
    m_pipeModel = !hasPipes ? PipeModel::Lumped : (m_engine != nullptr) ? m_engine->getPipeModel() : PipeModel::Euler;
    m_piped = m_pipeModel == PipeModel::Euler;
    const double systemLength = (m_pipeModel != PipeModel::Lumped) ? JunctionLength : params.length;
    const double systemWidth = std::sqrt(params.collectorCrossSectionArea);
    const double volume = params.collectorCrossSectionArea * systemLength;
    m_system.initialize(
            units::pressure(1.0, units::atm),
            volume,
            units::celcius(25.0));
    m_system.setGeometry(
        systemLength,
        systemWidth,
        1.0,
        0.0);

    m_atmosphere.initialize(
        units::pressure(1.0, units::atm),
        units::volume(1000.0, units::m3),
        units::celcius(25.0));
    m_atmosphere.setGeometry(
        units::distance(10.0, units::m),
        units::distance(10.0, units::m),
        1.0,
        0.0);

    m_primaryFlowRate = params.primaryFlowRate;
    m_audioVolume = params.audioVolume;
    m_outletFlowRate = params.outletFlowRate;
    m_collectorCrossSectionArea = params.collectorCrossSectionArea;
    m_collectorDiameter = std::sqrt(4 * m_collectorCrossSectionArea / constants::pi);
    m_velocityDecay = params.velocityDecay;
    m_impulseResponse = params.impulseResponse;
    m_length = systemLength;
    m_primaryTubeLength = params.primaryTubeLength;

    m_mufflerSections.clear();
    m_pipeArea = 0;
    if (hasPipes) {
        auto area = [](double diameter) { return constants::pi * diameter * diameter / 4; };
        m_pipeArea = area(params.pipeDiameter);

        // Front pipe (with the catalyst a short way down it, if there is one), resonator, mid pipe,
        // muffler and tailpipe. A straight-through resonator is a perforated pipe in packing, so it mostly
        // takes the highs; a catalyst's honeycomb damps a little.
        m_nonlinearity = params.nonlinearity;
        auto &s = m_mufflerSections;
        if (params.catalystLength > 0) {
            const double beforeCatalyst = std::min(0.3, params.frontPipeLength);
            s.push_back({ beforeCatalyst, m_pipeArea, 0.0 });
            s.push_back({ params.catalystLength, area(params.catalystDiameter), 0.15 });
            s.push_back({ std::max(0.05, params.frontPipeLength - beforeCatalyst), m_pipeArea, 0.0 });
        }
        else {
            s.push_back({ params.frontPipeLength, m_pipeArea, 0.0 });
        }
        if (params.resonatorLength > 0) {
            s.push_back({ params.resonatorLength, area(params.resonatorDiameter), 0.35 });
            s.push_back({ params.midPipeLength, m_pipeArea, 0.0 });
        }
        s.push_back({ params.mufflerLength, area(params.mufflerDiameter), params.mufflerAbsorption });
        s.push_back({ params.tailpipeLength, m_pipeArea, 0.0 });

        double total = 0;
        for (const auto &section : s) total += std::max(section.length, 0.0);
        if (!(total <= LongestPipe)) return;

        // Until the gas has a temperature of its own: about 690 K after the collector.
        setGasTemperature(690.0);

        // The same pipes for the gas. A resonator or silencer with packing is a perforated core of the
        // pipe's width with the packing around it; one without is an empty chamber.
        auto plain = [](double length, double a) {
            GasPipe::Section x;
            x.length = length;
            x.area = a;
            return x;
        };
        auto packed = [&](double length, double outer, double packing) {
            if (outer <= m_pipeArea || packing <= 0) return plain(length, outer);
            GasPipe::Section x = plain(length, m_pipeArea);
            x.kind = GasPipe::Kind::Packed;
            x.packingArea = outer - m_pipeArea;
            x.packing = packing;
            return x;
        };
        std::vector<GasPipe::Section> pipe;
        if (params.catalystLength > 0) {
            const double beforeCatalyst = std::min(0.3, params.frontPipeLength);
            pipe.push_back(plain(beforeCatalyst, m_pipeArea));
            GasPipe::Section catalyst = plain(params.catalystLength, area(params.catalystDiameter));
            catalyst.kind = GasPipe::Kind::Honeycomb;
            catalyst.channelDiameter = CatalystChannel;
            pipe.push_back(catalyst);
            pipe.push_back(plain(std::max(0.05, params.frontPipeLength - beforeCatalyst), m_pipeArea));
        }
        else {
            pipe.push_back(plain(params.frontPipeLength, m_pipeArea));
        }
        if (params.resonatorLength > 0) {
            pipe.push_back(packed(params.resonatorLength, area(params.resonatorDiameter), ResonatorPacking));
            pipe.push_back(plain(params.midPipeLength, m_pipeArea));
        }
        pipe.push_back(packed(params.mufflerLength, area(params.mufflerDiameter), params.mufflerAbsorption));
        pipe.push_back(plain(params.tailpipeLength, m_pipeArea));

        if (m_pipeModel == PipeModel::Waveguide) {
            WaveguidePipe::Parameters waveParams;
            waveParams.sections = pipe;
            waveParams.temperature = units::celcius(25.0);
            waveParams.wallTemperature = 600.0;
            waveParams.drawsAir = true;
            m_wave.initialize(waveParams);
            return;
        }
        if (!m_piped) return;
        GasPipe::Parameters pipeParams;
        pipeParams.sections = pipe;
        pipeParams.cellLength = GasPipe::CellLength;
        pipeParams.temperature = units::celcius(25.0);
        pipeParams.wallTemperature = 600.0;
        m_pipe.initialize(pipeParams);
    }
}

void ExhaustSystem::setTurbine() {
    m_hasTurbine = true;
    // The housing's outlet and the bend after it.
    m_turbineOutlet.initialize(units::pressure(1.0, units::atm), units::volume(0.6, units::L), units::celcius(25.0));
    m_turbineOutlet.setGeometry(0.08, 0.08, 1.0, 0.0);
}

double ExhaustSystem::takeRadiatedMass() {
    const double mass = m_radiatedMass;
    m_radiatedMass = 0;
    return mass;
}

void ExhaustSystem::setGasTemperature(double temperature) {
    // Speed of sound in burnt mixture (gamma about 1.35, 28.6 g/mol). It cools on its way down the pipes,
    // so that sound is a fifth slower at the tailpipe than after the collector, as engine-sim always had it
    // (520 m/s to 420 m/s at about 690 K).
    constexpr double gamma = 1.35, molarMass = 0.0286;
    const double c = std::sqrt(gamma * constants::R * std::max(temperature, 250.0) / molarMass);
    double total = 0;
    for (const auto &section : m_mufflerSections) total += section.length;
    double position = 0;
    for (auto &section : m_mufflerSections) {
        const double middle = (position + section.length / 2) / total;
        section.speedOfSound = c * (1.0 - 100.0 / 520.0 * middle);
        position += section.length;
    }
}

void ExhaustSystem::destroy() {
    /* void */
}

void ExhaustSystem::process(double dt) {
    beginProcess(dt);
    if (m_piped) m_pipe.run();
    else if (m_pipeModel == PipeModel::Waveguide) m_wave.runAlone();
    endProcess(dt);
}

void ExhaustSystem::endProcess(double dt) {
    if (m_pipeModel == PipeModel::Lumped) return;
    if (m_piped) m_pipe.finish();
    else m_wave.finish();
    // Into the collector is positive, as for the flow from the air below.
    m_flow = (m_piped ? m_pipe.startMass() : m_wave.startMass()) / GasPipe::molarMass();
    m_radiatedMass += m_piped ? m_pipe.endDisplaced() : m_wave.endDisplaced();
    processCollectorWalls(dt);
}

void ExhaustSystem::beginProcess(double dt) {
    if (m_pipeModel != PipeModel::Lumped) {
        GasPipe::End start;
        start.type = GasPipe::End::Type::Volume;
        start.volume = m_hasTurbine ? &m_turbineOutlet : &m_system;
        GasPipe::End end;
        end.type = GasPipe::End::Type::Open;
        if (m_piped) m_pipe.prepare(dt, start, end);
        else m_wave.prepare(dt, start, end);
        return;
    }

    GasSystem::Mix airMix;
    airMix.p_fuel = 0;
    airMix.p_inert = 1.0;
    airMix.p_o2 = 0.0;

    m_atmosphere.reset(units::pressure(1.0, units::atm), units::celcius(25.0), airMix);
    GasSystem::FlowParameters flowParams;
    flowParams.crossSectionArea_0 = m_collectorCrossSectionArea;
    flowParams.crossSectionArea_1 = units::area(10, units::m2);
    flowParams.direction_x = 1.0;
    flowParams.direction_y = 0.0;
    flowParams.dt = dt;
    flowParams.system_0 = &m_atmosphere;
    flowParams.system_1 = m_hasTurbine ? &m_turbineOutlet : &m_system;
    flowParams.k_flow = m_outletFlowRate;

    m_flow = m_system.flow(flowParams);
    processCollectorWalls(dt);
}

void ExhaustSystem::processCollectorWalls(double dt) {
    const double heatTransfer = (m_engine != nullptr) ? m_engine->getExhaustHeatTransfer() : 0.0;
    m_heatFlow += std::abs(m_flow);
    if (heatTransfer > 0 && ++m_heatStep >= wall_heat::PipeStepInterval) {
        const double stepTime = dt * m_heatStep;
        const double h = heatTransfer * wall_heat::pipe(
            &m_system, m_heatFlow / stepTime, m_collectorCrossSectionArea, m_collectorDiameter);
        m_heatStep = 0;
        m_heatFlow = 0;
        wall_heat::exchange(
            &m_system,
            h,
            constants::pi * m_collectorDiameter * m_length,
            m_engine->getExhaustWallTemperature(),
            stepTime);
    }

    m_system.dissipateExcessVelocity();
    m_system.updateVelocity(dt, m_velocityDecay);
}
