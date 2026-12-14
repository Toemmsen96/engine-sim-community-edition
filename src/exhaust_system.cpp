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

void ExhaustSystem::initialize(const Parameters &params) {
    const double systemWidth = std::sqrt(params.collectorCrossSectionArea);
    const double volume = params.collectorCrossSectionArea * params.length;
    const double systemLength = params.length;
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
    m_length = params.length;
    m_primaryTubeLength = params.primaryTubeLength;

    m_mufflerSections.clear();
    m_pipeArea = 0;
    if (params.mufflerLength > 0 && params.pipeDiameter > 0) {
        auto area = [](double diameter) { return constants::pi * diameter * diameter / 4; };
        m_pipeArea = area(params.pipeDiameter);

        // Front pipe (with the catalyst a short way down it, if there is one), resonator, mid pipe,
        // muffler and tailpipe. A straight-through resonator is a perforated pipe in packing, so it mostly
        // takes the highs; a catalyst's honeycomb damps a little.
        m_jetNoise = params.jetNoise;
        m_nonlinearity = params.nonlinearity;
        m_shellVolume = params.shellVolume;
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

        // Until the gas has a temperature of its own: about 690 K after the collector.
        setGasTemperature(690.0);
    }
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
    flowParams.system_1 = &m_system;
    flowParams.k_flow = m_outletFlowRate;

    m_flow = m_system.flow(flowParams);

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
