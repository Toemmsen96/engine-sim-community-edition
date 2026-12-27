#include "../include/engine.h"
#include "../include/engine.h"

#include "../include/constants.h"
#include "../include/units.h"
#include "../include/fuel.h"
#include "../include/piston_engine_simulator.h"

#include <algorithm>
#include <cmath>
#include <vector>
#include <assert.h>

Engine::Engine() {
    m_name = "";

    m_crankshafts = nullptr;
    m_cylinderBanks = nullptr;
    m_heads = nullptr;
    m_pistons = nullptr;
    m_connectingRods = nullptr;
    m_exhaustSystems = nullptr;
    m_intakes = nullptr;
    m_combustionChambers = nullptr;

    m_crankshaftCount = 0;
    m_cylinderBankCount = 0;
    m_cylinderCount = 0;
    m_intakeCount = 0;
    m_exhaustSystemCount = 0;
    m_starterSpeed = 0;
    m_starterTorque = 0;
    m_dynoMinSpeed = 0;
    m_dynoMaxSpeed = 0;
    m_dynoHoldStep = 0;
    m_redline = 0;

    m_throttle = nullptr;
    m_throttleValue = 0.0;

    m_initialSimulationFrequency = 10000.0;
    m_initialHighFrequencyGain = 0.01;
    m_initialJitter = 0.5;
    m_initialNoise = 1.0;
    m_cylinderHeatTransfer = 0.0;
    m_cylinderWallTemperature = 363.15;
    m_exhaustHeatTransfer = 0.0;
    m_exhaustWallTemperature = 700.0;
    m_combustionVariation = 0.0;
    m_mechanicalVolume = 0.0;
}

Engine::~Engine() {
    assert(m_crankshafts == nullptr);
    assert(m_cylinderBanks == nullptr);
    assert(m_pistons == nullptr);
    assert(m_connectingRods == nullptr);
    assert(m_heads == nullptr);
    assert(m_exhaustSystems == nullptr);
    assert(m_intakes == nullptr);
    assert(m_combustionChambers == nullptr);
}

void Engine::initialize(const Parameters &params) {
    m_crankshaftCount = params.crankshaftCount;
    m_cylinderCount = params.cylinderCount;
    m_cylinderBankCount = params.cylinderBanks;
    m_exhaustSystemCount = params.exhaustSystemCount;
    m_intakeCount = params.intakeCount;
    m_starterTorque = params.starterTorque;
    m_starterSpeed = params.starterSpeed;
    m_dynoMinSpeed = params.dynoMinSpeed;
    m_dynoMaxSpeed = params.dynoMaxSpeed;
    m_dynoHoldStep = params.dynoHoldStep;
    m_redline = params.redline;
    m_name = params.name;
    m_throttle = params.throttle;
    m_initialHighFrequencyGain = params.initialHighFrequencyGain;
    m_initialSimulationFrequency = params.initialSimulationFrequency;
    m_initialJitter = params.initialJitter;
    m_initialNoise = params.initialNoise;
    m_cylinderHeatTransfer = params.cylinderHeatTransfer;
    m_cylinderWallTemperature = params.cylinderWallTemperature;
    m_exhaustHeatTransfer = params.exhaustHeatTransfer;
    m_exhaustWallTemperature = params.exhaustWallTemperature;
    m_combustionVariation = params.combustionVariation;
    m_mechanicalVolume = params.mechanicalVolume;
    m_mechanics = params.mechanics;
    m_pipeModel = PipeModel::Euler;
    m_unknownPipeModel.clear();
    if (!pipe_model::fromName(params.pipeModel, &m_pipeModel)) m_unknownPipeModel = params.pipeModel;

    m_crankshafts = new Crankshaft[m_crankshaftCount];
    m_cylinderBanks = new CylinderBank[m_cylinderBankCount];
    m_heads = new CylinderHead[m_cylinderBankCount];
    m_pistons = new Piston[m_cylinderCount];
    m_connectingRods = new ConnectingRod[m_cylinderCount];
    m_exhaustSystems = new ExhaustSystem[m_exhaustSystemCount];
    m_intakes = new Intake[m_intakeCount];
    m_combustionChambers = new CombustionChamber[m_cylinderCount];

    for (int i = 0; i < m_exhaustSystemCount; ++i) {
        m_exhaustSystems[i].m_index = i;
        m_exhaustSystems[i].m_engine = this;
    }
    for (int i = 0; i < m_intakeCount; ++i) {
        m_intakes[i].m_engine = this;
    }

    for (int i = 0; i < m_cylinderCount; ++i) {
        m_combustionChambers[i].setEngine(this);
    }
}

void Engine::destroy() {
    for (int i = 0; i < m_crankshaftCount; ++i) {
        m_crankshafts[i].destroy();
    }

    for (int i = 0; i < m_cylinderCount; ++i) {
        m_pistons[i].destroy();
        m_connectingRods[i].destroy();
        m_combustionChambers[i].destroy();
    }

    for (int i = 0; i < m_cylinderBankCount; ++i) {
        m_heads[i].destroy();
    }

    for (int i = 0; i < m_exhaustSystemCount; ++i) {
        m_exhaustSystems[i].destroy();
    }

    for (int i = 0; i < m_intakeCount; ++i) {
        m_intakes[i].destroy();
    }

    m_ignitionModule.destroy();

    if (m_throttle != nullptr) delete m_throttle;
    if (m_crankshafts != nullptr) delete[] m_crankshafts;
    if (m_cylinderBanks != nullptr) delete[] m_cylinderBanks;
    if (m_heads != nullptr) delete[] m_heads;
    if (m_pistons != nullptr) delete[] m_pistons;
    if (m_connectingRods != nullptr) delete[] m_connectingRods;
    if (m_exhaustSystems != nullptr) delete[] m_exhaustSystems;
    if (m_intakes != nullptr) delete[] m_intakes;
    if (m_combustionChambers != nullptr) delete[] m_combustionChambers;

    m_crankshafts = nullptr;
    m_cylinderBanks = nullptr;
    m_pistons = nullptr;
    m_connectingRods = nullptr;
    m_heads = nullptr;
    m_exhaustSystems = nullptr;
    m_intakes = nullptr;
    m_combustionChambers = nullptr;
    m_throttle = nullptr;
}

Crankshaft *Engine::getOutputCrankshaft() const {
    return &m_crankshafts[0];
}

void Engine::setSpeedControl(double s) {
    m_throttle->setSpeedControl(s);
}

double Engine::getSpeedControl() {
    return m_throttle->getSpeedControl();
}

double Engine::speedControlForAir(double air) const {
    // At idle the plenum's pressure is so low that the air passes the throttle at the speed of sound.
    double main = 0, idle = 0, shut = 1;
    for (int i = 0; i < m_intakeCount; ++i) {
        main += m_intakes[i].getInputFlowK();
        idle += m_intakes[i].getIdleFlowK();
        shut = std::fmin(shut, m_intakes[i].getIdleThrottlePlatePosition());
    }
    if (main <= 0 || shut <= 0) return 0;
    const double T = units::celcius(25.0), hcr = 1.4;
    const double each = GasSystem::flowRate(1.0, units::pressure(1.0, units::atm), 0.0, T, T, hcr,
        GasSystem::chokedFlowLimitFor(hcr), GasSystem::chokedFlowRateFor(hcr));
    const double open = std::clamp((air / each - idle) / main, 0.0, 1.0);
    return m_throttle->leverFor(std::fmin(std::acos(open) / (constants::pi / 2) / shut, 1.0));
}

void Engine::setThrottle(double throttle) {
    for (int i = 0; i < m_intakeCount; ++i) {
        m_intakes[i].m_throttle = throttle;
    }

    m_throttleValue = throttle;
}

double Engine::getThrottle() const {
    return m_throttleValue;
}

double Engine::getThrottlePlateAngle() const {
    return (1 - m_intakes[0].getThrottlePlatePosition()) * (constants::pi / 2);
}

bool placeRod(
    const ConnectingRod &rod,
    const CylinderBank &bank,
    const Crankshaft &crankshaft,
    double crankshaftAngle,
    double *p_x,
    double *p_y,
    double *theta,
    double *s)
{
    double p_x_0, p_y_0, l_x, l_y, theta_0;
    if (rod.getMasterRod() != nullptr) {
        double s;
        const bool succeeded = placeRod(
            *rod.getMasterRod(),
            *rod.getMasterRod()->getPiston()->getCylinderBank(),
            *rod.getCrankshaft(),
            crankshaftAngle,
            &p_x_0,
            &p_y_0,
            &theta_0,
            &s);

        if (!succeeded) {
            return false;
        }

        rod.getMasterRod()->getRodJournalPositionLocal(rod.getPiston()->getCylinderIndex(), &l_x, &l_y);
    }
    else {
        theta_0 = crankshaftAngle;
        p_x_0 = rod.getCrankshaft()->getPosX();
        p_y_0 = rod.getCrankshaft()->getPosY();
        rod.getCrankshaft()->getRodJournalPositionLocal(rod.getPiston()->getCylinderIndex(), &l_x, &l_y);
    }

    const double dx = std::cos(theta_0);
    const double dy = std::sin(theta_0);
    *p_x = p_x_0 + (dx * l_x - dy * l_y);
    *p_y = p_y_0 + (dy * l_x + dx * l_y);

    // (bank->m_x + bank->m_dx * s - p_x)^2 + (bank->m_y + bank->m_dy * s - p_y)^2 = (rod->m_length)^2
    const double a = bank.getDx() * bank.getDx() + bank.getDy() * bank.getDy();
    const double b = -2 * bank.getDx() * ((*p_x) - bank.getX()) - 2 * bank.getDy() * ((*p_y) - bank.getY());
    const double c =
        ((*p_x) - bank.getX()) * ((*p_x) - bank.getX())
        + ((*p_y) - bank.getY()) * ((*p_y) - bank.getY())
        - rod.getLength() * rod.getLength();

    const double det = b * b - 4 * a * c;
    if (det < 0) return false;

    const double sqrt_det = std::sqrt(det);
    const double s0 = (-b + sqrt_det) / (2 * a);
    const double s1 = (-b - sqrt_det) / (2 * a);

    *s = std::max(s0, s1);
    if (*s < 0) return false;
   
    if (s != nullptr) {
        const double dx = (bank.getX() + bank.getDx() * (*s)) - (*p_x);
        const double dy = (bank.getY() + bank.getDy() * (*s)) - (*p_y);

        *theta = (dy > 0)
            ? std::acos(dx)
            : -std::acos(dx);
    }

    return true;
}

void Engine::calculateDisplacement() {
    // There is a closed-form/correct way to do this which I really
    // don't feel like deriving right now, so I'm just going with this
    // numerical approximation.
    constexpr int Resolution = 1000;

    std::vector<double> min_s(m_cylinderCount, DBL_MAX);
    std::vector<double> max_s(m_cylinderCount, -DBL_MAX);

    for (int j = 0; j < Resolution; ++j) {
        const double crankshaftAngle = 2 * (j / static_cast<double>(Resolution)) * constants::pi;

        for (int i = 0; i < m_cylinderCount; ++i) {
            const Piston &piston = m_pistons[i];
            const CylinderBank &bank = *piston.getCylinderBank();
            const ConnectingRod &rod = *piston.getRod();
            const Crankshaft &shaft = *rod.getCrankshaft();

            double p_x, p_y;
            double theta;
            double s;
            if (!placeRod(
                rod,
                bank,
                shaft,
                crankshaftAngle,
                &p_x,
                &p_y,
                &theta,
                &s))
            {
                continue;
            }

            min_s[i] = std::min(min_s[i], s);
            max_s[i] = std::max(max_s[i], s);
        }
    }

    double displacement = 0;
    for (int i = 0; i < m_cylinderCount; ++i) {
        const Piston &piston = m_pistons[i];
        const CylinderBank &bank = *piston.getCylinderBank();

        if (min_s[i] < max_s[i]) {
            const double r = bank.getBore() / 2.0;
            displacement += constants::pi * r * r * (max_s[i] - min_s[i]);
        }
    }

    m_displacement = displacement;
}

double Engine::getIntakeFlowRate() const {
    double airIntake = 0;
    for (int i = 0; i < m_intakeCount; ++i) {
        airIntake += m_intakes[i].m_flowRate;
    }

    return airIntake;
}

void Engine::update(double dt) {
    m_throttle->update(dt, this);
}

double Engine::getManifoldPressure() const {
    double pressureSum = 0.0;
    for (int i = 0; i < m_intakeCount; ++i) {
        pressureSum += m_intakes[i].m_system.pressure();
    }

    return pressureSum / m_intakeCount;
}

double Engine::getIntakeAfr() const {
    double totalOxygen = 0.0;
    double totalFuel = 0.0;
    for (int i = 0; i < m_intakeCount; ++i) {
        totalOxygen += m_intakes[i].m_system.n_o2();
        totalFuel += m_intakes[i].m_system.n_fuel();
    }

    constexpr double octaneMolarMass = units::mass(114.23, units::g);
    constexpr double oxygenMolarMass = units::mass(31.9988, units::g);

    if (totalFuel == 0) return 0;
    else {
        return
            (oxygenMolarMass * totalOxygen / 0.21)
            / (totalFuel * octaneMolarMass);
    }
}

double Engine::getExhaustO2() const {
    double totalInert = 0.0;
    double totalOxygen = 0.0;
    double totalFuel = 0.0;
    for (int i = 0; i < m_exhaustSystemCount; ++i) {
        totalInert += m_exhaustSystems[i].m_system.n_inert();
        totalOxygen += m_exhaustSystems[i].m_system.n_o2();
        totalFuel += m_exhaustSystems[i].m_system.n_fuel();
    }

    constexpr double octaneMolarMass = units::mass(114.23, units::g);
    constexpr double oxygenMolarMass = units::mass(31.9988, units::g);
    constexpr double nitrogenMolarMass = units::mass(28.014, units::g);

    if (totalFuel == 0) return 0;
    else {
        return
            (oxygenMolarMass * totalOxygen)
            / (
                totalFuel * octaneMolarMass
                + nitrogenMolarMass * totalInert
                + oxygenMolarMass * totalOxygen);
    }
}

void Engine::resetFuelConsumption() {
    for (int i = 0; i < m_intakeCount; ++i) {
        m_intakes[i].m_totalFuelInjected = 0;
    }
}

double Engine::getTotalFuelMassConsumed() const {
    double n_fuelConsumed = 0;
    for (int i = 0; i < m_intakeCount; ++i) {
        n_fuelConsumed += m_intakes[i].m_totalFuelInjected;
    }

    return n_fuelConsumed * m_fuel.getMolecularMass();
}

double Engine::getTotalVolumeFuelConsumed() const {
    return getTotalFuelMassConsumed() / m_fuel.getDensity();
}

int Engine::getMaxDepth() const {
    int maxDepth = 0;
    for (int i = 0; i < m_crankshaftCount; ++i) {
        maxDepth = std::max(m_crankshafts[i].getRodJournalCount(), maxDepth);
    }

    return maxDepth;
}

void Engine::setPipeModel(PipeModel model) {
    m_pipeModel = model;
    m_unknownPipeModel.clear();
    for (int i = 0; i < m_exhaustSystemCount; ++i) m_exhaustSystems[i].initializePipes();
    for (int i = 0; i < m_intakeCount; ++i) m_intakes[i].initializePipes();
    for (int i = 0; i < m_cylinderCount; ++i) m_combustionChambers[i].initializePipes();
    initializeRunnerPipes();
}

Simulator *Engine::createSimulator(Vehicle *vehicle, Transmission *transmission) {
    PistonEngineSimulator *simulator = new PistonEngineSimulator;
    Simulator::Parameters simulatorParams;
    simulatorParams.systemType = Simulator::SystemType::NsvOptimized;
    simulator->initialize(simulatorParams);

    // Before loading, which sets up delays and the timing chain's whine for this frequency.
    simulator->setSimulationFrequency(getSimulationFrequency());
    simulator->loadSimulation(this, vehicle, transmission);
    // 80 kHz. The pipes take their own steps where the speed of sound needs them (GasPipe); 8 steps gave
    // the same torque and sound to within a few tenths of a dB, at nearly twice the cost.
    simulator->setFluidSimulationSteps(m_fluidSteps > 0 ? m_fluidSteps : 4);

    return static_cast<Simulator *>(simulator);
}

double Engine::getRpm() const {
    if (m_crankshaftCount == 0) return 0;
    else return std::abs(units::toRpm(getCrankshaft(0)->m_body.v_theta));
}

double Engine::getSpeed() const {
    if (m_crankshaftCount == 0) return 0;
    else return std::abs(getCrankshaft(0)->m_body.v_theta);
}

bool Engine::isSpinningCw() const {
    return getOutputCrankshaft()->m_body.v_theta <= 0;
}

void Engine::addTurbocharger(
    const Turbocharger::Parameters &params, const Intake::Charge &charge, int intake, int exhaust)
{
    FittedTurbocharger &fitted = m_turbochargers.emplace_back();
    fitted.turbocharger.initialize(params);
    fitted.intake = intake;
    fitted.exhaust = exhaust;
    m_intakes[intake].setCharge(charge);
    m_exhaustSystems[exhaust].setTurbine();
}

void Engine::addSupercharger(const Supercharger::Parameters &params, const Intake::Charge &charge, int intake) {
    FittedSupercharger &fitted = m_superchargers.emplace_back();
    fitted.supercharger.initialize(params);
    fitted.intake = intake;
    // The hood over the rotors.
    m_intakes[intake].setInletVolume(0.7 * params.displacement);
    m_intakes[intake].setCharge(charge);
}

void Engine::stepCompressors(double dt) {
    for (FittedSupercharger &fitted : m_superchargers) {
        Intake &intake = m_intakes[fitted.intake];
        Supercharger::Gas gas;
        gas.inlet = &intake.m_inlet;
        gas.charge = &intake.m_charge;
        gas.mix = intake.mainMix();
        gas.intercooler = intake.getCharge().intercooler;
        m_superchargerTorque += fitted.supercharger.step(gas, getOutputCrankshaft()->m_body.v_theta, dt);
    }
    ++m_superchargerSteps;

    for (FittedTurbocharger &fitted : m_turbochargers) {
        Intake &intake = m_intakes[fitted.intake];
        ExhaustSystem &exhaust = m_exhaustSystems[fitted.exhaust];
        Turbocharger::Gas gas;
        gas.inlet = &intake.m_inlet;
        gas.charge = &intake.m_charge;
        gas.manifold = exhaust.getSystem();
        gas.outlet = exhaust.getTurbineOutlet();
        gas.mix = intake.mainMix();
        gas.intercooler = intake.getCharge().intercooler;
        fitted.turbocharger.step(gas, dt);
    }
}

double Engine::takeCompressorSound() {
    double sound = 0;
    for (FittedSupercharger &fitted : m_superchargers) sound += fitted.supercharger.takeSound();
    for (FittedTurbocharger &fitted : m_turbochargers) sound += fitted.turbocharger.takeSound();
    return sound;
}

double Engine::takeSuperchargerTorque() {
    const double torque = m_superchargerSteps > 0 ? m_superchargerTorque / m_superchargerSteps : 0;
    m_superchargerTorque = 0;
    m_superchargerSteps = 0;
    return torque;
}
