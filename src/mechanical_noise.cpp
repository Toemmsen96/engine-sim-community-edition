#include "../include/mechanical_noise.h"

#include "../include/camshaft.h"
#include "../include/combustion_chamber.h"
#include "../include/constants.h"
#include "../include/cylinder_bank.h"
#include "../include/cylinder_head.h"
#include "../include/engine.h"
#include "../include/units.h"
#include "../include/wankel_engine.h"

#include <algorithm>
#include <cmath>

namespace {
    // The ramps of a cam (see CamProfile): of a cam for solid lifters a little higher than the clearance it takes up,
    // and as fast as such cams are cut, some 0.02 mm for each degree of the cam. A hydraulic one's is lower and slower.
    constexpr double SolidRampSlope = 2.0e-5 * 180 / constants::pi;
    constexpr double HydraulicRampSlope = 1.0e-5 * 180 / constants::pi;
    constexpr double HydraulicRamp = 1.0e-4;

    // How much of a force between the parts inside reaches the outer wall. Set so that a Honda with solid lifters and open
    // throttle bodies has as much of its sound above 1.5 kHz at idle as a recording of one has (13 dB below the whole).
    constexpr double ToBlock = 0.045, ToHead = 0.036, ToCover = 0.012, ToPan = 0.0012;
    // An injector sits in the open on its rail, and shakes the light intake.
    constexpr double InjectorShare = 4.0;
    constexpr double PascalPerFanForce = 4.5e-13;

    // Between -1 and 1, spread evenly and the same every time: how far a part is off what it was meant to be.
    constexpr double PistonLoss = 0.7, PistonOil = 0.12;

    // Of the force that presses two sliding faces together, how much their roughness shakes it. They stand for all that
    // slides in the engine, so they are larger than for the rings and cams alone: set so that at idle the sound between
    // the ticks is as far below them as in a recording of a real engine (11 dB).
    constexpr double RingRoughness = 0.75, CamRoughness = 0.3;
    // The rings' own spring (N), and how much of the gas on the piston gets behind them.
    constexpr double RingTension = 90, RingGas = 0.03;

    double heightAt(int cell, unsigned int face) {
        unsigned int h = static_cast<unsigned int>(cell) * 0x9E3779B1u + face * 0x85EBCA77u;
        h = (h ^ (h >> 15)) * 0x2C1B3C6Du;
        h = (h ^ (h >> 12)) * 0x297A2D39u;
        return static_cast<double>(h ^ (h >> 15)) / 2147483648.0 - 1;
    }

    double spread(int i) {
        const double x = (i + 1) * 0.6180339887498949;
        return 2 * (x - std::floor(x)) - 1;
    }
}

double MechanicalNoise::roughness(double at, unsigned int face) {
    constexpr double Lengths[] = { 6.1e-3, 2.7e-3, 1.2e-3, 0.53e-3, 0.24e-3 }, Heights[] = { 0.62, 0.44, 0.31, 0.22, 0.16 };
    double height = 0;
    for (int i = 0; i < 5; ++i) {
        const double x = at / Lengths[i], cell = std::floor(x), s = x - cell;
        const int from = static_cast<int>(cell);
        const double a = heightAt(from, 8 * face + i), b = heightAt(from + 1, 8 * face + i);
        height += Heights[i] * (a + (b - a) * s * s * (3 - 2 * s));
    }
    return height;
}

void MechanicalNoise::initialize(Engine *engine, double frequency) {
    m_engine = engine;
    m_dt = 1 / (Fine * frequency);
    m_params = engine->getMechanics();
    m_valves.clear();
    m_pistons.clear();
    m_injectors.clear();
    m_profiles.clear();
    m_meshes.clear();
    m_meshPoints.clear();
    m_started = false;
    m_lastFan = 0;

    m_rotary = dynamic_cast<WankelEngine *>(engine);
    if (m_rotary != nullptr) initializeRotary(m_rotary);
    else initializePistonEngine();

    // An alternator's fan has its blades at uneven distances, so that it whirrs instead of whistling at one note.
    constexpr int Blades = 12;
    m_blades.assign(Blades, 0.0);
    for (int i = 0; i < Blades; ++i) m_blades[i] = 2 * constants::pi * (i + 0.22 * spread(i)) / Blades;
    m_fanAngle = m_fanLag = m_fanLagSpeed = m_fanField = 0;
}

// The block's two sides, of which one is stiffer than the other, with what is cast and bolted onto each.
void MechanicalNoise::addBlock(Casting::Parameters side) {
    m_castings.emplace_back().initialize(side, m_dt);
    side.bending *= 0.8;
    m_castings.emplace_back().initialize(side, m_dt);
}

// Where a cylinder's or rotor's forces meet the block and the oil pan, at a share of their length.
void MechanicalNoise::addBlockPoints(PistonState &state, double along) {
    for (int i = 0; i < 2; ++i) state.points[i] = m_castings[i].addPoint(along, i == 0 ? 0.4 : 0.36);
    state.points[2] = m_castings[2].addPoint(along, 0.35);
}

MechanicalNoise::Forces &MechanicalNoise::pushed(int casting, int point) {
    return m_forces.emplace_back(Forces{ casting, point, {} });
}

void MechanicalNoise::pushBlock(const PistonState &state, const double force[Fine]) {
    constexpr double Shares[] = { ToBlock, -ToBlock, ToPan };
    for (int i = 0; i < 3; ++i) {
        Forces &forces = pushed(i, state.points[i]);
        for (int j = 0; j < Fine; ++j) forces.at[j] = Shares[i] * force[j];
    }
}

// The walls that forces shake. Their sizes follow from the bore, the stroke and the cylinders in a row.
void MechanicalNoise::initializeCastings() {
    constexpr double Iron = 7200, Aluminium = 2700;
    m_castings.clear();
    // The oil pan, thin pressed steel under the whole engine, hangs on the block.
    Casting::Parameters pan;
    pan.width = 0.28;
    pan.bending = 9;
    pan.massPerArea = 0.0016 * 7800;
    pan.loss = 0.15;
    Casting::Parameters block;
    block.massPerArea = 0.012 * Iron;
    block.loss = 0.11;
    if (m_rotary != nullptr) {
        // Side housings of iron between the rotor housings, bolted together lengthways.
        const WankelRotor *rotor = m_rotary->getRotor(0);
        block.length = m_rotary->getRotorCount() * (rotor->getDepth() + 0.05) + 0.05;
        block.width = 2 * (rotor->getRadius() + rotor->getCrankshaft()->getThrow()) + 0.06;
        block.bending = 38;
        addBlock(block);
        pan.length = block.length;
        m_castings.emplace_back().initialize(pan, m_dt);
        return;
    }

    const int banks = m_engine->getCylinderBankCount();
    int row = 1;
    double bore = 0.08;
    for (int i = 0; i < banks; ++i) {
        const CylinderBank *bank = m_engine->getHead(i)->getCylinderBank();
        row = std::max(row, bank->getCylinderCount());
        bore = std::fmax(bore, bank->getBore());
    }
    const double halfStroke = m_engine->getCrankshaft(0)->getThrow();
    const double length = row * 1.09 * bore + 0.03;
    const double height = halfStroke + m_engine->getConnectingRod(0)->getLength() + 0.09;

    block.length = length;
    block.width = height;
    block.bending = 45;
    addBlock(block);
    pan.length = length;
    m_castings.emplace_back().initialize(pan, m_dt);

    // A head with the light cover over its cams.
    for (int i = 0; i < banks; ++i) {
        Casting::Parameters head;
        head.length = length;
        head.width = 2.5 * bore;
        head.bending = 17 * (1 + 0.04 * spread(3 * i + 1));
        head.massPerArea = 0.006 * Aluminium;
        head.loss = 0.12;
        m_castings.emplace_back().initialize(head, m_dt);
    }

    // The cover over the chain or gears, at the end of the block.
    Casting::Parameters cover;
    cover.length = height;
    cover.width = banks > 1 ? 0.4 : 0.24;
    cover.bending = 14;
    cover.massPerArea = 0.005 * Aluminium;
    cover.loss = 0.12;
    m_castings.emplace_back().initialize(cover, m_dt);
}

const CamProfile &MechanicalNoise::profileOf(const Camshaft *cam) {
    auto [found, isNew] = m_profiles.try_emplace(cam);
    if (isNew) {
        const bool hydraulic = m_params.valveLash <= 0;
        found->second.initialize(
            *cam,
            rampHeight(),
            hydraulic ? HydraulicRampSlope : SolidRampSlope);
    }
    return found->second;
}

double MechanicalNoise::rampHeight() const {
    return m_params.valveLash > 0 ? 1.3 * m_params.valveLash : HydraulicRamp;
}

void MechanicalNoise::initializePistonEngine() {
    const int cylinders = m_engine->getCylinderCount();
    m_valvesPerPort = std::clamp(static_cast<int>(std::lround(m_params.valvesPerPort)), 1, 3);
    m_pistons.assign(cylinders, PistonState());
    if (cylinders == 0) return;
    initializeCastings();

    for (int i = 0; i < cylinders; ++i) {
        Piston *piston = m_engine->getPiston(i);
        CylinderHead *head = m_engine->getHead(piston->getCylinderBank()->getIndex());
        const double bore = piston->getCylinderBank()->getBore();
        m_pistons[i].mass = piston->getMass();
        const int bankIndex = piston->getCylinderBank()->getIndex();
        const int row = piston->getCylinderBank()->getCylinderCount();
        const double along = (piston->getCylinderIndex() + 0.5) / row;
        addBlockPoints(m_pistons[i], along);
        m_pistons[i].head = 3 + bankIndex;
        Casting &headWall = m_castings[3 + bankIndex];

        for (int side = 0; side < 2; ++side) {
            // Valves as large as fit into a pent roof, or side by side.
            const double size = (m_valvesPerPort == 1) ? (side == 0 ? 0.46 : 0.39) : (side == 0 ? 0.38 : 0.33);
            const double diameter = size * bore;

            ValveMotion::Parameters params;
            const double intakeMass = (m_params.valveMass > 0)
                ? m_params.valveMass
                : 0.085 * std::pow(((m_valvesPerPort == 1) ? 0.46 : 0.38) * bore / 0.033, 2.0);
            params.mass = intakeMass * (side == 0 ? 1.0 : 0.92);
            params.area = constants::pi * diameter * diameter / 4;

            // A spring that keeps the valve on its cam a little past the redline, as the maker would choose it.
            const Camshaft *cam = (side == 0) ? head->getIntakeCamshaft() : head->getExhaustCamshaft();
            const CamProfile &profile = profileOf(cam);
            const double fastest = 1.12 * m_engine->getRedline() / 2;
            constexpr double Degree = constants::pi / 180;
            double most = 180;
            for (int a = -90; a <= 90; ++a) {
                const CamProfile::Motion here = profile.at(a * Degree);
                const double bend = (profile.at((a + 1) * Degree).speed - profile.at((a - 1) * Degree).speed) / (2 * Degree);
                most = std::fmax(most, -params.mass * bend * fastest * fastest - params.springRate * std::fmax(here.lift, 0.0));
            }
            params.springPreload = most;

            for (int j = 0; j < m_valvesPerPort; ++j) {
                const int k = static_cast<int>(m_valves.size());
                params.lash = m_params.valveLash * (1 + 0.15 * spread(k));
                params.ramp = rampHeight();
                params.stiffness = m_params.valvetrainStiffness * (1 + 0.12 * spread(5 * k + 2));
                Valve valve;
                valve.cylinder = i;
                valve.side = side;
                const double seat = along + (j - 0.5 * (m_valvesPerPort - 1)) * 0.4 / row;
                valve.point = headWall.addPoint(seat - 0.16 / row, side == 0 ? 0.27 : 0.60);
                valve.across = headWall.addPoint(seat + 0.16 / row, side == 0 ? 0.39 : 0.72);
                // Each lift turns a valve on its spring by some degrees.
                valve.turned = 3 * spread(3 * k);
                valve.turns = 0.6 * (1 + 0.5 * spread(7 * k + 1));
                valve.motion.initialize(params);
                m_valves.push_back(valve);
            }
        }
    }

    if (m_params.injectorNeedleMass > 0) {
        m_injectors.resize(cylinders);
        for (int i = 0; i < cylinders; ++i) {
            InjectorNeedle::Parameters params;
            params.mass = m_params.injectorNeedleMass;
            params.travel *= 1 + 0.1 * spread(i);
            m_injectors[i].needle.initialize(params);
            const Piston *piston = m_engine->getPiston(i);
            m_injectors[i].point = m_castings[m_pistons[i].head].addPoint(
                (piston->getCylinderIndex() + 0.5) / piston->getCylinderBank()->getCylinderCount(), 0.12);
        }
    }

    // The cams, as they are felt at the crank's sprocket or gear: each some 1.5 kg of steel 30 mm across with its wheel.
    const double camInertia = 4.0e-4 * std::max(cylinders, 2);
    if (m_params.timingChainTeeth > 0) {
        ToothMesh::Parameters params;
        constexpr double Pitch = 8.0e-3;
        params.teeth = m_params.timingChainTeeth;
        params.radius = Pitch * params.teeth / (2 * constants::pi);
        params.mass = camInertia / (4 * params.radius * params.radius);
        params.stiffness = 3.0e6;
        params.damping = 0.15;
        params.chain = true;
        // The rails lead the chain in along a tangent, which leaves some of the polygon's corners.
        params.error = 0.15 * params.radius * (1 - std::cos(constants::pi / params.teeth));
        params.toothError = 1.0e-5;
        params.linkMass = 4.0e-3;
        if (m_params.timingChainRollers <= 0) {
            // A silent chain: its plates are teeth that roll into those of the sprocket, many at once.
            params.error *= 0.1;
            params.toothError = 3.0e-6;
            params.linkMass = 0;
        }
        m_meshes.emplace_back().initialize(params);
        m_meshPoints.push_back(m_castings.back().addPoint(0.2, 0.45));
    }
    if (m_params.timingGearTeeth > 0) {
        ToothMesh::Parameters params;
        constexpr double Module = 2.5e-3;
        params.teeth = m_params.timingGearTeeth;
        params.radius = Module * params.teeth / 2;
        params.mass = camInertia / (4 * params.radius * params.radius);
        params.stiffness = 1.2e8;
        params.stiffnessSwing = 0.3;
        params.error = 8.0e-6;
        params.toothError = 4.0e-6;
        params.play = 8.0e-5;
        m_meshes.emplace_back().initialize(params);
        m_meshPoints.push_back(m_castings.back().addPoint(0.2, 0.45));
    }
}

void MechanicalNoise::initializeRotary(WankelEngine *engine) {
    initializeCastings();
    // The gas presses on the housings at each rotor.
    const int rotors = engine->getRotorCount();
    m_pistons.assign(rotors, PistonState());
    for (int i = 0; i < rotors; ++i) addBlockPoints(m_pistons[i], (i + 0.5) / rotors);
    if (m_params.rotorGearTeeth <= 0) return;
    // Each rotor's ring gear rolls round a gear fixed to the side housing, as many of whose teeth pass in a turn of the
    // shaft as it has. The rotor turns a third as fast as the shaft, and they hold it to that.
    for (int i = 0; i < engine->getRotorCount(); ++i) {
        const WankelRotor *rotor = engine->getRotor(i);
        // The fixed gear's radius is twice the eccentricity, the ring gear's three times.
        const double eccentricity = rotor->getCrankshaft()->getThrow();
        ToothMesh::Parameters params;
        params.teeth = m_params.rotorGearTeeth;
        params.radius = eccentricity;   // what the shaft's angle moves the ring gear by: a third of 3 e
        params.mass = rotor->getMomentOfInertia() / (9 * eccentricity * eccentricity);
        params.stiffness = 1.5e8;
        params.stiffnessSwing = 0.15;
        params.error = 3.0e-6;
        params.toothError = 3.0e-6;
        params.play = 1.0e-4;
        m_meshes.emplace_back().initialize(params);
        m_meshPoints.push_back(m_castings[0].addPoint((i == 0 ? 0.08 : (i + 0.92) / rotors), 0.5));
    }
    // The side and apex seals drag on the housing.
    m_rotorSealTorque = 3.0;
}

// The piston's skirt has a little room in the bore. The rod, at an angle, presses it to one side, and as that changes
// round it is thrown across and strikes the other: hardest just after it has fired. Adds the force on the bore.
void MechanicalNoise::pistonStep(int cylinder, double dt, double force[Fine]) {
    PistonState &state = m_pistons[cylinder];
    CombustionChamber *chamber = m_engine->getChamber(cylinder);
    Piston *piston = m_engine->getPiston(cylinder);
    const CylinderBank *bank = piston->getCylinderBank();
    ConnectingRod *rod = piston->getRod();

    const double speed = chamber->pistonSpeed();
    const double acceleration = m_started ? (speed - state.axialSpeed) / dt : 0;
    state.axialSpeed = speed;

    double x, y;
    rod->m_body.localToWorld(0, rod->getBigEndLocal(), &x, &y);
    x = piston->m_body.p_x - x;
    y = piston->m_body.p_y - y;
    const double along = x * bank->getDx() + y * bank->getDy();
    const double aside = x * -bank->getDy() + y * bank->getDx();
    if (along <= 0) return;

    const double pressure = chamber->m_system.pressure() - units::pressure(1.0, units::atm);
    const double onRod = pressure * bank->boreSurfaceArea() + state.mass * acceleration;
    const double sideways = onRod * aside / along;

    // Skirt and bore bend some, with oil between them. The oil has to get out of the way of the skirt, the harder the
    // less room is left, so the piston lands on it and doesn't ring.
    constexpr double Stiffness = 4.0e7, Film = 400.0;
    const double damping = 2 * PistonLoss * std::sqrt(Stiffness * state.mass);
    const double room = 0.5 * m_params.pistonClearance * (1 + 0.15 * spread(cylinder));

    // The rings slide over the bore, pressed onto it by themselves, the gas behind them and the skirt.
    const double pressed = mix.sliding * RingRoughness * (RingTension
        + RingGas * std::fmax(pressure, 0.0) * bank->boreSurfaceArea() + 0.3 * std::abs(sideways));
    const double place = piston->m_body.p_x * bank->getDx() + piston->m_body.p_y * bank->getDy() + 10;
    for (int i = 0; i < Fine; ++i) force[i] += pressed * roughness(place + speed * i * dt / Fine, cylinder);

    const double step = dt / SubSteps;
    for (int i = 0; i < SubSteps; ++i) {
        double contact = 0;
        if (state.at > room) contact = std::fmin(-Stiffness * (state.at - room) - damping * state.speed, 0.0);
        else if (state.at < -room) contact = std::fmax(-Stiffness * (state.at + room) - damping * state.speed, 0.0);
        const double left = std::fmax(room - std::abs(state.at), 0.0) / room;
        const double film = -(Film + damping * std::exp(-left / PistonOil)) * state.speed;
        state.speed += (sideways + contact + film) / state.mass * step;
        state.at += state.speed * step;
        force[i / Each] -= mix.pistons * (contact + film) / Each;
    }
}

// Each injector opens once in a cycle, before its intake valve does, for as long as the air drawn in asks for: three
// quarters of the cycle at full load and the redline.
void MechanicalNoise::injectorStep(int cylinder, double speed, double dt, double force[Fine]) {
    Injector &injector = m_injectors[cylinder];
    const Piston *piston = m_engine->getPiston(cylinder);
    const Camshaft *cam = m_engine->getHead(piston->getCylinderBank()->getIndex())->getIntakeCamshaft();
    constexpr double Opens = 130 * constants::pi / 180;   // of the cam, before the lobe's middle
    const double angle = std::remainder(
        cam->getAngle() + cam->getLobeCenterline(piston->getCylinderIndex()) - Opens, 2 * constants::pi);
    const bool passed = (angle > 0) != (injector.before > 0) && std::abs(angle) < 1;
    injector.before = angle;
    if (m_started && passed && speed > 20) {
        const double load = std::clamp(m_engine->getManifoldPressure() / units::pressure(1.0, units::atm), 0.0, 1.5);
        const double cycle = 4 * constants::pi / speed;
        injector.open = std::fmin(
            1.0e-3 + 0.75 * load * 4 * constants::pi / m_engine->getRedline(), 0.9 * cycle);
    }

    for (int i = 0; i < SubSteps; ++i) {
        force[i / Each] += ToHead * InjectorShare * mix.injectors * injector.needle.step(injector.open > 0, dt / SubSteps) / Each;
        injector.open -= dt / SubSteps;
    }
}

// The pressure that each blade carries round passes what stands beside the fan, some 2.7 times as fast as the crank
// turns, and grows with the square of the blades' speed; its change is what is heard. The belt lets the heavy rotor run
// evenly while the crank does not.
double MechanicalNoise::fanStep(double speed, double acceleration, double dt) {
    constexpr double Ratio = 2.7, Belt = 2 * constants::pi * 18, Damping = 0.2;
    m_fanLagSpeed += (Ratio * acceleration - Belt * Belt * m_fanLag - 2 * Damping * Belt * m_fanLagSpeed) * dt;
    m_fanLag += m_fanLagSpeed * dt;
    const double turning = Ratio * speed - m_fanLagSpeed;
    m_fanAngle = std::fmod(m_fanAngle + turning * dt, 2 * constants::pi);

    double field = 0;
    constexpr double Width = 0.11;
    for (double blade : m_blades) {
        double d = std::fmod(m_fanAngle + blade, 2 * constants::pi);
        if (d < 0) d += 2 * constants::pi;
        if (d > constants::pi) d -= 2 * constants::pi;
        if (std::abs(d) < 4 * Width) field += std::exp(-(d * d) / (Width * Width));
    }
    const double change = m_started ? (field - m_fanField) / dt : 0;
    m_fanField = field;
    return change * turning * turning;
}

double MechanicalNoise::step(double dt, double fine[Fine]) {
    std::fill(fine, fine + Fine, 0.0);
    const Crankshaft *crankshaft = m_engine->getOutputCrankshaft();
    const double turning = crankshaft->m_body.v_theta, speed = std::abs(turning);
    if (!std::isfinite(turning)) return 0;
    const double acceleration = m_started ? (speed - m_lastSpeed) / dt : 0;
    m_lastSpeed = speed;
    const double step = dt / SubSteps;

    // What the cams take from the chain or the gears that turn them, at the crank's own speed (Nm).
    double camTorque = 0;
    if (m_castings.empty()) return 0;
    if (m_rotary == nullptr) {
        for (int i = 0; i < m_engine->getCylinderCount(); ++i) {
            const double pressure = m_engine->getChamber(i)->m_system.pressure();
            const double gas = pressure * m_engine->getPiston(i)->getCylinderBank()->boreSurfaceArea();
            double force[Fine];
            std::fill(force, force + Fine, mix.gas * gas);
            pistonStep(i, dt, force);
            pushBlock(m_pistons[i], force);
            if (!m_injectors.empty()) injectorStep(i, speed, dt, pushed(m_pistons[i].head, m_injectors[i].point).at);
        }

        const double camSpeed = turning / 2;
        for (Valve &valve : m_valves) {
            const Piston *piston = m_engine->getPiston(valve.cylinder);
            CylinderHead *cylinderHead = m_engine->getHead(piston->getCylinderBank()->getIndex());
            Camshaft *cam = cylinderHead->camshaftOf(piston->getCylinderIndex(), valve.side == 0);
            const CamProfile &profile = profileOf(cam);
            double angle = std::fmod(cam->getAngle() + cam->getLobeCenterline(piston->getCylinderIndex()), 2 * constants::pi);
            if (angle < 0) angle += 2 * constants::pi;
            if (angle >= constants::pi) angle -= 2 * constants::pi;

            const double pressure = m_engine->getChamber(valve.cylinder)->m_system.pressure() - units::pressure(1.0, units::atm);
            // Shut, with the cam's round side to it: the same all the way through the step.
            const double turned = camSpeed * dt;
            const double gap = valve.motion.gap() - 1e-6;
            if (valve.wasShut && !valve.motion.isShut()) valve.turned = std::fmod(valve.turned + valve.turns, 2 * constants::pi);
            valve.wasShut = valve.motion.isShut();
            if (valve.motion.isShut() && profile.at(angle).lift < gap && profile.at(angle + turned).lift < gap) {
                valve.motion.step(profile.at(angle), pressure, dt);
                continue;
            }
            double taken = 0;
            double shaken[Fine] = {};
            // The valve and its seat are never quite round, so it lands on one side first, and softer or harder.
            const double leans = 0.5 + 0.4 * std::sin(valve.turned);
            const double hard = 1 + 0.25 * std::sin(2 * valve.turned + 1) + 0.12 * std::sin(3 * valve.turned);
            // The follower slides over a cam some 17 mm round its middle.
            constexpr double CamRadius = 0.017;
            const unsigned int face = 1000 + static_cast<unsigned int>(&valve - m_valves.data());
            for (int i = 0; i < SubSteps; ++i) {
                CamProfile::Motion motion = profile.at(angle + camSpeed * i * step);
                motion.speed *= camSpeed;
                shaken[i / Each] += ToHead * mix.valves * hard * valve.motion.step(motion, pressure, step) / Each;
                if (i % Each == 0 && mix.sliding > 0) {
                    shaken[i / Each] += ToHead * mix.sliding * CamRoughness * valve.motion.camForce()
                        * roughness(1 + CamRadius * (angle + camSpeed * i * step), face);
                }
                taken += valve.motion.camForce() * motion.speed;
            }
            Forces &one = pushed(m_pistons[valve.cylinder].head, valve.point);
            for (int i = 0; i < Fine; ++i) one.at[i] = shaken[i] * leans;
            Forces &other = pushed(m_pistons[valve.cylinder].head, valve.across);
            for (int i = 0; i < Fine; ++i) other.at[i] = shaken[i] * (1 - leans);
            if (speed > 1) camTorque += taken / SubSteps / speed;
        }
    }
    else {
        for (int i = 0; i < m_rotary->getRotorCount(); ++i) {
            const WankelCombustionChamber *chamber = m_rotary->getRotorChamber(i);
            const WankelRotor *rotor = m_rotary->getRotor(i);
            // Each face presses the housing apart as it presses the rotor onto its shaft.
            double gas = 0;
            for (int j = 0; j < 3; ++j) gas += chamber->m_chambers[j].pressure() * rotor->getFlankArea();
            double force[Fine];
            std::fill(force, force + Fine, mix.gas * gas);
            // The three apex seals slide round the housing, a third as fast as the shaft turns, pressed onto it as rings are.
            const double pressed = mix.sliding * RingRoughness * (RingTension / 3
                + RingGas * std::fmax(gas / rotor->getFlankArea() / 3 - units::pressure(1.0, units::atm), 0.0) * rotor->getFlankArea());
            const double turn = std::fmod(std::abs(crankshaft->m_body.theta) / 3, 2 * constants::pi);
            for (int seal = 0; seal < 3; ++seal) {
                const double from = std::fmod(turn + (seal + 0.5 * i) * 2 * constants::pi / 3, 2 * constants::pi);
                for (int j = 0; j < Fine; ++j) {
                    force[j] += pressed * roughness(1 + rotor->getRadius() * (from + speed / 3 * j * dt / Fine), i);
                }
            }
            pushBlock(m_pistons[i], force);
        }
    }

    const double angle = std::fmod(std::abs(crankshaft->m_body.theta), 2 * constants::pi);
    for (size_t i = 0; i < m_meshes.size(); ++i) {
        ToothMesh &mesh = m_meshes[i];
        const ToothMesh::Parameters &params = mesh.parameters();
        const double torque = (m_rotary != nullptr) ? m_rotorSealTorque / 3 : camTorque;
        // The second rotor's gear is at another place in its teeth.
        const double from = angle + ((m_rotary != nullptr)
            ? m_rotary->getCrankshaft(0)->getRodJournalAngle(m_rotary->getRotor(static_cast<int>(i))->getRodJournal()) : 0);
        // A rotary's fixed gears are bolted to its thick side housings.
        const bool rotary = m_rotary != nullptr;
        Forces &forces = pushed(rotary ? 0 : static_cast<int>(m_castings.size()) - 1, m_meshPoints[i]);
        for (int j = 0; j < SubSteps; ++j) {
            forces.at[j / Each] += (rotary ? ToBlock : ToCover) * mix.drives
                * mesh.step(from + speed * j * step, speed, acceleration, torque / params.radius, step) / Each;
        }
    }

    for (int i = 0; i < Fine; ++i) {
        for (const Forces &forces : m_forces) m_castings[forces.casting].push(forces.point, forces.at[i]);
        for (Casting &casting : m_castings) fine[i] += casting.step();
    }
    m_forces.clear();
    if (m_params.accessoryVolume > 0) {
        const double fan = PascalPerFanForce * mix.fan * m_params.accessoryVolume * fanStep(speed, acceleration, dt);
        for (int i = 0; i < Fine; ++i) fine[i] += m_lastFan + (fan - m_lastFan) * (i + 1) / Fine;
        m_lastFan = fan;
    }
    m_started = true;
    double sum = 0;
    for (int i = 0; i < Fine; ++i) sum += fine[i];
    return sum / Fine;
}
