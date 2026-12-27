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

    constexpr double StiffBelow = 500.0;
    // Of a cast iron or alloy block some 7 mm thick, a head, and thin covers (Hz).
    constexpr double Coincidence[MechanicalNoise::Channels] = { 1700.0, 2500.0, 4000.0, 1.0 };
    // How loud a force shakes the parts, in the synthesizer's samples: with mechanical_volume 1, about what is heard 1 m
    // from an engine bay.
    constexpr double SamplePerNewton = 0.022;
    // How much more the same force shakes the head's thin covers and the timing cover than the heavy block. Set so that
    // a Honda with solid lifters and open throttle bodies has as much of its sound above 1.5 kHz at idle as a recording
    // of one has (13 dB below the whole).
    constexpr double Mobility[] = { 1.0, 8.0, 6.0 };
    // And of a light injector in the open on its rail, compared to the head.
    constexpr double InjectorMobility = 4.0;
    constexpr double SamplePerFanForce = 4.5e-10;

    // Between -1 and 1, spread evenly and the same every time: how far a part is off what it was meant to be.
    double spread(int i) {
        const double x = (i + 1) * 0.6180339887498949;
        return 2 * (x - std::floor(x)) - 1;
    }
}

void MechanicalNoise::initialize(Engine *engine, double frequency) {
    m_engine = engine;
    m_params = engine->getMechanics();
    m_valves.clear();
    m_pistons.clear();
    m_injectors.clear();
    m_profiles.clear();
    m_meshes.clear();
    m_started = false;

    m_rotary = dynamic_cast<WankelEngine *>(engine);
    if (m_rotary != nullptr) initializeRotary(m_rotary);
    else initializePistonEngine();

    // An alternator's fan has its blades at uneven distances, so that it whirrs instead of whistling at one note.
    constexpr int Blades = 12;
    m_blades.assign(Blades, 0.0);
    for (int i = 0; i < Blades; ++i) m_blades[i] = 2 * constants::pi * (i + 0.22 * spread(i)) / Blades;
    m_fanAngle = m_fanLag = m_fanLagSpeed = m_fanField = 0;

    for (int i = 0; i < Channels; ++i) {
        for (int j = 0; j < 2; ++j) {
            m_highPassAlpha[i][j] = 1 - std::exp(-2 * constants::pi * (j == 0 ? StiffBelow : Coincidence[i]) / frequency);
            m_highPass[i][j] = 0;
        }
    }
}

// A wall is heard by how fast it moves, and worse the lower the sound is below the pitch at which waves in the wall run
// as fast as in the air (coincidence): there the air slips from its crests into its hollows. Below its lowest vibration
// it only gives way to the force, and moves as fast as that changes.
double MechanicalNoise::radiated(int channel, double force) {
    for (int j = 0; j < 2; ++j) {
        double &low = m_highPass[channel][j];
        if (!m_started) low = (j == 0) ? force : 0;
        low += m_highPassAlpha[channel][j] * (force - low);
        force -= low;
    }
    return SamplePerNewton * Mobility[channel] * force;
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

    for (int i = 0; i < cylinders; ++i) {
        Piston *piston = m_engine->getPiston(i);
        CylinderHead *head = m_engine->getHead(piston->getCylinderBank()->getIndex());
        const double bore = piston->getCylinderBank()->getBore();
        m_pistons[i].mass = piston->getMass();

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
        m_meshes.emplace_back().initialize(params);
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
    }
}

void MechanicalNoise::initializeRotary(WankelEngine *engine) {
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
    }
    // The side and apex seals drag on the housing.
    m_rotorSealTorque = 3.0;
}

// The piston's skirt has a little room in the bore. The rod, at an angle, presses it to one side, and as that changes
// round it is thrown across and strikes the other: hardest just after it has fired. Gives the force on the bore.
double MechanicalNoise::pistonStep(int cylinder, double dt) {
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
    if (along <= 0) return 0;

    const double pressure = chamber->m_system.pressure() - units::pressure(1.0, units::atm);
    const double onRod = pressure * bank->boreSurfaceArea() + state.mass * acceleration;
    const double sideways = onRod * aside / along;

    // Skirt and bore bend some, with oil between them.
    constexpr double Stiffness = 4.0e7, Film = 400.0;
    const double damping = 2 * 0.25 * std::sqrt(Stiffness * state.mass);
    const double room = 0.5 * m_params.pistonClearance * (1 + 0.15 * spread(cylinder));

    double sum = 0;
    const double step = dt / SubSteps;
    for (int i = 0; i < SubSteps; ++i) {
        double contact = 0;
        if (state.at > room) contact = std::fmin(-Stiffness * (state.at - room) - damping * state.speed, 0.0);
        else if (state.at < -room) contact = std::fmax(-Stiffness * (state.at + room) - damping * state.speed, 0.0);
        const double film = -Film * state.speed;
        state.speed += (sideways + contact + film) / state.mass * step;
        state.at += state.speed * step;
        sum -= contact + film;
    }
    return sum / SubSteps;
}

// Each injector opens once in a cycle, before its intake valve does, for as long as the air drawn in asks for: three
// quarters of the cycle at full load and the redline.
double MechanicalNoise::injectorStep(int cylinder, double speed, double dt) {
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

    double sum = 0;
    for (int i = 0; i < SubSteps; ++i) {
        sum += injector.needle.step(injector.open > 0, dt / SubSteps);
        injector.open -= dt / SubSteps;
    }
    return sum / SubSteps;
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

void MechanicalNoise::step(double dt, double *channels) {
    double &block = channels[0], &head = channels[1], &cover = channels[2], &air = channels[3];
    block = head = cover = air = 0;

    const Crankshaft *crankshaft = m_engine->getOutputCrankshaft();
    const double turning = crankshaft->m_body.v_theta, speed = std::abs(turning);
    if (!std::isfinite(turning)) return;
    const double acceleration = m_started ? (speed - m_lastSpeed) / dt : 0;
    m_lastSpeed = speed;
    const double step = dt / SubSteps;

    // What the cams take from the chain or the gears that turn them, at the crank's own speed (Nm).
    double camTorque = 0;
    if (m_rotary == nullptr) {
        for (int i = 0; i < m_engine->getCylinderCount(); ++i) {
            const double pressure = m_engine->getChamber(i)->m_system.pressure();
            block += mix.gas * pressure * m_engine->getPiston(i)->getCylinderBank()->boreSurfaceArea();
            block += mix.pistons * pistonStep(i, dt);
            if (!m_injectors.empty()) head += InjectorMobility * mix.injectors * injectorStep(i, speed, dt);
        }

        const double camSpeed = turning / 2;
        for (Valve &valve : m_valves) {
            const Piston *piston = m_engine->getPiston(valve.cylinder);
            CylinderHead *cylinderHead = m_engine->getHead(piston->getCylinderBank()->getIndex());
            Camshaft *cam = (valve.side == 0) ? cylinderHead->getIntakeCamshaft() : cylinderHead->getExhaustCamshaft();
            const CamProfile &profile = profileOf(cam);
            double angle = std::fmod(cam->getAngle() + cam->getLobeCenterline(piston->getCylinderIndex()), 2 * constants::pi);
            if (angle < 0) angle += 2 * constants::pi;
            if (angle >= constants::pi) angle -= 2 * constants::pi;

            const double pressure = m_engine->getChamber(valve.cylinder)->m_system.pressure() - units::pressure(1.0, units::atm);
            // Shut, with the cam's round side to it: the same all the way through the step.
            const double turned = camSpeed * dt;
            const double gap = valve.motion.gap() - 1e-6;
            if (valve.motion.isShut() && profile.at(angle).lift < gap && profile.at(angle + turned).lift < gap) {
                valve.motion.step(profile.at(angle), pressure, dt);
                continue;
            }
            double force = 0, taken = 0;
            for (int i = 0; i < SubSteps; ++i) {
                CamProfile::Motion motion = profile.at(angle + camSpeed * i * step);
                motion.speed *= camSpeed;
                force += valve.motion.step(motion, pressure, step);
                taken += valve.motion.camForce() * motion.speed;
            }
            head += mix.valves * force / SubSteps;
            if (speed > 1) camTorque += taken / SubSteps / speed;
        }
    }
    else {
        for (int i = 0; i < m_rotary->getRotorCount(); ++i) {
            const WankelCombustionChamber *chamber = m_rotary->getRotorChamber(i);
            const WankelRotor *rotor = m_rotary->getRotor(i);
            // Each face presses the housing apart as it presses the rotor onto its shaft.
            for (int j = 0; j < 3; ++j) block += mix.gas * chamber->m_chambers[j].pressure() * rotor->getFlankArea();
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
        double force = 0;
        for (int j = 0; j < SubSteps; ++j) {
            force += mesh.step(from + speed * j * step, speed, acceleration, torque / params.radius, step);
        }
        // A rotary's fixed gears are bolted to its thick side housings.
        (m_rotary != nullptr ? block : cover) += mix.drives * force / SubSteps;
    }

    if (m_params.accessoryVolume > 0) {
        air = SamplePerFanForce * mix.fan * m_params.accessoryVolume * fanStep(speed, acceleration, dt);
    }
    for (int i = 0; i < 3; ++i) channels[i] = radiated(i, channels[i]);
    m_started = true;
}

// How a cast block, bolted to the car, with oil, gaskets and covers on it, answers a force: it is stiff below some
// 600 Hz, and shakes in its own shapes above, each for a few milliseconds. Neighbouring shapes move against each other.
std::vector<ModalFilter::Mode> MechanicalNoise::blockModes() {
    return {
        { 640.0, 0.010, 0.5 }, { 1080.0, 0.008, -0.6 }, { 1630.0, 0.007, 0.8 }, { 2270.0, 0.006, -0.7 },
        { 3090.0, 0.005, 0.55 }, { 4210.0, 0.004, -0.45 }, { 5570.0, 0.003, 0.3 } };
}

// The head and the thin cover over its cams.
std::vector<ModalFilter::Mode> MechanicalNoise::headModes() {
    return {
        { 890.0, 0.008, 0.35 }, { 1420.0, 0.007, -0.5 }, { 2130.0, 0.006, 0.7 }, { 2980.0, 0.005, -0.8 },
        { 3870.0, 0.0045, 0.85 }, { 4960.0, 0.004, -0.8 }, { 6240.0, 0.0035, 0.7 }, { 7650.0, 0.003, -0.55 } };
}

// The timing cover, a wide thin casting.
std::vector<ModalFilter::Mode> MechanicalNoise::coverModes() {
    return {
        { 520.0, 0.012, 0.4 }, { 870.0, 0.010, -0.6 }, { 1310.0, 0.008, 0.7 }, { 1960.0, 0.007, -0.75 },
        { 2740.0, 0.006, 0.7 }, { 3650.0, 0.005, -0.6 }, { 4880.0, 0.004, 0.45 } };
}
