#include "../include/tooth_mesh.h"

#include "../include/constants.h"

#include <algorithm>
#include <cmath>

void ToothMesh::initialize(const Parameters &params) {
    m_params = params;
    m_critical = 2 * std::sqrt(params.stiffness * params.mass);
    m_ahead = m_closing = m_lastError = m_force = 0;
    m_started = false;

    // Each tooth off by its own amount, spread evenly over the range (the golden ratio's multiples): the same in every
    // turn, as in the metal.
    const int teeth = std::max(static_cast<int>(std::lround(params.teeth)), 0);
    m_toothErrors.assign(teeth, 0.0);
    for (int i = 0; i < teeth; ++i) {
        const double x = (i + 1) * 0.6180339887498949;
        m_toothErrors[i] = params.toothError * (2 * (x - std::floor(x)) - 1);
    }
}

// Where the teeth push the driven side to, `tooth` teeth on in the turn, and how stiff they are there.
double ToothMesh::errorAt(double tooth, double *stiffness) const {
    const int count = static_cast<int>(m_toothErrors.size());
    const double whole = std::floor(tooth), t = tooth - whole;
    const int i = ((static_cast<int>(whole) % count) + count) % count, j = (i + 1) % count;

    // The next tooth takes over smoothly.
    const double blend = 0.5 - 0.5 * std::cos(constants::pi * t);
    double error = m_toothErrors[i] * (1 - blend) + m_toothErrors[j] * blend;
    if (m_params.chain) {
        // A chain's pull comes closer to the middle of the sprocket between two rollers than at one.
        const double half = constants::pi / count;
        error -= m_params.error * (1 - std::cos((2 * t - 1) * half)) / (1 - std::cos(half));
        *stiffness = m_params.stiffness;
    }
    else {
        const double x = 2 * t - 1;
        error -= m_params.error * x * x;
        // One pair more from the start of each tooth's way on, taken up and let go over a twelfth of it.
        const double edge = 1.0 / 12;
        const double in = std::clamp(t / edge, 0.0, 1.0), out = std::clamp((m_params.shared - t) / edge + 1, 0.0, 1.0);
        const double both = std::fmin(in * in * (3 - 2 * in), out * out * (3 - 2 * out));
        *stiffness = m_params.stiffness * (1 - m_params.stiffnessSwing * (1 - both));
    }
    return error;
}

double ToothMesh::step(double angle, double speed, double acceleration, double load, double dt) {
    if (m_toothErrors.empty()) return 0;

    const double tooth = angle * m_toothErrors.size() / (2 * constants::pi);
    double stiffness = 0;
    const double error = errorAt(tooth, &stiffness);
    if (!m_started) {
        m_ahead = load / m_params.stiffness - error;
        m_closing = 0;
        m_lastError = error;
        m_started = true;
    }
    const double squeeze = m_ahead + error;
    const double rate = m_closing + (error - m_lastError) / dt;
    m_lastError = error;

    const double damping = m_params.damping * m_critical;
    if (m_params.play <= 0) m_force = stiffness * squeeze + damping * rate;
    else if (squeeze > 0) m_force = std::fmax(stiffness * squeeze + damping * rate, 0.0);
    else if (squeeze < -m_params.play) m_force = std::fmin(stiffness * (squeeze + m_params.play) + damping * rate, 0.0);
    // Between the flanks only the oil holds them, the harder the less of it there is left to squeeze out.
    else {
        const double nearest = std::fmin(-squeeze, squeeze + m_params.play) / m_params.play;
        m_force = damping * rate * std::fmin(0.02 / (nearest + 0.03), 1.0);
    }

    m_closing += (m_params.radius * acceleration - (m_force - load) / m_params.mass) * dt;
    m_ahead += m_closing * dt;

    double strike = 0;
    if (m_params.linkMass > 0) {
        // Each roller meets its tooth at an angle, and is stopped within a twelfth of a tooth's way.
        const double t = tooth - std::floor(tooth);
        constexpr double Way = 1.0 / 12;
        if (t < Way && speed != 0) {
            const double pitch = 2 * constants::pi * m_params.radius / m_toothErrors.size();
            const double impact = std::abs(speed) * pitch * std::sin(constants::pi / m_toothErrors.size() + 0.3);
            const double lasts = Way * pitch / (std::abs(speed) * m_params.radius);
            strike = m_params.linkMass * impact / lasts * (1 - std::cos(2 * constants::pi * t / Way));
        }
    }
    return m_force - load + strike;
}
