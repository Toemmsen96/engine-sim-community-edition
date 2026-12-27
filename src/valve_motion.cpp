#include "../include/valve_motion.h"

#include "../include/constants.h"

#include <algorithm>
#include <cmath>

void CamProfile::initialize(const Camshaft &cam, double rampHeight, double rampSlope) {
    m_rampHeight = rampHeight;
    m_step = 2 * constants::pi / Samples;
    m_lift.assign(Samples, 0.0);
    m_slope.assign(Samples, 0.0);

    // The lobe's own samples, joined by a curve that is smooth in its slope and its bend (a natural cubic spline).
    const Function *profile = cam.getLobeProfile();
    const int n = profile->getSampleCount();
    if (n < 3) return;
    std::vector<double> bend(n, 0.0), work(n, 0.0);
    for (int i = 1; i < n - 1; ++i) {
        const double h0 = profile->getSampleX(i) - profile->getSampleX(i - 1);
        const double h1 = profile->getSampleX(i + 1) - profile->getSampleX(i);
        const double p = h0 / (h0 + h1) * bend[i - 1] + 2;
        bend[i] = (h0 / (h0 + h1) - 1) / p;
        work[i] = (profile->getSampleY(i + 1) - profile->getSampleY(i)) / h1
            - (profile->getSampleY(i) - profile->getSampleY(i - 1)) / h0;
        work[i] = (6 * work[i] / (h0 + h1) - h0 / (h0 + h1) * work[i - 1]) / p;
    }
    for (int i = n - 2; i >= 0; --i) bend[i] = bend[i] * bend[i + 1] + work[i];

    int k = 0;
    for (int i = 0; i < Samples; ++i) {
        const double x = -constants::pi + i * m_step;
        if (x <= profile->getSampleX(0) || x >= profile->getSampleX(n - 1)) continue;
        while (k < n - 2 && profile->getSampleX(k + 1) < x) ++k;
        const double h = profile->getSampleX(k + 1) - profile->getSampleX(k);
        const double b = (x - profile->getSampleX(k)) / h, a = 1 - b;
        const double y0 = profile->getSampleY(k), y1 = profile->getSampleY(k + 1);
        m_lift[i] = std::fmax(
            a * y0 + b * y1 + ((a * a * a - a) * bend[k] + (b * b * b - b) * bend[k + 1]) * h * h / 6, 0.0);
    }

    // The ramps, from where the lobe lifts less in a step than they do.
    const double perStep = rampSlope * m_step;
    const int top = Samples / 2;
    for (const int way : { -1, 1 }) {
        int i = top;
        while (i > 1 && i < Samples - 2 && m_lift[i] > 0
            && (m_lift[i] > 0.1 * m_lift[top] || m_lift[i] - m_lift[i + way] > perStep)) i += way;
        double y = m_lift[i];
        for (i += way; i >= 0 && i < Samples; i += way) {
            y = std::fmax(y - perStep, -rampHeight);
            m_lift[i] = y;
        }
    }
    // The corners where the ramps begin and end are rounded over about a degree and a half of the cam.
    for (int pass = 0; pass < 6; ++pass) {
        double before = m_lift[Samples - 1];
        for (int i = 0; i < Samples; ++i) {
            const double here = m_lift[i];
            m_lift[i] = 0.25 * before + 0.5 * here + 0.25 * m_lift[(i + 1) % Samples];
            before = here;
        }
    }
    for (int i = 0; i < Samples; ++i) {
        m_slope[i] = (m_lift[(i + 1) % Samples] - m_lift[(i + Samples - 1) % Samples]) / (2 * m_step);
    }
}

CamProfile::Motion CamProfile::at(double angle) const {
    if (m_lift.empty()) return {};
    const double x = (angle + constants::pi) / m_step;
    const double whole = std::floor(x), t = x - whole;
    const int i = ((static_cast<int>(whole) % Samples) + Samples) % Samples, j = (i + 1) % Samples;
    const double s0 = m_slope[i] * m_step, s1 = m_slope[j] * m_step, d = m_lift[j] - m_lift[i];

    Motion motion;
    motion.lift = m_lift[i] + t * (s0 + t * ((3 * d - 2 * s0 - s1) + t * (s0 + s1 - 2 * d)));
    motion.speed = (s0 + t * (2 * (3 * d - 2 * s0 - s1) + 3 * t * (s0 + s1 - 2 * d))) / m_step;
    return motion;
}

void ValveMotion::initialize(const Parameters &params) {
    m_params = params;
    m_gap = params.lash - params.ramp;
    m_lift = m_speed = m_camForce = m_seatingSpeed = 0;
    m_started = false;
    // Steel on steel, with a film of oil between.
    m_seatDamping = 2 * 0.12 * std::sqrt(params.seatStiffness * params.mass);
    m_trainDamping = 2 * 0.1 * std::sqrt(params.stiffness * params.mass);
}

double ValveMotion::step(const CamProfile::Motion &cam, double pressure, double dt) {
    const bool hydraulic = m_params.lash <= 0;
    if (!m_started) {
        // Where the cam holds it.
        m_lift = std::fmax(cam.lift - m_gap, 0.0);
        m_speed = (m_lift > 0) ? cam.speed : 0;
        m_started = true;
    }

    // The gas presses a shut valve a little into its seat, and a hydraulic lifter gives way as it does.
    if (hydraulic && m_lift <= 0 && cam.lift <= -0.99 * m_params.ramp) {
        m_gap = std::fmax(m_gap, cam.lift - m_lift);
    }
    const double asked = cam.lift - m_gap;

    m_camForce = 0;
    if (asked > m_lift) {
        m_camForce = std::fmax(m_params.stiffness * (asked - m_lift) + m_trainDamping * (cam.speed - m_speed), 0.0);
    }
    else if (m_lift <= 0 && std::abs(m_speed) < 1e-5 && asked < m_lift + 1e-9) {
        // Shut, and at rest: nothing moves until the cam comes round.
        m_speed = 0;
        m_lift = -std::fmax(m_params.springPreload + m_params.area * pressure, 0.0) / m_params.seatStiffness;
        if (hydraulic) m_gap = std::fmin(std::fmax(m_gap - Refill * dt, cam.lift - m_lift), MostGap);
        return 0;
    }
    if (hydraulic) {
        m_gap = (m_camForce > 0)
            ? m_gap + LeakDown * m_camForce * dt
            : std::fmax(m_gap - Refill * dt, cam.lift - m_lift);
        m_gap = std::fmin(m_gap, MostGap);
    }

    double force = m_camForce - m_params.springPreload - m_params.springRate * m_lift;
    // The gas holds the valve shut until it has flowed past it.
    const double shutter = std::fmax(1 - m_lift / 1e-3, 0.0);
    if (m_params.area > 0) force -= m_params.area * shutter * pressure;
    if (m_lift < 0) force += std::fmax(-m_params.seatStiffness * m_lift - m_seatDamping * m_speed, 0.0);

    const bool above = m_lift > 0;
    m_speed += force / m_params.mass * dt;
    m_lift += m_speed * dt;
    if (above && m_lift <= 0) m_seatingSpeed = -m_speed;
    return force;
}
