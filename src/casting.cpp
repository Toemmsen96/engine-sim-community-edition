#include "../include/casting.h"

#include "../include/constants.h"

#include <algorithm>
#include <cmath>
#include <complex>

namespace {
    constexpr double AirDensity = 1.2, SpeedOfSound = 343.0;

    // The sum over one side of a vibration's shape sin(m pi s), each part heard as much earlier as it is nearer.
    // `phase` is from one end to the other, counted from the middle.
    std::complex<double> heardAlong(int m, double phase) {
        std::complex<double> sum = 0;
        constexpr int Parts = 96;
        for (int i = 0; i < Parts; ++i) {
            const double s = (i + 0.5) / Parts;
            sum += std::sin(m * constants::pi * s) * std::polar(1.0, phase * (s - 0.5));
        }
        return sum / static_cast<double>(Parts);
    }
}

void Casting::initialize(const Parameters &params, double dt) {
    m_params = params;
    m_modes.clear();
    m_points.clear();

    for (int m = 1; m <= 40; ++m) {
        for (int n = 1; n <= 40; ++n) {
            const double frequency = 0.5 * constants::pi * params.bending
                * (std::pow(m / params.length, 2.0) + std::pow(n / params.width, 2.0));
            if (frequency <= std::fmin(params.highest, 0.42 / dt)) m_modes.push_back({ m, n, frequency });
        }
    }
    std::sort(m_modes.begin(), m_modes.end(), [](const Mode &a, const Mode &b) { return a.frequency < b.frequency; });

    const size_t count = m_modes.size();
    for (auto *x : { &m_force, &m_now, &m_before, &m_a1, &m_a2, &m_b, &m_heard }) x->assign(count, 0.0f);
    const double area = params.length * params.width;
    const double mass = params.massPerArea * area / 4;
    for (size_t i = 0; i < count; ++i) {
        const Mode &mode = m_modes[i];
        const double w = 2 * constants::pi * mode.frequency;
        const double decay = 0.5 * params.loss * w;
        const double swing = std::sqrt(w * w - decay * decay);
        const double r = std::exp(-decay * dt);
        m_a1[i] = static_cast<float>(2 * r * std::cos(swing * dt));
        m_a2[i] = static_cast<float>(-r * r);
        m_b[i] = static_cast<float>(r * std::sin(swing * dt) * dt / (swing * mass));

        // What reaches a listener from the vibration at its own pitch: the mean over some directions, with the sign it
        // has in the first. Neighbouring ones partly undo each other as they do in the air.
        double power = 0, sign = 1;
        constexpr double Directions[][2] = { { 0.35, 0.25 }, { 0.6, -0.3 }, { -0.2, 0.7 }, { 0.8, 0.45 } };
        for (int j = 0; j < 4; ++j) {
            const double k = w / SpeedOfSound;
            const std::complex<double> sum = heardAlong(mode.m, k * params.length * Directions[j][0])
                * heardAlong(mode.n, k * params.width * Directions[j][1]);
            power += std::norm(sum) / 4;
            if (j == 0) sign = (std::abs(sum.real()) > std::abs(sum.imag()) ? sum.real() : sum.imag()) < 0 ? -1 : 1;
        }
        m_heard[i] = static_cast<float>(sign * AirDensity * area / (2 * constants::pi) * std::sqrt(power) / (dt * dt));
    }
}

int Casting::addPoint(double along, double across) {
    std::vector<float> &point = m_points.emplace_back();
    for (const Mode &mode : m_modes) {
        point.push_back(static_cast<float>(
            std::sin(mode.m * constants::pi * along) * std::sin(mode.n * constants::pi * across)));
    }
    return static_cast<int>(m_points.size()) - 1;
}

void Casting::push(int point, double force) {
    const float f = static_cast<float>(force);
    const float *share = m_points[point].data();
    float *sum = m_force.data();
    for (size_t i = 0, n = m_force.size(); i < n; ++i) sum[i] += f * share[i];
}

double Casting::step() {
    float *force = m_force.data(), *now = m_now.data(), *before = m_before.data();
    const float *a1 = m_a1.data(), *a2 = m_a2.data(), *b = m_b.data(), *heard = m_heard.data();
    float pressure = 0;
    for (size_t i = 0, n = m_force.size(); i < n; ++i) {
        float next = a1[i] * now[i] + a2[i] * before[i] + b[i] * force[i];
        if (std::fabs(next) < 1e-25f) next = 0;
        // Heard by how fast its speed changes.
        pressure += heard[i] * (next - 2 * now[i] + before[i]);
        before[i] = now[i];
        now[i] = next;
        force[i] = 0;
    }
    return pressure;
}
