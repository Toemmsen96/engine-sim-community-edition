#include "../include/hose.h"

#include "../include/constants.h"

#include <cmath>

namespace {
    // 5 mm of silicone rubber (kg/m^2), how fast sound runs around it (m/s), and how much of its swing it loses.
    constexpr double Mass = 6.0, SoundSpeed = 65.0, Loss = 0.15;
}

void Hose::initialize(double diameter, double length) {
    *this = Hose();
    m_radius = diameter / 2;
    m_length = std::fmin(length, Longest);
}

void Hose::step(double pressure, double dt) {
    if (m_mean <= 0) m_mean = pressure;
    m_mean += (pressure - m_mean) * std::fmin(dt / 0.02, 1.0);
    const double breathing = SoundSpeed / m_radius;
    const double push = (pressure - m_mean) / Mass - 2 * Loss * breathing * m_speed - breathing * breathing * m_out;
    m_speed += push * dt;
    m_out += m_speed * dt;
    // As a small source that swells and shrinks: the air's density times how the volume accelerates.
    m_sound += 1.2 * 2 * constants::pi * m_radius * m_length * push / (4 * constants::pi);
    ++m_steps;
}

double Hose::takeSound() {
    const double sound = m_steps > 0 ? m_sound / m_steps : 0;
    m_sound = 0;
    m_steps = 0;
    return sound;
}
