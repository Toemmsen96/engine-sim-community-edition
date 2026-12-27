#include "../include/direct_throttle_linkage.h"

#include "../include/engine.h"

#include <algorithm>
#include <cmath>

DirectThrottleLinkage::DirectThrottleLinkage() {
    m_gamma = 1.0;
    m_throttlePosition = m_target = m_lever = 1.0;
}

DirectThrottleLinkage::~DirectThrottleLinkage() {
    /* void */
}

void DirectThrottleLinkage::initialize(const Parameters &params) {
    m_gamma = params.gamma;
}

void DirectThrottleLinkage::setSpeedControl(double s) {
    Throttle::setSpeedControl(s);
    m_target = 1 - std::pow(s, m_gamma);
}

double DirectThrottleLinkage::leverFor(double position) const {
    return std::pow(std::clamp(1 - position, 0.0, 1.0), 1 / m_gamma);
}

void DirectThrottleLinkage::update(double dt, Engine *engine) {
    Throttle::update(dt, engine);

    // Two low-passes of 20 ms: a throttle kicked open or let go takes some 80 ms, as a real one does. One that jumps
    // open from one step to the next lets the air crash into the vacuum behind it, a bang at full scale in the
    // intake's sound, and the app sets it anew only 60 times a second.
    constexpr double Lag = 0.02;
    const double follow = 1 - std::exp(-dt / Lag);
    m_lever += follow * (m_target - m_lever);
    m_throttlePosition += follow * (m_lever - m_throttlePosition);
    engine->setThrottle(m_throttlePosition);
}
