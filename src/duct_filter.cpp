#include "../include/duct_filter.h"

#include "../include/constants.h"

#include <algorithm>
#include <cmath>

namespace {

// Coefficient of a one-pole low-pass with this cutoff.
float lowPassCoefficient(double cutoff, double sampleRate) {
    return static_cast<float>(1.0 - std::exp(-2.0 * constants::pi * cutoff / sampleRate));
}

}

namespace {


// The most a part of a wave may arrive sooner or later than its time, in samples, and how fast the delay may
// change: half a sample each sample.
constexpr float MaxShift = 24.0f, MaxShiftRate = 0.5f;
// The pressure that sets the delay is smoothed above this, so the shift follows the pulse, not its hiss.
constexpr double ShiftCutoffHz = 3000.0;

}

void DuctFilter::DelayLine::initialize(double delay, double samplesPerPascal, double sampleRate) {
    delay = std::max(delay, 1.0);  // at least a sample, so that no junction feeds itself instantly
    this->delay = delay;
    whole = static_cast<int>(delay);
    fraction = static_cast<float>(delay - whole);
    this->samplesPerPascal = static_cast<float>(samplesPerPascal);
    // Never so much sooner that it would arrive before it left.
    maxShift = samplesPerPascal > 0 ? std::min(MaxShift, static_cast<float>(delay) - 1.0f) : 0.0f;
    buffer.assign(whole + static_cast<int>(MaxShift) + 4, 0.0f);
    write = 0;
    shift = 0;
    smoothed = 0;
    smoothing = static_cast<float>(1.0 - std::exp(-2 * constants::pi * ShiftCutoffHz / sampleRate));
}

float DuctFilter::DelayLine::at(double samplesAgo) const {
    const int n = static_cast<int>(buffer.size());
    const int i = static_cast<int>(samplesAgo);
    const float t = static_cast<float>(samplesAgo - i);
    // The latest sample counts as one ago, as each section's wave takes at least a sample.
    const float a = buffer[((write + 1 - i) % n + n) % n];
    const float b = buffer[((write - i) % n + n) % n];
    return a + (b - a) * t;
}

float DuctFilter::DelayLine::read() {
    if (maxShift <= 0) return at(delay);

    // What arrives now left later, the stronger its pressure: the pressure about to arrive sets how much.
    smoothed += (at(delay) - smoothed) * smoothing;
    const float target = std::clamp(samplesPerPascal * smoothed, -MaxShift, maxShift);
    shift += std::clamp(target - shift, -MaxShiftRate, MaxShiftRate);
    return at(delay - shift);
}

void DuctFilter::DelayLine::push(float sample) {
    write = (write + 1) % static_cast<int>(buffer.size());
    buffer[write] = sample;
}

DuctFilter::DuctFilter() {
    m_sourceReflection = 0;
    m_openEndCoefficient = 1;
    m_openEndLowPass = 0;
    m_radiation = 0;
    m_lastOutflow = 0;
    m_dcCoefficient = 0;
    m_dc = 0;
    m_machCoefficient = 1;
    m_mach = 0;
}

DuctFilter::~DuctFilter() {
    /* void */
}

void DuctFilter::initialize(
    const std::vector<Section> &sections,
    double speedOfSound,
    double sampleRate,
    double sourceReflection,
    double nonlinearity)
{
    m_sections.assign(sections.size(), SectionState());
    m_forwardOut.assign(sections.size(), 0.0f);
    m_backwardOut.assign(sections.size(), 0.0f);
    m_sourceReflection = static_cast<float>(sourceReflection);
    m_openEndLowPass = 0;
    m_lastOutflow = 0;
    m_dc = 0;
    m_mach = 0;
    m_dcCoefficient = lowPassCoefficient(15.0, sampleRate);
    m_machCoefficient = lowPassCoefficient(1.0 / (2.0 * constants::pi * 0.02), sampleRate);
    if (sections.empty()) return;

    for (size_t i = 0; i < sections.size(); ++i) {
        const Section &section = sections[i];
        SectionState &state = m_sections[i];
        const double c = section.speedOfSound > 0 ? section.speedOfSound : speedOfSound;
        const double delay = section.length / c * sampleRate;
        // A part of a wave of pressure p travels at c + beta u, u = p / (rho c), with beta = (gamma + 1) / 2
        // and rho = gamma p_atm / c^2: over the section it arrives L beta p / (gamma p_atm c) seconds sooner.
        constexpr double gamma = 1.35, atmosphere = 101325.0;
        const double samplesPerPascal = std::max(nonlinearity, 0.0)
            * section.length * (gamma + 1) / 2 / (gamma * atmosphere * c) * sampleRate;
        state.forward.line.initialize(delay, samplesPerPascal, sampleRate);
        state.backward.line.initialize(delay, samplesPerPascal, sampleRate);

        // Each pass along a section loses a little, and packing takes the highs. Fibre packing
        // absorbs more the higher the frequency, so a packed silencer passes the firing pulses but
        // cuts 20 dB or more above 1-2 kHz: here a pass is down 3 dB at about 340 Hz at absorption
        // 0.5, and falls 12 dB per octave above. Not forever: once the waves are shorter than the tube is
        // wide they beam through its middle, past the packing, so the loss levels off in the kHz, at
        // some 17 dB a pass at absorption 0.3.
        const double absorption = std::clamp(section.absorption, 0.0, 1.0);
        const double cutoff = 60.0 + 1900.0 * (1.0 - absorption) * (1.0 - absorption);
        state.lossCoefficient = absorption > 0 ? lowPassCoefficient(cutoff, sampleRate) : 1.0f;
        state.lossShelf = static_cast<float>(ShelfLevel * (1.0 - absorption));
        state.lossGain = static_cast<float>(0.998 - 0.3 * absorption);

        if (i + 1 < sections.size()) {
            const double a0 = section.area, a1 = sections[i + 1].area;
            state.reflection = static_cast<float>((a0 - a1) / (a0 + a1));
        }
    }

    // An open pipe end reflects wavelengths much longer than its radius and radiates shorter ones.
    const Section &end = sections.back();
    const double c = end.speedOfSound > 0 ? end.speedOfSound : speedOfSound;
    const double radius = std::sqrt(end.area / constants::pi);
    m_openEndCoefficient = lowPassCoefficient(c / (2.0 * constants::pi * radius), sampleRate);

    // Flow out of the end is A (p+ - p-) / (rho c); at 1 m a monopole gives rho / (4 pi) dQ/dt, so the
    // density cancels. The radiation takes the speed of sound at the tailpipe it was set for
    // (DuctFilter::ReferenceEndSpeed), however hot the gas; the pipes' own resonances follow the temperature.
    m_radiation = static_cast<float>(end.area / (4.0 * constants::pi * ReferenceEndSpeed) * sampleRate);
}

float DuctFilter::loss(const SectionState &section, Wave &wave, float sample) const {
    // Two poles: packing takes more the higher the frequency, faster than the open end's radiation
    // (which rises 6 dB per octave) gives back, so sharp pulses come out rounded.
    wave.lowPass += (sample - wave.lowPass) * section.lossCoefficient;
    wave.lowPass2 += (wave.lowPass - wave.lowPass2) * section.lossCoefficient;
    return (wave.lowPass2 + section.lossShelf * (sample - wave.lowPass2)) * section.lossGain;
}

float DuctFilter::f(float sample) {
    const size_t n = m_sections.size();
    if (n == 0) return sample;

    m_dc += (sample - m_dc) * m_dcCoefficient;
    sample -= m_dc;

    // The waves arriving at both ends of every section.
    for (size_t i = 0; i < n; ++i) {
        SectionState &section = m_sections[i];
        m_forwardOut[i] = loss(section, section.forward, section.forward.line.read());
        m_backwardOut[i] = loss(section, section.backward, section.backward.line.read());
    }

    // Source end: the new sound, plus what comes back and reflects off it.
    m_sections[0].forward.line.push(sample + m_sourceReflection * m_backwardOut[0]);

    // Junctions between sections (Kelly-Lochbaum scattering).
    for (size_t i = 0; i + 1 < n; ++i) {
        const float r = m_sections[i].reflection;
        const float incoming = m_forwardOut[i], returning = m_backwardOut[i + 1];
        m_sections[i + 1].forward.line.push((1 + r) * incoming - r * returning);
        m_sections[i].backward.line.push(r * incoming + (1 - r) * returning);
    }

    // Open end: low frequencies reflect back inverted, and the flow out radiates.
    const float arriving = m_forwardOut[n - 1];
    m_openEndLowPass += (arriving - m_openEndLowPass) * m_openEndCoefficient;
    m_mach += (std::clamp(m_outletMach.load(std::memory_order_relaxed), 0.0f, 0.5f) - m_mach) * m_machCoefficient;
    const float mach = m_mach;
    const float reflected = -0.95f * ((1 - mach) / (1 + mach)) * m_openEndLowPass;
    m_sections[n - 1].backward.line.push(reflected);

    const float outflow = arriving - reflected;
    const float radiated = (outflow - m_lastOutflow) * m_radiation;
    m_lastOutflow = outflow;

    return radiated;
}
