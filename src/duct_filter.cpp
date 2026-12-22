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

// Of the pressure inside the silencer, how much its shell radiates at its strongest mode, per unit of
// shell_volume.
constexpr float ShellLevel = 2e-5f;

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
    int first = write + 1 - i;  // from -n to n
    if (first < 0) first += n;
    else if (first >= n) first -= n;
    const float a = buffer[first];
    const float b = buffer[first > 0 ? first - 1 : n - 1];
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
    if (++write >= static_cast<int>(buffer.size())) write = 0;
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
    double jetNoise,
    double nonlinearity,
    double shellVolume)
{
    m_jetNoise = static_cast<float>(jetNoise);
    m_sampleRate = static_cast<float>(sampleRate);
    m_jetFilter[0] = m_jetFilter[1] = m_jetFilter[2] = 0;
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
    // density cancels. The radiation and the rush of the jet take the speed of sound at the tailpipe that
    // they were set for (DuctFilter::ReferenceEndSpeed), however hot the gas: the jet grows with the sixth
    // power of the flow's speed, so hot gas at full load would otherwise rush some 10 dB louder and drown
    // the pulses in crackle. The pipes' own resonances still follow the temperature.
    m_radiation = static_cast<float>(end.area / (4.0 * constants::pi * ReferenceEndSpeed) * sampleRate);

    m_endSpeedOfSound = static_cast<float>(ReferenceEndSpeed);
    m_endDiameter = static_cast<float>(2 * radius);
    // rho = gamma p / c^2, at about atmospheric pressure.
    m_endDensity = static_cast<float>(1.35 * 101325.0 / (ReferenceEndSpeed * ReferenceEndSpeed));

    // The silencer's shell: the widest section, if it is clearly wider than the pipe. Its flat sides are
    // thin panels whose lowest modes lie at some hundreds of Hz, lower the bigger it is, and are damped
    // by the packing and the hangers so they ring only briefly.
    m_shellSection = -1;
    m_shellGain = 0;
    m_lastInside = 0;
    m_shell = ModalFilter();
    int widest = 0;
    for (size_t i = 1; i < sections.size(); ++i) {
        if (sections[i].area > sections[widest].area) widest = static_cast<int>(i);
    }
    if (shellVolume > 0 && sections[widest].area > 1.5 * sections[0].area) {
        const double diameter = std::sqrt(4 * sections[widest].area / constants::pi);
        const double lowest = std::clamp(50.0 / diameter, 150.0, 900.0);
        const double ratios[] = { 1.0, 1.47, 2.09, 2.71, 3.6 };
        const double gains[] = { 1.0, 0.7, 0.5, 0.35, 0.25 };
        std::vector<ModalFilter::Mode> modes;
        for (int k = 0; k < 5; ++k) modes.push_back({ lowest * ratios[k], 0.06 / std::sqrt(ratios[k]), gains[k] });
        m_shell.initialize(modes, sampleRate);
        m_shellSection = widest;
        m_shellGain = static_cast<float>(ShellLevel * shellVolume);
    }
}

// Gas rushing out of the open end roars and hisses. At the slow speeds in a car's tailpipe, tens of m/s,
// the noise of the flow over the pipe's lip and through the silencer's perforated tubes (a dipole,
// radiating a power of about K rho0 u^6 D^2 / c0^3) is far stronger than the turbulence of the free jet
// (Lighthill's u^8). It peaks near a Strouhal number of 0.2 (f = 0.2 u / D) and is made after the
// packing, so the silencers don't take its highs. u is the mean flow out plus the sound's own particle
// speed, so it rushes with each pulse at full load and is faint at idle.
float DuctFilter::jetPressure(float outflow) {
    if (m_jetNoise <= 0) return 0;

    constexpr float K = 6e-2f, rho0 = 1.2f, c0 = 343.0f, pi = 3.14159265f;
    const float c = m_endSpeedOfSound;
    // The sound's particle speed counts up to twice the mean flow: in a sudden surge, such as the
    // throttle snapping open, the noise would otherwise burst far above what a real tailpipe makes.
    const float mean = m_mach * c;
    const float u = mean + std::clamp(outflow / (m_endDensity * c), -mean, 2 * mean);
    const float u3 = u * u * u;
    // p_rms at 1 m: sqrt(W / (4 pi) rho0 c0) with W as above.
    const float dipole = std::sqrt(K * rho0 * u3 * u3 * m_endDiameter * m_endDiameter
        / (c0 * c0 * c0) / (4 * pi) * rho0 * c0);
    // Recorded exhausts keep more of their rush at low flow than u^3 gives: the hiss of a car at idle
    // or cruising is only some 15-20 dB below full load, not 40. Below ReferenceSpeed it falls as u^2.
    constexpr float ReferenceSpeed = 50.0f;
    const float prms = dipole * std::max(1.0f, ReferenceSpeed / std::max(u, 1.0f));

    // White noise shaped around the Strouhal peak: a high-pass there, and two low-passes a little above
    // it, so the rush falls off at about 9 dB per octave as measured flow noise does. The peak is kept
    // above 150 Hz: below that the slow flow of a closed throttle would only rumble.
    m_random = m_random * 1664525u + 1013904223u;
    const float white = static_cast<float>(m_random >> 8) / 8388608.0f - 1.0f;  // -1 to 1, rms 0.58
    const float peak = std::clamp(0.2f * u / std::max(m_endDiameter, 0.01f), 150.0f, 0.4f * m_sampleRate);
    const float alpha = 1.0f - std::exp(-2 * pi * 1.5f * peak / m_sampleRate);
    const float beta = 1.0f - std::exp(-2 * pi * 1.0f * peak / m_sampleRate);
    // Raised going in by what the low-passes take, so the level holds whatever the peak.
    const float in = white * 1.73f / std::sqrt(std::max(alpha, 1e-6f) * 0.5f);
    m_jetFilter[0] += alpha * (in - m_jetFilter[0]);
    m_jetFilter[1] += alpha * (m_jetFilter[0] - m_jetFilter[1]);
    m_jetFilter[2] += beta * (m_jetFilter[1] - m_jetFilter[2]);
    return m_jetNoise * prms * (m_jetFilter[1] - m_jetFilter[2]);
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

    float shell = 0;
    if (m_shellSection >= 0) {
        // The pressure inside the silencer, where the waves both ways meet. A panel radiates slow swings
        // poorly, so it is shaken by how fast the pressure changes, not by the pressure itself.
        const float inside = m_forwardOut[m_shellSection] + m_backwardOut[m_shellSection];
        shell = m_shellGain * m_shell.f(inside - m_lastInside);
        m_lastInside = inside;
    }
    return radiated + jetPressure(outflow) + shell;
}
