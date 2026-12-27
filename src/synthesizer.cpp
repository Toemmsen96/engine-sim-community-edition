#include "../include/synthesizer.h"

#include "../include/utilities.h"
#include "../include/constants.h"

#include <algorithm>
#include <cassert>
#include <cmath>

#undef min
#undef max

Synthesizer::Synthesizer() {
    m_inputChannels = nullptr;
    m_inputChannelCount = 0;
    m_inputBufferSize = 0;
    m_inputWriteOffset = 0.0;
    m_inputSamplesRead = 0;
    // Read by the simulator's first frame, before any input block has set it: left unset, whatever the
    // memory held changed that frame's length, and with it the whole sound.
    m_latency = 0;

    m_audioBufferSize = 0;

    m_inputSampleRate = 0.0;
    m_audioSampleRate = 0.0;

    m_lastInputSampleOffset = 0.0;

    m_run = true;
    m_thread = nullptr;
    m_filters = nullptr;
}

Synthesizer::~Synthesizer() {
    assert(m_inputChannels == nullptr);
    assert(m_thread == nullptr);
    assert(m_filters == nullptr);
}

void Synthesizer::initialize(const Parameters &p) {
    m_inputChannelCount = p.inputChannelCount;
    m_inputBufferSize = p.inputBufferSize;
    m_inputWriteOffset = p.inputBufferSize;
    m_audioBufferSize = p.audioBufferSize;
    m_inputSampleRate = p.inputSampleRate;
    m_audioSampleRate = p.audioSampleRate;
    m_audioParameters = p.initialAudioParameters;

    m_inputSamplesRead = 0;
    m_fineChannel = -1;

    m_inputWriteOffset = 0;
    m_processed = true;

    m_audioBuffer.initialize(p.audioBufferSize);
    m_frontBuffer.initialize(p.audioBufferSize);
    m_inputChannels = new InputChannel[p.inputChannelCount];
    for (int i = 0; i < p.inputChannelCount; ++i) {
        m_inputChannels[i].transferBuffer = new float[p.inputBufferSize];
        m_inputChannels[i].data.initialize(p.inputBufferSize);
    }

    m_filters = new ProcessingFilters[p.inputChannelCount];
    for (int i = 0; i < p.inputChannelCount; ++i) {
        m_filters[i].airNoiseLowPass.setCutoffFrequency(
            m_audioParameters.airNoiseFrequencyCutoff, m_audioSampleRate);

        m_filters[i].derivative.m_dt = 1 / m_audioSampleRate;

        m_filters[i].inputDcFilter.setCutoffFrequency(10.0);
        m_filters[i].inputDcFilter.m_dt = 1 / m_audioSampleRate;

        m_filters[i].jitterFilter.initialize(
            10,
            m_audioParameters.inputSampleNoiseFrequencyCutoff,
            m_audioSampleRate);

        m_filters[i].antialiasing.setCutoffFrequency(m_audioParameters.inputLowPassCutoff, m_audioSampleRate);

        // Until an impulse response is loaded the channel passes straight through, so that channels
        // without one (such as intakes) still sound.
        m_filters[i].convolution.initialize(1);
        m_filters[i].convolution.getImpulseResponse()[0] = 1.0f;
    }

    m_levelingFilter.p_target = m_audioParameters.levelerTarget;
    m_levelingFilter.p_maxLevel = m_audioParameters.levelerMaxGain;
    m_levelingFilter.p_minLevel = m_audioParameters.levelerMinGain;
    m_antialiasing.setCutoffFrequency(m_audioSampleRate * 0.45f, m_audioSampleRate);
    m_antialiasingFront.setCutoffFrequency(m_audioSampleRate * 0.45f, m_audioSampleRate);
    for (int i = 0; i < 2; ++i) {
        m_highPassRear[i].initialize(55.0f, m_audioSampleRate);
        m_highPassFront[i].initialize(55.0f, m_audioSampleRate);
    }

    for (int i = 0; i < m_audioBufferSize; ++i) {
        m_audioBuffer.write(0);
        m_frontBuffer.write(0);
    }
}

void Synthesizer::setChannelDirect(int index, float scale) {
    std::lock_guard<std::mutex> lock(m_lock0);
    m_filters[index].direct = true;
    m_filters[index].directScale = scale;
}

void Synthesizer::setTicks(const std::vector<std::vector<float>> &ticks) {
    std::lock_guard<std::mutex> lock(m_tickLock);
    m_ticks = ticks;
    m_tickVoices.clear();
    m_nextTick = 0;
}

void Synthesizer::addTick(float amplitude) {
    std::lock_guard<std::mutex> lock(m_tickLock);
    if (m_ticks.empty() || amplitude <= 0) return;
    m_tickVoices.push_back({ m_nextTick, amplitude, m_samplesWritten });
    m_nextTick = (m_nextTick + 1) % static_cast<int>(m_ticks.size());
}

void Synthesizer::initializeDuct(
    int index,
    const std::vector<DuctFilter::Section> &sections,
    double speedOfSound,
    double sourceReflection,
    double nonlinearity)
{
    std::lock_guard<std::mutex> lock(m_lock0);
    m_filters[index].duct.initialize(
        sections, speedOfSound, m_audioSampleRate, sourceReflection, nonlinearity);
}

void Synthesizer::initializeImpulseResponse(
    const int16_t *impulseResponse,
    unsigned int samples,
    float volume,
    int index)
{
    unsigned int clippedLength = 0;
    for (unsigned int i = 0; i < samples; ++i) {
        if (std::abs(impulseResponse[i]) > 100) {
            clippedLength = i + 1;
        }
    }

    const unsigned int sampleCount = std::max(1U, std::min(10000U, clippedLength));
    m_filters[index].convolution.destroy();
    m_filters[index].convolution.initialize(sampleCount);
    for (unsigned int i = 0; i < sampleCount; ++i) {
        m_filters[index].convolution.getImpulseResponse()[i] =
            volume * impulseResponse[i] / INT16_MAX;
    }
}

void Synthesizer::startAudioRenderingThread() {
    m_run = true;
    m_thread = new std::thread(&Synthesizer::audioRenderingThread, this);
}

void Synthesizer::endAudioRenderingThread() {
    if (m_thread != nullptr) {
        m_run = false;
        endInputBlock();

        m_thread->join();
        delete m_thread;

        m_thread = nullptr;
    }
}

void Synthesizer::destroy() {
    m_audioBuffer.destroy();
    m_frontBuffer.destroy();

    for (int i = 0; i < m_inputChannelCount; ++i) {
        m_inputChannels[i].data.destroy();
        delete[] m_inputChannels[i].transferBuffer;
        m_filters[i].convolution.destroy();
    }

    delete[] m_inputChannels;
    delete[] m_filters;

    m_inputChannels = nullptr;
    m_filters = nullptr;

    m_inputChannelCount = 0;
}

int Synthesizer::readAudioOutput(int samples, int16_t *buffer, int16_t *front) {
    std::lock_guard<std::mutex> lock(m_lock0);

    const int newDataLength = m_audioBuffer.size();
    const int samplesConsumed = std::min(samples, newDataLength);
    m_audioBuffer.readAndRemove(samplesConsumed, buffer);
    memset(buffer + samplesConsumed, 0, sizeof(int16_t) * ((size_t)samples - samplesConsumed));

    if (front != nullptr) {
        m_frontBuffer.readAndRemove(samplesConsumed, front);
        memset(front + samplesConsumed, 0, sizeof(int16_t) * ((size_t)samples - samplesConsumed));
    }
    else {
        // One output: mix the front in.
        for (int i = 0; i < samplesConsumed; ++i) {
            int16_t f = 0;
            m_frontBuffer.readAndRemove(1, &f);
            buffer[i] = static_cast<int16_t>(
                std::clamp(static_cast<int>(buffer[i]) + f, (int)INT16_MIN, (int)INT16_MAX));
        }
    }

    return samplesConsumed;
}

void Synthesizer::waitProcessed() {
    {
        std::unique_lock<std::mutex> lk(m_lock0);
        m_cv0.wait(lk, [this] { return m_processed; });
    }
}

void Synthesizer::setChannelFine(int index, int valuesPerStep) {
    m_fineChannel = index;
    m_fineValues = valuesPerStep;
    m_filters[index].antialiasing.setCutoffFrequency(0.4 * m_audioSampleRate, m_audioSampleRate);
}

void Synthesizer::writeInput(const double *data, const double *fine) {
    m_inputWriteOffset += (double)m_audioSampleRate / m_inputSampleRate;
    if (m_inputWriteOffset >= (double)m_inputBufferSize) {
        m_inputWriteOffset -= (double)m_inputBufferSize;
    }

    for (int i = 0; i < m_inputChannelCount; ++i) {
        RingBuffer<float> &buffer = m_inputChannels[i].data;
        const double lastInputSample = m_inputChannels[i].lastInputSample;
        const size_t baseIndex = buffer.writeIndex();
        const double distance =
            inputDistance(m_inputWriteOffset, m_lastInputSampleOffset);
        double s =
            inputDistance(baseIndex, m_lastInputSampleOffset);
        for (; s <= distance; s += 1.0) {
            if (s >= m_inputBufferSize) s -= m_inputBufferSize;

            const double f = s / distance;
            double sample = lastInputSample * (1 - f) + data[i] * f;
            if (fine != nullptr && i == m_fineChannel) {
                const double at = std::clamp(f, 0.0, 1.0) * m_fineValues;
                const int k = std::min(static_cast<int>(at), m_fineValues - 1);
                const double before = (k == 0) ? lastInputSample : fine[k - 1];
                sample = before + (at - k) * (fine[k] - before);
            }

            buffer.write(m_filters[i].antialiasing.fast_f(static_cast<float>(sample)));
            if (i == 0) ++m_samplesWritten;
        }

        m_inputChannels[i].lastInputSample = (fine != nullptr && i == m_fineChannel) ? fine[m_fineValues - 1] : data[i];
    }

    m_lastInputSampleOffset = m_inputWriteOffset;
}

void Synthesizer::endInputBlock() {
    // The lock that the rendering thread checks for work and takes its input under. With another one, a wake-up could
    // come between its check and its sleep and be lost (the thread was then never joined), and a block it had read
    // but not yet marked as read was played again.
    std::unique_lock<std::mutex> lk(m_lock0);

    for (int i = 0; i < m_inputChannelCount; ++i) {
        m_inputChannels[i].data.removeBeginning(m_inputSamplesRead);
    }

    if (m_inputChannelCount != 0) {
        m_latency = m_inputChannels[0].data.size();
    }
    
    m_inputSamplesRead = 0;
    m_processed = false;

    lk.unlock();
    m_cv0.notify_one();
}

void Synthesizer::audioRenderingThread() {
    while (m_run) {
        renderAudio();
    }
}

#undef max
// Sound is made at most once per simulation frame, and at most this much at a time. engine-sim allowed
// 2000 samples (45 ms), less than a long frame lasts: once the host stalled (loading, say), frames grew
// to their cap, each made only 2000 samples, and the simulation never caught up again, giving half the
// sound it should. 200 ms leaves room to catch up.
static constexpr int MaxRenderedSamples = 8820;

void Synthesizer::renderAudio() {
    std::unique_lock<std::mutex> lk0(m_lock0);

    m_cv0.wait(lk0, [this] {
        const bool inputAvailable =
            m_inputChannels[0].data.size() > 0
            && m_audioBuffer.size() < MaxRenderedSamples;
        return !m_run || (inputAvailable && !m_processed);
    });

    const int n = std::min(
        std::max(0, MaxRenderedSamples - (int)m_audioBuffer.size()),
        (int)m_inputChannels[0].data.size());

    for (int i = 0; i < m_inputChannelCount; ++i) {
        m_inputChannels[i].data.read(n, m_inputChannels[i].transferBuffer);
    }
    
    m_inputSamplesRead = n;
    m_processed = true;

    lk0.unlock();

    for (int i = 0; i < m_inputChannelCount; ++i) {
        m_filters[i].airNoiseLowPass.setCutoffFrequency(
            static_cast<float>(m_audioParameters.airNoiseFrequencyCutoff), m_audioSampleRate);
        m_filters[i].jitterFilter.setJitterScale(m_audioParameters.inputSampleNoise);
    }

    std::lock_guard<std::mutex> ticks(m_tickLock);
    for (int i = 0; i < n; ++i) {
        m_audioBuffer.write(renderAudio(i));
        m_frontBuffer.write(m_frontSample);
    }
    m_samplesRendered += n;
    if (!m_tickVoices.empty()) {
        m_tickVoices.erase(
            std::remove_if(m_tickVoices.begin(), m_tickVoices.end(), [this](const TickVoice &voice) {
                return voice.start + static_cast<long long>(m_ticks[voice.tick].size()) <= m_samplesRendered;
            }),
            m_tickVoices.end());
    }

    m_cv0.notify_one();
}

double Synthesizer::getLatency() const {
    return (double)m_latency / m_audioSampleRate;
}

int Synthesizer::inputDelta(int s1, int s0) const {
    return (s1 < s0)
        ? m_inputBufferSize - s0 + s1
        : s1 - s0;
}

double Synthesizer::inputDistance(double s1, double s0) const {
    return (s1 < s0)
        ? (double)m_inputBufferSize - s0 + s1
        : s1 - s0;
}

void Synthesizer::setInputSampleRate(double sampleRate) {
    if (sampleRate != m_inputSampleRate) {
        std::lock_guard<std::mutex> lock(m_lock0);
        m_inputSampleRate = sampleRate;
    }
}

void Synthesizer::HighPass::initialize(float cutoff, float sampleRate) {
    // Butterworth (Q = 1/sqrt(2)), from the RBJ cookbook.
    const float w = 2.0f * static_cast<float>(constants::pi) * cutoff / sampleRate;
    const float alpha = std::sin(w) / (2.0f * 0.70710678f);
    const float c = std::cos(w);
    const float a0 = 1 + alpha;
    b0 = (1 + c) / 2 / a0;
    b1 = -(1 + c) / a0;
    b2 = (1 + c) / 2 / a0;
    a1 = -2 * c / a0;
    a2 = (1 - alpha) / a0;
    x1 = x2 = y1 = y2 = 0;
}

float Synthesizer::HighPass::f(float x) {
    float y = b0 * x + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2;
    if (std::fpclassify(y) == FP_SUBNORMAL) y = 0;
    x2 = x1; x1 = x;
    y2 = y1; y1 = y;
    return y;
}

int16_t Synthesizer::renderAudio(int inputSample) {
    const float airNoise = m_audioParameters.airNoise;
    const float dF_F_mix = m_audioParameters.dF_F_mix;
    const float convAmount = m_audioParameters.convolution;

    float bus[2] = { 0, 0 };
    for (int i = 0; i < m_inputChannelCount; ++i) {
        float &signal = bus[m_filters[i].bus == FrontBus ? FrontBus : RearBus];
        if (m_filters[i].duct.isEnabled()) {
            // The channel is a pressure wave travelling through simulated pipes, which radiate from their
            // open end; this replaces the shaping below, including the impulse response.
            float v = m_filters[i].duct.f(m_inputChannels[i].transferBuffer[inputSample]) * SamplePerPascal;
            if (std::fpclassify(v) == FP_SUBNORMAL) v = 0;
            signal += v;
            continue;
        }
        if (m_filters[i].direct) {
            signal += m_filters[i].directScale * m_inputChannels[i].transferBuffer[inputSample];
            continue;
        }

        const float jitteredSample =
            m_filters[i].jitterFilter.fast_f(m_inputChannels[i].transferBuffer[inputSample]);

        const float f_in = jitteredSample;
        const float f_dc = m_filters[i].inputDcFilter.fast_f(f_in);
        const float f = f_in - f_dc;
        const float f_p = m_filters[i].derivative.f(f_in);

        const float noise = m_noiseDistribution(m_noise);
        const float r =
            m_filters[i].airNoiseLowPass.fast_f(noise);
        const float r_mixed =
            airNoise * r + (1 - airNoise);

        float v_in =
            f_p * dF_F_mix
            + f * r_mixed * (1 - dF_F_mix);
        if (std::fpclassify(v_in) == FP_SUBNORMAL) {
            v_in = 0;
        }

        const float v =
            convAmount * m_filters[i].convolution.f(v_in)
            + (1 - convAmount) * v_in;

        signal += v;
    }

    // The recorded ticks sounding at this sample.
    const long long now = m_samplesRendered + inputSample;
    for (const TickVoice &voice : m_tickVoices) {
        const std::vector<float> &tick = m_ticks[voice.tick];
        const long long at = now - voice.start;
        if (at >= 0 && at < static_cast<long long>(tick.size())) {
            bus[FrontBus] += voice.amplitude * tick[at];
        }
    }

    const float rear =
        m_highPassRear[1].f(m_highPassRear[0].f(m_antialiasing.fast_f(bus[RearBus])));
    const float front =
        m_highPassFront[1].f(m_highPassFront[0].f(m_antialiasingFront.fast_f(bus[FrontBus])));

    // One gain for both buses, set by the louder of them, so their balance holds.
    // The limits too, not only when set up, so that a fixed gain (levelerMinGain = levelerMaxGain) holds.
    m_levelingFilter.p_target = m_audioParameters.levelerTarget;
    m_levelingFilter.p_minLevel = m_audioParameters.levelerMinGain;
    m_levelingFilter.p_maxLevel = m_audioParameters.levelerMaxGain;
    m_levelingFilter.f(std::abs(rear) > std::abs(front) ? rear : front);
    const float gain = m_levelingFilter.getAttenuation() * m_audioParameters.volume;

    // Peaks above 3/4 of full scale are rounded off rather than cut flat, which would crackle.
    auto limit = [](float x) {
        constexpr float knee = 24576.0f;
        constexpr float headroom = 32767.0f - knee;
        const float a = std::abs(x);
        const float y = (a <= knee) ? a : knee + headroom * std::tanh((a - knee) / headroom);
        return static_cast<int16_t>(std::lround(std::copysign(y, x)));
    };

    m_frontSample = limit(front * gain);
    return limit(rear * gain);
}

double Synthesizer::getLevelerGain() {
    std::lock_guard<std::mutex> lock(m_lock0);
    return m_levelingFilter.getAttenuation();
}

Synthesizer::AudioParameters Synthesizer::getAudioParameters() {
    std::lock_guard<std::mutex> lock(m_lock0);
    return m_audioParameters;
}

void Synthesizer::setAudioParameters(const AudioParameters &params) {
    std::lock_guard<std::mutex> lock(m_lock0);
    if (m_filters != nullptr && params.inputLowPassCutoff != m_audioParameters.inputLowPassCutoff) {
        for (int i = 0; i < m_inputChannelCount; ++i) {
            if (i != m_fineChannel) m_filters[i].antialiasing.setCutoffFrequency(params.inputLowPassCutoff, m_audioSampleRate);
        }
    }
    m_audioParameters = params;
}
