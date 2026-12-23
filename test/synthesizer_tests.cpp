#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <vector>

#include "../include/synthesizer.h"

void setupStandardSynthesizer(Synthesizer &synth) {
    Synthesizer::Parameters params;
    params.audioBufferSize = 512 * 16;
    params.audioSampleRate = 16;
    params.inputBufferSize = 256;
    params.inputChannelCount = 8;
    params.inputSampleRate = 32;

    Synthesizer::AudioParameters audioParams;
    audioParams.airNoise = 0.0;
    audioParams.inputSampleNoise = 0.0;
    audioParams.levelerMaxGain = 1.0;
    audioParams.levelerMinGain = 1.0;
    audioParams.dF_F_mix = 0.0;
    params.initialAudioParameters = audioParams;

    synth.initialize(params);
}

// One sample of sound for each of input, at the app's rate.
void setupSynchronizedSynthesizer(Synthesizer &synth) {
    Synthesizer::Parameters params;
    params.audioBufferSize = 44100;
    params.audioSampleRate = 44100;
    params.inputBufferSize = 44100;
    params.inputChannelCount = 8;
    params.inputSampleRate = 44100;

    Synthesizer::AudioParameters audioParams;
    audioParams.airNoise = 0.0;
    audioParams.inputSampleNoise = 0.0;
    audioParams.levelerMaxGain = 1.0;
    audioParams.levelerMinGain = 1.0;
    audioParams.dF_F_mix = 0.0;
    audioParams.convolution = 0.0;
    params.initialAudioParameters = audioParams;

    synth.initialize(params);
}

// A tone on every channel after a silence, a frame at a time as the app does it, and what it sounds like.
std::vector<int16_t> soundOfTone(bool threaded, double amplitude) {
    constexpr int Frames = 40, FrameSamples = 256, Silence = 10 * FrameSamples;

    Synthesizer synth;
    setupSynchronizedSynthesizer(synth);
    if (threaded) synth.startAudioRenderingThread();

    std::vector<int16_t> output;
    const auto read = [&] {
        int16_t block[4 * FrameSamples];
        const int samples = synth.readAudioOutput(4 * FrameSamples, block);
        output.insert(output.end(), block, block + samples);
    };
    for (int frame = 0; frame < Frames; ++frame) {
        for (int i = 0; i < FrameSamples; ++i) {
            const int n = frame * FrameSamples + i;
            const double v = (n < Silence) ? 0.0 : amplitude * std::sin(2 * 3.14159265358979 * 1000 * (n - Silence) / 44100);
            const double data[] = { v, v, v, v, v, v, v, v };
            synth.writeInput(data);
        }

        synth.endInputBlock();
        if (threaded) synth.waitProcessed();
        else synth.renderAudio();
        read();
    }

    // The thread makes a block's sound after it has said that it took it.
    if (threaded) synth.endAudioRenderingThread();
    read();
    synth.destroy();
    return output;
}

TEST(SynthesizerTests, SynthesizerSanityCheck) {
    Synthesizer synth;
    setupStandardSynthesizer(synth);
    synth.destroy();
}
TEST(SynthesizerTests, SynthesizerSystemTestSingleThread) {
    const std::vector<int16_t> output = soundOfTone(false, 500.0);
    // The first sample of input is written at both ends of its step.
    ASSERT_EQ(output.size(), 40u * 256u + 1u);

    // Silence stays silent.
    for (int i = 0; i < 2560; ++i) EXPECT_EQ(output[i], 0);

    // The eight channels add up, at a gain of one.
    int peak = 0;
    for (size_t i = output.size() - 2000; i < output.size(); ++i) peak = std::max(peak, std::abs(static_cast<int>(output[i])));
    EXPECT_NEAR(peak, 8 * 500, 0.1 * 8 * 500);
}

TEST(SynthesizerTests, SynthesizerSystemTest) {
    // In its own thread it makes the same sound.
    EXPECT_EQ(soundOfTone(true, 500.0), soundOfTone(false, 500.0));
}
