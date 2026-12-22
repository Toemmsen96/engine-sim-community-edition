#include "../include/convolution_filter.h"

#include <assert.h>
#include <string.h>

ConvolutionFilter::ConvolutionFilter() {
    m_shiftRegister = nullptr;
    m_impulseResponse = nullptr;

    m_shiftOffset = 0;
    m_sampleCount = 0;
}

ConvolutionFilter::~ConvolutionFilter() {
    assert(m_shiftRegister == nullptr);
    assert(m_impulseResponse == nullptr);
}

void ConvolutionFilter::initialize(int samples) {
    m_sampleCount = samples;
    m_shiftOffset = 0;
    m_shiftRegister = new float[2 * samples];
    m_impulseResponse = new float[samples];

    memset(m_shiftRegister, 0, sizeof(float) * 2 * samples);
    memset(m_impulseResponse, 0, sizeof(float) * samples);
}

void ConvolutionFilter::destroy() {
    delete[] m_shiftRegister;
    delete[] m_impulseResponse;

    m_shiftRegister = nullptr;
    m_impulseResponse = nullptr;
}

float ConvolutionFilter::f(float sample) {
    // Written twice, so that the last m_sampleCount samples always lie in one piece from m_shiftOffset on.
    m_shiftRegister[m_shiftOffset] = sample;
    m_shiftRegister[m_shiftOffset + m_sampleCount] = sample;

    // Summed in lanes, which the compiler can add side by side.
    constexpr int Lanes = 16;
    const float *history = m_shiftRegister + m_shiftOffset;
    const float *response = m_impulseResponse;
    float lanes[Lanes] = {};
    int i = 0;
    for (; i + Lanes <= m_sampleCount; i += Lanes) {
        for (int j = 0; j < Lanes; ++j) {
            lanes[j] += response[i + j] * history[i + j];
        }
    }

    float result = 0;
    for (; i < m_sampleCount; ++i) result += response[i] * history[i];
    for (int j = 0; j < Lanes; ++j) result += lanes[j];

    m_shiftOffset = (m_shiftOffset == 0) ? m_sampleCount - 1 : m_shiftOffset - 1;

    return result;
}
