// GasPipeBatch without CUDA: the pipes step on the processor, one after the other.
#include "../include/gas_pipe_gpu.h"

#include "../include/gas_pipe.h"

#include <algorithm>

GasPipeBatch::GasPipeBatch() {}

GasPipeBatch::~GasPipeBatch() {}

bool GasPipeBatch::available() {
    return false;
}

int GasPipeBatch::add(const std::vector<GasPipe *> &pipes) {
    const int first = static_cast<int>(m_pipes.size());
    m_pipes.insert(m_pipes.end(), pipes.begin(), pipes.end());
    return first;
}

void GasPipeBatch::launch(const std::vector<char> *active) {
    for (int i = 0; i < pipeCount(); ++i) setInputs(i, 1, active == nullptr || (*active)[i]);
    start();
}

void GasPipeBatch::wait() {}

void GasPipeBatch::setInputs(int first, int count, bool active) {
    m_active.resize(m_pipes.size());
    std::fill_n(m_active.begin() + first, count, active);
}

void GasPipeBatch::start() {
    for (size_t i = 0; i < m_active.size(); ++i) {
        if (m_active[i]) m_pipes[i]->run();
    }
}

void GasPipeBatch::sync() {}

void GasPipeBatch::takeOutputs(int, int) {}

void GasPipeBatch::download() {}
