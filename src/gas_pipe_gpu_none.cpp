// GasPipeBatch without CUDA: the pipes step on the processor, one after the other.
#include "../include/gas_pipe_gpu.h"

#include "../include/gas_pipe.h"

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
    for (size_t i = 0; i < m_pipes.size(); ++i) {
        if (active == nullptr || (*active)[i]) m_pipes[i]->run();
    }
}

void GasPipeBatch::wait() {}

void GasPipeBatch::download() {}
