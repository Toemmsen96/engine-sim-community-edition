#ifndef ATG_ENGINE_SIM_WAVE_FILE_H
#define ATG_ENGINE_SIM_WAVE_FILE_H

#include <cstdint>
#include <string>
#include <vector>

namespace wave_file {
    // 16-bit PCM; of more than one channel, the first. Empty if it can't be read.
    std::vector<int16_t> read(const std::string &path);
    bool write(const std::string &path, const std::vector<int16_t> &samples, int sampleRate);
}

#endif /* ATG_ENGINE_SIM_WAVE_FILE_H */
