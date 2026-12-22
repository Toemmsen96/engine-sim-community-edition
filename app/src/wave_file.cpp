#include "../include/wave_file.h"

#include <algorithm>
#include <cstring>
#include <fstream>
#include <iterator>

std::vector<int16_t> wave_file::read(const std::string &path) {
    std::ifstream file(path, std::ios::binary);
    const std::vector<char> data((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    const auto get = [&](size_t at, size_t bytes) {
        uint32_t value = 0;
        for (size_t i = 0; i < bytes; ++i) value |= (uint32_t)(unsigned char)data[at + i] << (8 * i);
        return value;
    };

    std::vector<int16_t> samples;
    if (data.size() < 12 || memcmp(data.data(), "RIFF", 4) != 0 || memcmp(data.data() + 8, "WAVE", 4) != 0) {
        return samples;
    }

    size_t frame = 0;
    for (size_t at = 12; at + 8 <= data.size();) {
        const size_t begin = at + 8;
        const size_t size = std::min<size_t>(get(at + 4, 4), data.size() - begin);
        if (memcmp(data.data() + at, "fmt ", 4) == 0 && size >= 16) {
            if (get(begin + 14, 2) != 16) return samples;
            frame = get(begin + 12, 2);
        }
        else if (memcmp(data.data() + at, "data", 4) == 0 && frame >= 2) {
            for (size_t i = 0; i + frame <= size; i += frame) samples.push_back((int16_t)get(begin + i, 2));
            return samples;
        }
        at = begin + size + (size & 1);
    }

    return samples;
}

bool wave_file::write(const std::string &path, const std::vector<int16_t> &samples, int sampleRate) {
    std::ofstream file(path, std::ios::binary);
    const auto put = [&](uint32_t value, int bytes) {
        for (int i = 0; i < bytes; ++i) file.put((char)((value >> (8 * i)) & 0xFF));
    };

    const uint32_t bytes = (uint32_t)(samples.size() * 2);
    file.write("RIFF", 4);
    put(36 + bytes, 4);
    file.write("WAVEfmt ", 8);
    put(16, 4);
    put(1, 2);
    put(1, 2);
    put(sampleRate, 4);
    put(sampleRate * 2, 4);
    put(2, 2);
    put(16, 2);
    file.write("data", 4);
    put(bytes, 4);
    file.write(reinterpret_cast<const char *>(samples.data()), bytes);
    file.close();
    return (bool)file;
}
