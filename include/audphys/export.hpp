#pragma once
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

namespace audphys {

// Samples f(t) at t = n / sample_rate for n = 0..N-1
template <class F>
std::vector<float> sample(F f, float sample_rate, std::size_t N) {
	std::vector<float> out(N);
	for (std::size_t n = 0; n < N; ++n) out[n] = f(static_cast<float>(n) / sample_rate);
	return out;
}

// Writes the lowest `bytes` bytes of value, least significant byte first
void write_le(std::ofstream& file, std::int64_t value, int bytes);

// PCM .wav writers. Samples are clamped to [-1, 1]; NaN is written as silence.
// bit_depth must be 16, 24 or 32. Return false if the file cannot be written.
bool write_mono_wav(const std::string& file_name, int sample_rate, int bit_depth, const std::vector<float>& data);
bool write_stereo_wav(const std::string& file_name, int sample_rate, int bit_depth,
                      const std::vector<float>& left, const std::vector<float>& right);  // equal lengths
// Any number of channels; every channel must have the same length. Samples are interleaved.
bool write_wav(const std::string& file_name, int sample_rate, int bit_depth,
               const std::vector<std::vector<float>>& channels);

} // namespace audphys
