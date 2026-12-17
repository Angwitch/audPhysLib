#pragma once
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

namespace audphys {

// Samples f(t) at t = n / sample_rate for n = 0..N-1. Time is a double: in float, t has only 24
// bits, so after ten minutes its rounding (~30 us) moves a 1 kHz sine by a fifth of a cycle.
template <class F>
std::vector<float> sample(F f, double sample_rate, std::size_t N) {
	std::vector<float> out(N);
	for (std::size_t n = 0; n < N; ++n) out[n] = static_cast<float>(f(static_cast<double>(n) / sample_rate));
	return out;
}

// Writes the lowest `bytes` bytes of value, least significant byte first
void write_le(std::ofstream& file, std::int64_t value, int bytes);

// PCM .wav writers. Samples are clamped to [-1, 1]; NaN is written as silence.
// bit_depth must be 16, 24 or 32 and sample_rate > 0; the data must fit the format's 4 GB limit.
// More than two channels are written in the WAVE_FORMAT_EXTENSIBLE layout, which the format
// requires for them. Return false if the file cannot be written.
bool write_mono_wav(const std::string& file_name, int sample_rate, int bit_depth, const std::vector<float>& data);
bool write_stereo_wav(const std::string& file_name, int sample_rate, int bit_depth,
                      const std::vector<float>& left, const std::vector<float>& right);  // equal lengths
// Any number of channels; every channel must have the same length. Samples are interleaved.
bool write_wav(const std::string& file_name, int sample_rate, int bit_depth,
               const std::vector<std::vector<float>>& channels);

} // namespace audphys
