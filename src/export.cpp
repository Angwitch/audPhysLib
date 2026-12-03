#include "audphys/export.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace audphys {

void write_le(std::ofstream& file, std::int64_t value, int bytes) {
	const auto u = static_cast<std::uint64_t>(value);
	for (int i = 0; i < bytes; ++i) file.put(static_cast<char>((u >> (8 * i)) & 0xFF));
}

bool write_wav(const std::string& file_name, int sample_rate, int bit_depth,
               const std::vector<std::vector<float>>& channels) {
	if (bit_depth != 16 && bit_depth != 24 && bit_depth != 32)
		throw std::invalid_argument("write_wav: bit_depth must be 16, 24 or 32");
	if (channels.empty()) throw std::invalid_argument("write_wav: no channels");
	const std::size_t frames = channels[0].size();
	for (const auto& ch : channels)
		if (ch.size() != frames) throw std::invalid_argument("write_wav: channels differ in length");

	std::ofstream file(file_name, std::ios::binary);
	if (!file) return false;
	const int n_ch = static_cast<int>(channels.size());
	const int bytes_per_sample = bit_depth / 8;
	const std::int64_t data_bytes = static_cast<std::int64_t>(frames) * n_ch * bytes_per_sample;
	const bool pad = (data_bytes % 2) != 0;  // RIFF chunks must have even length

	// Header chunk
	file.write("RIFF", 4);
	write_le(file, 4 + (8 + 16) + (8 + data_bytes + (pad ? 1 : 0)), 4);  // file size - 8
	file.write("WAVE", 4);

	// Format chunk
	file.write("fmt ", 4);
	write_le(file, 16, 4);                                      // chunk size
	write_le(file, 1, 2);                                       // PCM
	write_le(file, n_ch, 2);                                    // channels
	write_le(file, sample_rate, 4);                             // sample rate
	write_le(file, std::int64_t(sample_rate) * n_ch * bytes_per_sample, 4);  // byte rate
	write_le(file, n_ch * bytes_per_sample, 2);                 // block align
	write_le(file, bit_depth, 2);                               // bits per sample

	// Data chunk. Full scale in double: 2^31 - 1 rounds up to 2^31 in float and would overflow.
	file.write("data", 4);
	write_le(file, data_bytes, 4);
	const double full_scale = std::ldexp(1.0, bit_depth - 1) - 1.0;
	for (std::size_t k = 0; k < frames; ++k) {
		for (const auto& ch : channels) {
			double s = ch[k];
			s = std::isnan(s) ? 0.0 : std::clamp(s, -1.0, 1.0);
			write_le(file, std::llround(s * full_scale), bytes_per_sample);
		}
	}
	if (pad) file.put('\0');
	return static_cast<bool>(file);
}

bool write_mono_wav(const std::string& file_name, int sample_rate, int bit_depth, const std::vector<float>& data) {
	return write_wav(file_name, sample_rate, bit_depth, { data });
}

bool write_stereo_wav(const std::string& file_name, int sample_rate, int bit_depth,
                      const std::vector<float>& left, const std::vector<float>& right) {
	return write_wav(file_name, sample_rate, bit_depth, { left, right });
}

} // namespace audphys
