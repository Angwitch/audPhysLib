#include "check.hpp"
#include "audphys/export.hpp"

#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <limits>
#include <vector>

// Read a whole file as bytes, and little-endian integers out of it
static std::vector<unsigned char> slurp(const std::string& name) {
	std::ifstream f(name, std::ios::binary);
	return { std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>() };
}
static std::int64_t le(const std::vector<unsigned char>& b, std::size_t at, int bytes, bool is_signed) {
	std::uint64_t u = 0;
	for (int i = 0; i < bytes; ++i) u |= std::uint64_t(b[at + i]) << (8 * i);
	if (is_signed && (u >> (8 * bytes - 1)) & 1u) u |= ~std::uint64_t(0) << (8 * bytes);  // sign-extend
	return static_cast<std::int64_t>(u);
}

TEST(wav_header_and_padding) {
	const std::string name = "test_24bit_odd.wav";
	CHECK(audphys::write_mono_wav(name, 48000, 24, { 0.0f, 0.5f, -1.0f }));  // 9 data bytes: odd
	const auto b = slurp(name);
	CHECK(b.size() == 44 + 9 + 1);                     // header + data + pad byte
	CHECK(le(b, 4, 4, false) == std::int64_t(b.size()) - 8);   // RIFF size
	CHECK(le(b, 40, 4, false) == 9);                   // data size excludes the pad
	CHECK(le(b, 22, 2, false) == 1);                   // channels
	CHECK(le(b, 28, 4, false) == 48000 * 3);           // byte rate
	CHECK(le(b, 44 + 3, 3, true) == std::llround(0.5 * 8388607.0));
	CHECK(le(b, 44 + 6, 3, true) == -8388607);
	std::remove(name.c_str());
}

TEST(wav_32bit_full_scale_does_not_overflow) {
	const std::string name = "test_32bit.wav";
	CHECK(audphys::write_mono_wav(name, 44100, 32, { 1.0f, -1.0f, std::numeric_limits<float>::quiet_NaN(), 3.0f }));
	const auto b = slurp(name);
	CHECK(le(b, 44, 4, true) == 2147483647);
	CHECK(le(b, 48, 4, true) == -2147483647);
	CHECK(le(b, 52, 4, true) == 0);           // NaN -> silence
	CHECK(le(b, 56, 4, true) == 2147483647);  // clamped
	std::remove(name.c_str());
}

TEST(wav_stereo_interleaves) {
	const std::string name = "test_stereo.wav";
	CHECK(audphys::write_stereo_wav(name, 48000, 16, { 1.0f, 0.0f }, { -1.0f, 0.5f }));
	const auto b = slurp(name);
	CHECK(le(b, 22, 2, false) == 2);          // channels
	CHECK(le(b, 32, 2, false) == 4);          // block align = 2 channels x 2 bytes
	CHECK(le(b, 44, 2, true) == 32767);       // L0
	CHECK(le(b, 46, 2, true) == -32767);      // R0
	CHECK(le(b, 48, 2, true) == 0);           // L1
	CHECK(le(b, 50, 2, true) == 16384);       // R1 (0.5 * 32767 rounds to 16384)
	CHECK_THROWS(audphys::write_stereo_wav(name, 48000, 16, { 1.0f }, { 1.0f, 2.0f }));
	CHECK_THROWS(audphys::write_mono_wav(name, 48000, 12, { 1.0f }));
	std::remove(name.c_str());
}
