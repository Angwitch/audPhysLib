#pragma once
// Small helpers shared by the example programs (application code, not part of the library).
#include <algorithm>
#include <cmath>
#include <vector>

// Scale every channel by the same factor so the loudest sample is `peak`
inline void normalize(std::vector<std::vector<float>>& ch, float peak = 0.9f) {
	float m = 0.0f;
	for (const auto& c : ch) for (float v : c) m = std::max(m, std::fabs(v));
	if (m > 0.0f) for (auto& c : ch) for (float& v : c) v *= peak / m;
}
inline void normalize(std::vector<float>& y, float peak = 0.9f) {
	std::vector<std::vector<float>> one{ std::move(y) };
	normalize(one, peak);
	y = std::move(one[0]);
}
