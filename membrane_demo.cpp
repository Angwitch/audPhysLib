// audPhysLib membrane demo: renders four drum strikes to .wav
//   build: g++ -std=c++20 -O2 demo.cpp membranes.cpp export.cpp -o demo && ./demo
#include "membranes.hpp"
#include <cstdio>
#include <cmath>
using namespace audphys::membranes;

int main() {
	// Tom-like drum: radius 0.2 m, Mylar-like head (0.26 kg/m^2), tension tuned so f_01 ~ 100 Hz
	CircularMembrane tom(0.20f, 710.0f, 0.26f);
	// Small drum: radius 0.1 m, tighter head, f_01 ~ 250 Hz
	CircularMembrane small(0.10f, 1110.0f, 0.26f);

	StrikeSettings edge;					// defaults: struck at 0.6 a, 1 ms mallet
	StrikeSettings centre;  centre.r = 0.0f;	// centre strike: only m = 0 modes are excited
	StrikeSettings soft;    soft.contact_time = 4e-3f;	// soft mallet
	StrikeSettings hard_short; hard_short.contact_time = 0.3e-3f; hard_short.duration = 2.0f;

	struct Job { const char* file; const CircularMembrane* drum; StrikeSettings s; };
	const Job jobs[] = {
		{"1_tom_edge.wav",    &tom,   edge},
		{"2_tom_centre.wav",  &tom,   centre},
		{"3_tom_soft.wav",    &tom,   soft},
		{"4_small_hard.wav",  &small, hard_short},
	};
	for (const Job& j : jobs) {
		const bool ok = j.drum->write_wav(j.file, j.s);
		std::printf("%-18s f01 = %6.1f Hz  %s\n", j.file,
		            j.drum->zero_table().zero(0, 1) / j.drum->get_radius() * std::sqrt(j.drum->get_tension() / j.drum->get_sigma()) / (2 * 3.14159265f),
		            ok ? "written" : "FAILED");
	}
}