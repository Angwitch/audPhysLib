#pragma once
// A minimal test harness, no external libraries.
//
// Write a test:
//     TEST(string_fundamental) {
//         CHECK(x > 0);
//         CHECK_NEAR(computed, expected, 1e-6);   // relative tolerance
//     }
// Each TEST registers itself before main() runs; tests/main.cpp runs them all and reports.
// A failed CHECK prints file:line and the values, then the test carries on, so one run shows
// every failure in that test.

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

namespace check {

struct Test { const char* name; std::function<void()> fn; };

inline std::vector<Test>& registry() { static std::vector<Test> r; return r; }
inline int& failures() { static int f = 0; return f; }

struct Register {
	Register(const char* name, std::function<void()> fn) { registry().push_back({ name, std::move(fn) }); }
};

inline void fail(const char* file, int line, const std::string& msg) {
	++failures();
	std::printf("    FAIL %s:%d  %s\n", file, line, msg.c_str());
}

// |a - b| <= tol * max(|b|, tiny): relative to the expected value b
inline bool near(double a, double b, double tol) {
	return std::abs(a - b) <= tol * std::max(std::abs(b), 1e-300);
}

} // namespace check

#define CHECK_CAT2(a, b) a##b
#define CHECK_CAT(a, b) CHECK_CAT2(a, b)
#define TEST(name)                                                                  \
	static void name();                                                             \
	static check::Register CHECK_CAT(reg_, name)(#name, name);                      \
	static void name()

#define CHECK(cond)                                                                 \
	do { if (!(cond)) check::fail(__FILE__, __LINE__, "CHECK(" #cond ")"); } while (0)

#define CHECK_NEAR(a, b, tol)                                                       \
	do {                                                                            \
		const double va_ = (a), vb_ = (b);                                          \
		if (!check::near(va_, vb_, (tol)))                                          \
			check::fail(__FILE__, __LINE__, std::string(#a " = ") + std::to_string(va_) \
			            + ", expected " + std::to_string(vb_) + " (rel tol " #tol ")"); \
	} while (0)

// Absolute tolerance, for values expected to be zero
#define CHECK_ABS(a, b, tol)                                                        \
	do {                                                                            \
		const double va_ = (a), vb_ = (b);                                          \
		if (!(std::abs(va_ - vb_) <= (tol)))                                        \
			check::fail(__FILE__, __LINE__, std::string(#a " = ") + std::to_string(va_) \
			            + ", expected " + std::to_string(vb_) + " (abs tol " #tol ")"); \
	} while (0)

#define CHECK_THROWS(expr)                                                          \
	do {                                                                            \
		bool threw_ = false;                                                        \
		try { (void)(expr); } catch (...) { threw_ = true; }                        \
		if (!threw_) check::fail(__FILE__, __LINE__, "expected exception from " #expr); \
	} while (0)
