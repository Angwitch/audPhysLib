#include "check.hpp"

#include <cstring>
#include <exception>

// Usage: audphys_tests [substring]   runs every test whose name contains substring (all if omitted)
int main(int argc, char** argv) {
	const char* filter = argc > 1 ? argv[1] : "";
	int run = 0, failed_tests = 0;
	for (const auto& t : check::registry()) {
		if (std::strstr(t.name, filter) == nullptr) continue;
		const int before = check::failures();
		try {
			t.fn();
		} catch (const std::exception& e) {
			check::fail(__FILE__, __LINE__, std::string("uncaught exception: ") + e.what());
		}
		++run;
		const bool ok = check::failures() == before;
		if (!ok) ++failed_tests;
		std::printf("%s %s\n", ok ? "  ok  " : "FAILED", t.name);
	}
	std::printf("\n%d tests, %d failed\n", run, failed_tests);
	return failed_tests == 0 ? 0 : 1;
}
