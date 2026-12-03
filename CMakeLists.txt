cmake_minimum_required(VERSION 3.20)
project(audphys VERSION 0.2.0 LANGUAGES CXX)

# ---- Library ---------------------------------------------------------------------
# Templates (tools.hpp, analytic.hpp) live in headers; everything else is compiled once
# into a static library that programs link against.
add_library(audphys STATIC
	src/acoustics.cpp src/sparse.cpp src/room.cpp src/mesh.cpp src/fem.cpp
	src/analytic.cpp
	src/bars.cpp
	src/export.cpp
	src/fourier.cpp
	src/linalg.cpp
	src/instrument.cpp
	src/membranes.cpp
	src/modal.cpp
	src/oscillators.cpp
	src/pipes.cpp
	src/plates.cpp
	src/special.cpp
	src/strings.cpp
)
target_include_directories(audphys PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(audphys PUBLIC cxx_std_20)

# Warnings are errors inside this project only, so users of the library are not affected.
set(AUDPHYS_WARNINGS
	$<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra -Wpedantic -Werror>
	$<$<CXX_COMPILER_ID:MSVC>:/W4 /WX>)
target_compile_options(audphys PRIVATE ${AUDPHYS_WARNINGS})

# ---- Tests -----------------------------------------------------------------------
option(AUDPHYS_BUILD_TESTS "Build the test runner" ON)
if (AUDPHYS_BUILD_TESTS)
	enable_testing()
	file(GLOB AUDPHYS_TEST_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_*.cpp)
	add_executable(audphys_tests tests/main.cpp ${AUDPHYS_TEST_SOURCES})
	target_link_libraries(audphys_tests PRIVATE audphys)
	target_compile_options(audphys_tests PRIVATE ${AUDPHYS_WARNINGS})
	add_test(NAME audphys_tests COMMAND audphys_tests)
endif()

# ---- Examples --------------------------------------------------------------------
option(AUDPHYS_BUILD_EXAMPLES "Build the example programs" ON)
if (AUDPHYS_BUILD_EXAMPLES)
	file(GLOB AUDPHYS_EXAMPLES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/examples/*.cpp)
	foreach(src ${AUDPHYS_EXAMPLES})
		get_filename_component(name ${src} NAME_WE)
		add_executable(${name} ${src})
		target_link_libraries(${name} PRIVATE audphys)
		target_compile_options(${name} PRIVATE ${AUDPHYS_WARNINGS})
	endforeach()
endif()

# ---- Verification against scipy (see verification/README.md) ------------------------
option(AUDPHYS_BUILD_VERIFICATION "Build the value dumper used by verification/verify_scipy.py" ON)
if (AUDPHYS_BUILD_VERIFICATION)
	add_executable(audphys_dump verification/dump.cpp)
	target_link_libraries(audphys_dump PRIVATE audphys)
	target_compile_options(audphys_dump PRIVATE ${AUDPHYS_WARNINGS})
endif()

# ---- DAW application (apps/daw): instrument designs, table generator, native render check ----------
option(AUDPHYS_BUILD_DAW "Build the DAW example application's native tools" ON)
if(AUDPHYS_BUILD_DAW)
	add_executable(daw_generate_tables apps/daw/engine/generate_tables.cpp)
	target_link_libraries(daw_generate_tables PRIVATE audphys)
	target_compile_options(daw_generate_tables PRIVATE ${AUDPHYS_WARNINGS})
	if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/apps/daw/engine/tables.cpp)
		add_executable(daw_render_check apps/daw/engine/render_check.cpp apps/daw/engine/instruments.cpp apps/daw/engine/tables.cpp)
		target_link_libraries(daw_render_check PRIVATE audphys)
		target_compile_options(daw_render_check PRIVATE ${AUDPHYS_WARNINGS})
	endif()
endif()
