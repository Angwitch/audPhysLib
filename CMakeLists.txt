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
	src/signal.cpp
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

		# The studio's engine as one library: the instruments, their tables, rooms and patterns
		find_package(Threads REQUIRED)
		add_library(daw_engine STATIC apps/daw/engine/instruments.cpp apps/daw/engine/studio.cpp apps/daw/engine/tables.cpp)
		target_include_directories(daw_engine PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/apps/daw/engine)
		target_link_libraries(daw_engine PUBLIC audphys Threads::Threads)
		target_compile_options(daw_engine PRIVATE ${AUDPHYS_WARNINGS})

		# The desktop studio's bridge (page <-> native engine) and its check, which needs no window
		# engine_id.hpp names this build of the engine, for saved notes and instrument renders
		file(GLOB engine_files CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp ${CMAKE_CURRENT_SOURCE_DIR}/include/audphys/*.hpp)
		foreach(f instruments.cpp instruments.hpp studio.cpp studio.hpp tables.cpp tables.hpp)
			list(APPEND engine_files ${CMAKE_CURRENT_SOURCE_DIR}/apps/daw/engine/${f})
		endforeach()
		string(REPLACE ";" "|" engine_list "${engine_files}")
		string(TOUPPER "${CMAKE_BUILD_TYPE}" build_type)
		set(engine_options "${CMAKE_SYSTEM_NAME} ${CMAKE_SYSTEM_PROCESSOR} ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION} [${CMAKE_BUILD_TYPE}] ${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${build_type}}")
		set(engine_id ${CMAKE_CURRENT_BINARY_DIR}/engine_id/engine_id.hpp)
		set(engine_id_script ${CMAKE_CURRENT_SOURCE_DIR}/apps/daw/desktop/engine_id.cmake)
		file(CONFIGURE OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/engine_id/options.txt CONTENT "${engine_options}")  # changes only when they do
		add_custom_command(OUTPUT ${engine_id}
			COMMAND ${CMAKE_COMMAND} "-DFILES=${engine_list}" "-DOPTIONS=${engine_options}" -DOUT=${engine_id} -P ${engine_id_script}
			DEPENDS ${engine_files} ${engine_id_script} ${CMAKE_CURRENT_BINARY_DIR}/engine_id/options.txt
			COMMENT "Naming the engine's build" VERBATIM)
		add_library(daw_bridge STATIC apps/daw/desktop/bridge.cpp ${engine_id})
		target_include_directories(daw_bridge PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/apps/daw/desktop PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/engine_id)
		target_link_libraries(daw_bridge PUBLIC daw_engine)
		target_compile_options(daw_bridge PRIVATE ${AUDPHYS_WARNINGS})
		add_executable(daw_bridge_check apps/daw/desktop/bridge_check.cpp)
		target_link_libraries(daw_bridge_check PRIVATE daw_bridge)
		target_compile_options(daw_bridge_check PRIVATE ${AUDPHYS_WARNINGS})
	endif()
endif()

# ---- Desktop studio (apps/daw/desktop): the studio in a native window, engine native ---------------
# Needs the webview library: on MSYS2, pacman -S mingw-w64-ucrt-x86_64-webview mingw-w64-ucrt-x86_64-webview2-loader;
# elsewhere, an installed webview or its source tree (-D AUDPHYS_WEBVIEW_SOURCE=<path to webview>).
option(AUDPHYS_BUILD_DESKTOP "Build the desktop studio (needs the webview library)" ON)
set(AUDPHYS_WEBVIEW_SOURCE "" CACHE PATH "Source tree of the webview library, when it is not installed")
if(AUDPHYS_BUILD_DESKTOP AND AUDPHYS_BUILD_DAW AND TARGET daw_bridge)
	if(MINGW)
		# MSYS2 installs webview beside the compiler (C:/msys64/ucrt64/lib/cmake/webview): look there too, so
		# that a CMake from outside MSYS2 (e.g. run from PowerShell) finds it
		get_filename_component(audphys_mingw_prefix "${CMAKE_CXX_COMPILER}" DIRECTORY)
		get_filename_component(audphys_mingw_prefix "${audphys_mingw_prefix}" DIRECTORY)
		list(APPEND CMAKE_PREFIX_PATH "${audphys_mingw_prefix}")
		# webview finds Microsoft's WebView2.h only in MSWebView2_ROOT; MSYS2's webview2-loader puts it in include/
		if(NOT DEFINED MSWebView2_ROOT AND EXISTS "${audphys_mingw_prefix}/include/WebView2.h")
			set(MSWebView2_ROOT "${audphys_mingw_prefix}")
		endif()
	endif()
	find_package(webview CONFIG QUIET)
	if(NOT TARGET webview::core AND AUDPHYS_WEBVIEW_SOURCE)
		set(WEBVIEW_BUILD_SHARED_LIBRARY OFF CACHE BOOL "" FORCE)
		set(WEBVIEW_BUILD_STATIC_LIBRARY OFF CACHE BOOL "" FORCE)
		set(WEBVIEW_USE_COMPAT_MINGW ON CACHE BOOL "" FORCE)
		add_subdirectory(${AUDPHYS_WEBVIEW_SOURCE} ${CMAKE_CURRENT_BINARY_DIR}/webview EXCLUDE_FROM_ALL)
	endif()
	if(TARGET webview::core)
		set(page ${CMAKE_CURRENT_BINARY_DIR}/generated/studio_page.hpp)
		set(web ${CMAKE_CURRENT_SOURCE_DIR}/apps/daw/web)
		add_custom_command(OUTPUT ${page}
			COMMAND ${CMAKE_COMMAND} -DWEB=${web} -DOUT=${page} -P ${CMAKE_CURRENT_SOURCE_DIR}/apps/daw/desktop/embed.cmake
			DEPENDS ${web}/index.html ${web}/daw.css ${web}/daw.js ${web}/score_d810.js ${CMAKE_CURRENT_SOURCE_DIR}/apps/daw/desktop/embed.cmake
			COMMENT "Embedding the studio page")
		add_executable(audphys_studio WIN32 apps/daw/desktop/main.cpp ${page})
		target_include_directories(audphys_studio PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/generated)
		target_link_libraries(audphys_studio PRIVATE daw_bridge webview::core)
		if(WIN32)
			target_link_libraries(audphys_studio PRIVATE comdlg32)  # the file dialogs
		endif()
		# the window library's own headers are not held to this project's warning rules
		target_compile_options(audphys_studio PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall>)
		if(MINGW)
			# one .exe that runs outside the MSYS2 shell: no libstdc++ / winpthread DLLs to ship
			target_link_options(audphys_studio PRIVATE -static)
		endif()
	else()
		if(WIN32 AND NOT MINGW)
			message(WARNING "audPhys: the desktop studio (audphys_studio) will NOT be built: on Windows it is built with "
				"MSYS2's MinGW compiler, and this build folder uses ${CMAKE_CXX_COMPILER_ID}. Delete the build folder and "
				"configure with:  cmake -S . -B build -G \"MinGW Makefiles\"  (apps/daw/desktop/README.md).")
		else()
			message(WARNING "audPhys: the desktop studio (audphys_studio) will NOT be built: the webview library was not found. "
				"Install it (apps/daw/desktop/README.md), then run this configure step again.")
		endif()
	endif()
endif()
