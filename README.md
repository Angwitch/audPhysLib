[![Try audPhys Studio](https://img.shields.io/badge/Try_it-audPhys_Studio-009999)](https://mementolanangwitch.github.io/audPhysLib/)
[![Language: C++20](https://img.shields.io/badge/Language-C%2B%2B20-yellow)](https://en.cppreference.com/w/cpp/20)
[![Build: CMake 3.20+](https://img.shields.io/badge/Build-CMake_3.20%2B-064f8c)](https://cmake.org/)
[![Dependencies: none](https://img.shields.io/badge/Dependencies-none-009933)](#compiling-and-compatibility)
[![Tests: 196](https://img.shields.io/badge/Tests-196-660099)](#automated-tests)

# audPhysLib: a C++20 library for building musical instruments from physics

GitHub: <https://github.com/Angwitch/audPhysLib>\
Try the feature-rich DAW that utilizes this library in your browser: [**audPhys Studio**](https://mementolanangwitch.github.io/audPhysLib/)

[![audPhys Studio: a string quartet on the stage, with the piano roll showing the violin's pitch lines](apps/daw/studio.png)](https://mementolanangwitch.github.io/audPhysLib/)

* [Introduction](#introduction)
  * [Motivation](#motivation)
  * [The one idea to know](#the-one-idea-to-know)
  * [Overview of features](#overview-of-features)
* [Getting started](#getting-started)
  * [Compiling and compatibility](#compiling-and-compatibility)
  * [Adding the library to your project](#adding-the-library-to-your-project)
  * [Your first sound](#your-first-sound)
  * [Units and conventions](#units-and-conventions)
* [Making parts](#making-parts)
  * [Strings](#strings)
  * [Bars, drumheads and plates](#bars-drumheads-and-plates)
  * [Any shape, with finite elements](#any-shape-with-finite-elements)
  * [Beams and round shells](#beams-and-round-shells)
  * [Parts from your own measurements](#parts-from-your-own-measurements)
* [Joining parts](#joining-parts)
  * [Joints](#joints)
  * [Contacts that only push](#contacts-that-only-push)
* [Playing](#playing)
  * [Plucking and striking](#plucking-and-striking)
  * [Hammers and mallets](#hammers-and-mallets)
  * [Bows](#bows)
  * [Reeds](#reeds)
  * [Changing the pitch while it sounds](#changing-the-pitch-while-it-sounds)
  * [Writing your own exciter](#writing-your-own-exciter)
* [Listening](#listening)
  * [Pickups](#pickups)
  * [Radiators and microphones](#radiators-and-microphones)
  * [Rooms](#rooms)
  * [Measuring and saving sound](#measuring-and-saving-sound)
* [audPhys Studio](#audphys-studio)
  * [What it is](#what-it-is)
  * [The instruments](#the-instruments)
  * [Playing controls and construction controls](#playing-controls-and-construction-controls)
  * [The stage and the room](#the-stage-and-the-room)
  * [Pitch and dynamics lines](#pitch-and-dynamics-lines)
  * [Projects, exports and saved notes](#projects-exports-and-saved-notes)
  * [The desktop program](#the-desktop-program)
  * [Rebuilding the browser engine](#rebuilding-the-browser-engine)
  * [Using the Studio's instruments from C++](#using-the-studios-instruments-from-c)
* [Testing the library](#testing-the-library)
  * [Automated tests](#automated-tests)
  * [Verification against independent references](#verification-against-independent-references)
  * [Known problems and limitations](#known-problems-and-limitations)
* [Example programs](#example-programs)
* [Library reference](#library-reference)
  * [Modules](#modules)
  * [The `ModalModel` class](#the-modalmodel-class)
  * [The `Instrument` class](#the-instrument-class)
  * [The exciters](#the-exciters)
  * [Functions that make a part](#functions-that-make-a-part)
  * [The `room` functions](#the-room-functions)
  * [Numerical tools](#numerical-tools)
* [About the project](#about-the-project)
  * [Repository layout](#repository-layout)
  * [Acknowledgements and sources](#acknowledgements-and-sources)
  * [Copyright](#copyright)

## Introduction

### Motivation

Most software instruments play back recordings, or shape simple waves until they sound about right. audPhysLib uses physical acoustics to "play" simulated instruments. It takes a described object and works out how that object vibrates, lets something hit, bow or blow it, and computes the pressure that reaches a microphone. 

Because the numbers are physical, changing them has physical results. A shorter piano string becomes more inharmonic, a heavier hammer sounds duller, and a bar with an arch cut out of it moves its overtone. You can also ask questions a recording cannot answer, such as what a marimba would sound like if its bars were made of a different wood.

The library is guided by three principles. First, *self-containment*: it uses only the C++ standard library, so even the Fourier transform, the Bessel functions and the eigenvalue solver are its own. Second, *one common language*: every vibrating object, whatever its shape, ends up as the same kind of data, so any part can be joined to any other. Third, *checking*: results are compared with exact solutions or independent calculations wherever they exist.

### The one idea to know

You do not need a background in acoustics to use this library, but one idea makes everything else fall into place.

**Anything that vibrates can only ring in certain fixed shapes, called modes, and each mode behaves like one mass on one spring.**

Pluck a string, and it moves as a sum of simple curves: one arch, two arches, three arches and so on. Each curve swings at its own pitch and fades at its own rate. A drumhead or a guitar top does the same with more complicated shapes. Once you know the modes, you know everything about how the object will ring.

So every object in the library boils down to the same four things for each mode:

| What       | In the code     | Meaning                                               |
| ---------- | --------------- | ----------------------------------------------------- |
| Frequency  | `omega(n)`      | How fast mode `n` swings                              |
| Decay rate | `decay_rate(n)` | How quickly it fades                                  |
| Modal mass | `modal_mass(n)` | How hard it is to set moving                          |
| Shape      | `shape(n, p)`   | How far the point `p` moves when the mode swings by 1 |

These four things together are a `ModalModel`. The rest of the library either makes `ModalModel`s, plays them, or turns their motion into sound.

### Overview of features

* **Parts:**
  * [Strings](#strings), flexible or stiff, with losses to the air, inside the material and through the supports.
  * [Bars](#bars-drumheads-and-plates), Timoshenko bars, with ten combinations of free, clamped, hinged and sliding ends.
  * [Drumheads](#bars-drumheads-and-plates), with the weight of the air they carry, a kettle behind them, or a second head on the same shell.
  * [Plates](#bars-drumheads-and-plates), round and rectangular.
  * [Pipes](#reeds), closed, open or flanged, with wall losses.
  * [Any outline and any material](#any-shape-with-finite-elements) by finite elements: wood with a grain, holes, varying thickness, point supports and masses, and curved shells such as cymbals.
  * [Your own measured resonances](#parts-from-your-own-measurements).
* **Exciters:**
  * [Hammers, mallets](#hammers-and-mallets), [bows](#bows) and [reeds](#reeds), each solved together with the part it acts on, at every sample.
  * [Rigid or springy joints](#joints) between parts, and [contacts](#contacts-that-only-push) that push but never pull.
  * [Pitch bends and slides](#changing-the-pitch-while-it-sounds) while a note sounds.
  * [A small base class](#writing-your-own-exciter) for adding your own way of playing.
* **Listening:**
  * [Microphones](#radiators-and-microphones) with a position, a direction, a pattern, the proximity effect, self-noise and clipping.
  * [Rooms](#rooms) with walls that absorb each pitch differently.
* **Tools:**
  * [FFT of any length, Bessel functions, eigenvalue solvers, root finding and integration](#numerical-tools), with no outside dependencies.
* **audPhys Studio:**
  * A [music program](#audphys-studio) with fourteen instruments built from the library, which runs in a browser or as a desktop program.

## Getting started

### Compiling and compatibility

audPhysLib needs a C++20 compiler and [CMake](https://cmake.org/) 3.20 or later. There is nothing else to install. The library is regularly built with GCC, on Windows through [MSYS2](https://www.msys2.org/) (MinGW) and on Linux, and with Clang for WebAssembly. The build files also contain settings for MSVC, but it is not tested regularly.

To build everything, run the following commands in the root folder of the repository:

* Windows, with MSYS2's compiler:
  
  ```bash
  cmake -S . -B build -G "MinGW Makefiles" -D CMAKE_BUILD_TYPE=Release
  cmake --build build -j
  ```

* Linux and macOS:
  
  ```bash
  cmake -S . -B build -D CMAKE_BUILD_TYPE=Release
  cmake --build build -j
  ```

Note: Always give a build type. An optimised `Release` build renders about nine times faster than a build with no type at all.

The following options can be switched off with `-D <option>=OFF` if you only need part of the repository:

### Adding the library to your project

Copy or clone the repository into your project, and add two lines to your `CMakeLists.txt`:

```cmake
add_subdirectory(audPhysLib)
target_link_libraries(my_program PRIVATE audphys)
```

To avoid building the tests, the examples and the Studio along with your own program, switch them off before `add_subdirectory()`:

```cmake
foreach(part TESTS EXAMPLES VERIFICATION DAW DESKTOP)
    set(AUDPHYS_BUILD_${part} OFF CACHE BOOL "" FORCE)
endforeach()
```

Then include the whole library with one header:

```cpp
#include "audphys/audphys.hpp"
```

You can also include only the headers you need, such as `audphys/strings.hpp`; see the list of [modules](#modules).

### Your first sound

The following program plucks a guitar string and saves three seconds of it:

```cpp
#include "audphys/audphys.hpp"
#include <cstdio>    // std::printf
#include <numbers>   // std::numbers::pi

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi;

    // A plain steel high E string: 65 cm long, 0.38 g/m, tuned by 70 N of tension, 0.15 mm in radius.
    // The last argument is Young's modulus; its imaginary part is the string's own friction.
    const strings::String high_e(0.65, 3.8e-4, 69.8, 1.5e-4, {2e11, 4e7});

    // Find every mode up to 12 kHz.
    const ModalModel model = strings::modal_model(high_e, Air(), 2 * pi * 12000.0);
    std::printf("%zu modes, the first at %.1f Hz\n", model.count(), model.omega(0) / (2 * pi));

    Instrument guitar(48000);                                 // 48,000 steps per second
    const std::size_t part = guitar.add_part(model);          // the string is now part number 0
    guitar.add_pickup(guitar.at(part, {0.02}));               // listen 2 cm from the end
    guitar.pluck(guitar.at(part, {0.12}), 2e-3);              // lift by 2 mm at 12 cm, and let go

    std::vector<std::vector<float>> sound = guitar.render(3 * 48000);   // three seconds
    for (float& s : sound[0]) s *= 1000.0f;                             // metres to about full scale
    if (write_mono_wav("string.wav", 48000, 24, sound[0])) std::printf("wrote string.wav\n");
}
```

It will print:

```none
36 modes, the first at 329.7 Hz
wrote string.wav
```

Every program that uses the library follows the same four steps:

1. **Describe an object.** `strings::String` holds the string's length, weight per metre, tension, radius and material.
2. **Find its modes.** `strings::modal_model()` returns a `ModalModel`. Here it contains every mode up to 12 kHz.
3. **Assemble an instrument.** `add_part()` puts the model into an `Instrument`, `at()` names a point on it, and `add_pickup()` listens there.
4. **Play and render.** `pluck()` sets the string moving, and `render()` returns the sound, one list of samples per channel.

## Making parts

### Strings

A string is described by its length, linear density (mass per metre), tension, radius and Young's modulus, in that order. Young's modulus measures how stiff the material is. It is a complex number: the real part is the stiffness, and the imaginary part is the energy lost to friction inside the string.

```cpp
const strings::String s(0.65, 3.8e-4, 69.8, 1.5e-4, {2e11, 4e7});
const ModalModel fixed = strings::modal_model(s, Air(), w_max);                                          // held at both ends
const ModalModel on_bridge = strings::modal_model(s, Air(), w_max, strings::End::Free, strings::End::Fixed);   // to be joined at x = 0
```

The imaginary part acts as a loss for the *whole* string, so treat it as a number to fit by ear or by measurement, not as a handbook value for the material. The examples use 0.0002 to 0.001 of the real part.

An ideal string has overtones at exact multiples of its lowest pitch. A real wire also resists bending, which raises the higher overtones; this is part of what makes a piano sound like a piano. `strings::stiff_modal_model()` includes it:

```cpp
#include "audphys/audphys.hpp"
#include <cstdio>
#include <numbers>

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi;

    // Middle C on a piano: 62 cm of 1 mm steel wire at 670 N.
    const strings::String c4(0.62, 6.34e-3, 670.0, 5e-4, {2.02e11, 1.0});
    const ModalModel wire = strings::stiff_modal_model(c4, 5e-4, Air(), 2 * pi * 9000.0);

    std::printf("inharmonicity B = %.2e\n", strings::inharmonicity(c4, 5e-4));
    for (const std::size_t n : {1, 2, 4, 8, 16})
    {
        const double harmonic = n * wire.omega(0);
        std::printf("partial %2zu: %7.1f Hz, %5.1f cents sharp of a harmonic\n", n, wire.omega(n - 1) / (2 * pi),
                    signal::cents(harmonic, wire.omega(n - 1)));
    }
}
```

It will print:

```none
inharmonicity B = 3.80e-04
partial  1:   262.2 Hz,   0.0 cents sharp of a harmonic
partial  2:   524.7 Hz,   1.0 cents sharp of a harmonic
partial  4:  1051.8 Hz,   4.9 cents sharp of a harmonic
partial  8:  2122.7 Hz,  20.5 cents sharp of a harmonic
partial 16:  4393.9 Hz,  80.0 cents sharp of a harmonic
```

A cent is a hundredth of a semitone, so the sixteenth partial is almost a whole semitone sharp.

To go the other way, from a note to a string, use `strings::mass_for_pitch()`, `strings::stiff_mass_for_pitch()` or `strings::solid_wire_mass_for_pitch()`. They return the linear density that a string of a given length and tension needs.

### Bars, drumheads and plates

These shapes have exact or nearly exact formulas, so their modes are found quickly. The following program computes one of each:

```cpp
#include "audphys/audphys.hpp"
#include <cstdio>
#include <numbers>

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi;

    // A steel glockenspiel bar, 15 cm x 3 cm x 8 mm, free at both ends.
    const double L = 0.15, width = 0.03, height = 0.008;
    const bars::Bar steel = bars::Bar::isotropic(L, width * height, width * height * height * height / 12, 2e11, 0.3, 7850,
                                                 bars::kprime_rectangle(0.3));
    const bars::BarModes bar(steel, bars::BoundaryConditions::Free, bars::BoundaryConditions::Free, 2 * pi * 20000);
    std::printf("bar:     ");
    for (std::size_t n = 0; n < bar.count(); ++n) std::printf(" %7.0f Hz (x %.2f)", bar.omega(n) / (2 * pi), bar.omega(n) / bar.omega(0));

    // A 66 cm timpani head: first alone, then carrying air on both faces over a 140 litre kettle.
    const membranes::CircularMembrane head(0.328, 3990, 0.262);
    std::printf("\ntimpani:  mode   alone      in air\n");
    for (const auto& mode : membranes::air_loaded_modes(head, Air(), 2 * pi * 400, 0.0, 0.14, 2))
        if (mode.n == 1 && mode.m >= 1)
            std::printf("         (%zu,1) %6.1f Hz  %6.1f Hz\n", mode.m, head.mode_frequencies(mode.m, 1) / (2 * pi), mode.omega / (2 * pi));

    // A clamped steel disc, 20 cm across and 1 mm thick.
    const plates::CircularPlate disc(plates::Plate(7850, 0.3, 2e11, 1e-3), 0.1, plates::BoundaryCondition::Clamped);
    std::printf("disc:     first mode %.1f Hz\n", disc.frequency(0, 1) / (2 * pi));
}
```

It will print:

```none
bar:         1826 Hz (x 1.00)    4942 Hz (x 2.71)    9446 Hz (x 5.17)   15131 Hz (x 8.29)
timpani:  mode   alone      in air
         (1,1)  229.4 Hz   158.6 Hz
         (2,1)  307.5 Hz   233.3 Hz
         (3,1)  382.0 Hz   305.4 Hz
         (4,1)  454.4 Hz   375.8 Hz
disc:     first mode 248.3 Hz
```

There is a lot of music in these numbers. The bar's overtones are nowhere near whole multiples, which is why a glockenspiel sounds bright and bell-like. The timpani head on its own is not much better. But a drumhead is so light that the air it moves weighs about as much as the head itself, and this lowers the slow modes more than the fast ones. In air the four modes stand at 1 : 1.47 : 1.93 : 2.37, close to the 2 : 3 : 4 : 5 that the ear hears as a clear note.

Each shape can then be turned into a part with its own `modal_model()` function; see [the list](#functions-that-make-a-part). For a drum with two heads joined by the air between them, use `membranes::tuned_heads()`, which also finds the tension for a wanted pitch.

### Any shape, with finite elements

When there is no formula, the shape is cut into small triangles. Inside each one the motion is a simple curve, and joining them all together gives the modes of the whole. This is the finite-element method, and it lives in the `audphys::fem` namespace.

A shape is described by an outline and, optionally, some holes. `fem::triangulate()` fills it with triangles of about the size you ask for. The following program makes an oval wooden soundboard, taps it, and listens with a microphone:

```cpp
#include "audphys/audphys.hpp"
#include <cstdio>
#include <memory>
#include <numbers>

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi;

    // An oval spruce plate, 40 x 28 cm, with a round hole, 3 mm thick in the middle and thinner at the edge.
    const fem::Region outline{fem::Loop::ellipse(0.20, 0.14), {fem::Loop::circle(0.03, {0.08, 0.0})}};
    const Point tap{-0.05, 0.02};
    const fem::Mesh mesh = fem::triangulate(outline, 0.012, {tap});   // the tapped point becomes a mesh point

    fem::Plate plate{};
    plate.mesh = mesh;
    plate.material = fem::PlateMaterial::orthotropic(12e9, 0.9e9, 0.37, 0.72e9, 420);   // grain along x
    plate.thickness = [](const Point& p) { return 0.003 - 0.001 * (p.x * p.x / 0.04 + p.y * p.y / 0.0196); };
    plate.edges = {fem::Edge::Clamped, fem::Edge::Free};   // the outline is glued down, the hole is free

    const ModalModel top = fem::modal_model(plate, 2 * pi * 2000, 0.02);
    std::printf("%zu triangles, %zu modes below 2 kHz:", mesh.triangles.size(), top.count());
    for (std::size_t n = 0; n < 5; ++n) std::printf(" %.0f", top.omega(n) / (2 * pi));
    std::printf(" ... Hz\n");

    Instrument ins(48000);
    const auto part = ins.add_part(top);
    ins.set_radiator(part, std::make_shared<fem::BaffledMesh>(top, mesh, Point{}));
    acoustics::Microphone mic;
    mic.position = {0.0, 0.0, 0.5};   // half a metre in front
    mic.pattern = 0.5;                // cardioid
    ins.add_microphone(mic);
    ins.add<Mallet>(ins.at(part, tap), 0.0, 0.01, 0.8e-3);   // a knuckle: 0.01 N s over 0.8 ms
    const auto sound = ins.render(24000);
    float peak = 0;
    for (float s : sound[0]) peak = std::max(peak, std::abs(s));
    std::printf("the microphone gives %.1f mV at the peak\n", 1000 * peak);
}
```

It will print:

```none
1356 triangles, 43 modes below 2 kHz: 106 190 259 321 354 ... Hz
the microphone gives 97.8 mV at the peak
```

A few points are worth knowing:

* **Size of the triangles.** For a plate, use elements no larger than a tenth of the wavelength of the highest mode you want; for a membrane, a sixth. The error falls with the square of the size, so halving the triangles makes a plate four times more accurate.
* **Points that matter.** Pass the places where you support, strike or listen to `triangulate()` as extra points. They become corners of the mesh, exactly where you put them. This is required for supports and point masses, and it is strongly recommended for any point on a curved edge ([see below](#known-problems-and-limitations)).
* **Edges.** There is one condition per outline or hole: `Free`, `Fixed` (cannot move, but can tilt) or `Clamped` (can do neither).
* **Curved plates.** If you give a `fem::Plate` a `surface`, a function that carries each point of the flat mesh to its place in space, the plate becomes a thin shell.

### Beams and round shells

Two common shapes have their own, much faster solvers. `fem::Beam` is a bar whose cross-section changes along its length. `fem::RoundShell` is a shell that is round about an axis, such as a cymbal, a bell or a bowl; it is solved on its profile alone.

```cpp
#include "audphys/audphys.hpp"
#include <cstdio>
#include <numbers>

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi;

    // A marimba bar: rosewood, 40 cm long, with a parabolic arch cut out from below.
    fem::Beam bar{};
    bar.length = 0.40;
    bar.E = 2.0e10, bar.G = 1.5e9, bar.density = 1050;
    bar.section = [](double x)
    {
        const double u = (x - 0.20) / 0.13;                                  // the arch spans the middle 26 cm
        const double depth = std::abs(u) < 1 ? 0.013 * (1 - u * u) : 0.0;    // 13 mm at its deepest
        return fem::Section::rectangle(0.055, 0.022 - depth);
    };
    const ModalModel arched = fem::modal_model(bar, 2 * pi * 4000);
    bar.section = [](double) { return fem::Section::rectangle(0.055, 0.022); };
    const ModalModel plain = fem::modal_model(bar, 2 * pi * 4000);
    std::printf("plain bar:  %.0f Hz, overtone x %.2f\n", plain.omega(0) / (2 * pi), plain.omega(1) / plain.omega(0));
    std::printf("arched bar: %.0f Hz, overtone x %.2f\n", arched.omega(0) / (2 * pi), arched.omega(1) / arched.omega(0));

    // A 40 cm cymbal: 1 mm of bronze, domed by 2 cm, solved on its profile alone.
    fem::RoundShell cymbal{};
    cymbal.inner = 0.006, cymbal.outer = 0.20;
    cymbal.profile = [](double r) { return Point{r, 0.0, 0.02 * (1 - r * r / 0.04)}; };
    cymbal.material = fem::PlateMaterial::isotropic(1.1e11, 0.34, 8700);
    cymbal.thickness = [](double) { return 1e-3; };
    const auto modes = fem::round_modes(cymbal, 2 * pi * 8000);
    std::printf("cymbal: %zu shapes below 8 kHz, the lowest at %.1f Hz with %zu nodal diameters\n", modes.size(), modes[0].omega / (2 * pi), modes[0].waves);
}
```

It will print:

```none
plain bar:  599 Hz, overtone x 2.58
arched bar: 247 Hz, overtone x 3.78
cymbal: 261 shapes below 8 kHz, the lowest at 23.6 Hz with 2 nodal diameters
```

This is how marimbas are tuned. Carving an arch lowers the first mode much more than the second, which moves the overtone from 2.58 towards 4 times the note, two octaves above. The example program [`marimba_bar.cpp`](examples/marimba_bar.cpp) searches for the length and arch that hit both exactly.

### Parts from your own measurements

A part does not have to come from a formula. If you have measured the resonances of a real object, you can put them straight into a `ModalModel`:

```cpp
#include "audphys/audphys.hpp"
#include <cstdio>
#include <numbers>

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi;

    // Four resonances measured on a real wooden body: frequency [Hz], Q, and effective mass [kg].
    const double f[] = {105, 210, 390, 560}, Q[] = {20, 25, 30, 35}, mass[] = {0.12, 0.09, 0.15, 0.20};
    std::vector<double> omega, decay, modal_mass;
    for (int n = 0; n < 4; ++n)
    {
        omega.push_back(2 * pi * f[n]);
        decay.push_back(omega.back() / (2 * Q[n]));   // Q = w / 2a
        modal_mass.push_back(mass[n]);
    }
    // At the bridge every shape is 1 by definition, so the shape function ignores its arguments.
    const ModalModel body(omega, decay, modal_mass, [](std::size_t, const Point&) { return 1.0; });

    ModalBank bank(body, 1.0 / 48000);   // the engine underneath Instrument, for one part
    const std::size_t bridge = bank.add_point({});
    bank.apply_impulse(bridge, 0.01);
    const double start = bank.energy();
    for (int k = 0; k < 4800; ++k) bank.step();
    std::printf("0.1 s after a tap, %.2f%% of the energy is left\n", 100 * bank.energy() / start);
}
```

It will print:

```none
0.1 s after a tap, 1.18% of the energy is left
```

This program also shows `ModalBank`, the engine that `Instrument` uses for each of its parts. It advances every mode with the exact solution for a force held constant over one sample, so modes never drift out of tune, whatever the sample rate. In most programs you will not need to touch it.

## Joining parts

### Joints

Real instruments are made of parts that push on each other. A string on its own is almost silent; it is the bridge and the wood that move the air. `connect()` joins two points so that they move together:

```cpp
#include "audphys/audphys.hpp"
#include <cstdio>
#include <numbers>

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi, L = 0.65;

    // The string's bridge end (x = 0) is free: whatever we join it to decides how it moves.
    const strings::String high_e(L, 3.8e-4, 69.8, 1.5e-4, {2e11, 4e7});
    const ModalModel string = strings::modal_model(high_e, Air(), 2 * pi * 12000.0, strings::End::Free, strings::End::Fixed);

    // The bridge and the wood around it, as one lump: 50 g on a spring, resonating at 180 Hz.
    const double m = 0.05, w = 2 * pi * 180;
    const ModalModel bridge = oscillators::modal_model(oscillators::Oscillator(m, m * w * w, m * w / 15));

    Instrument guitar(48000);
    const auto s = guitar.add_part(string);
    const auto b = guitar.add_part(bridge);
    guitar.connect(guitar.at(s, {0.0}), guitar.at(b, {}));    // a rigid joint
    guitar.add_pickup(guitar.at(b, {}), Measure::Velocity);   // the bridge is what moves the air
    guitar.pluck(guitar.at(s, {0.12}), 2e-3);                 // bends the string AND the bridge

    const double start = guitar.energy();
    for (int second = 1; second <= 3; ++second)
    {
        guitar.render(48000);
        std::printf("after %d s: %5.2f%% of the energy is left\n", second, 100 * guitar.energy() / start);
    }
}
```

It will print:

```none
after 1 s:  5.14% of the energy is left
after 2 s:  0.40% of the energy is left
after 3 s:  0.04% of the energy is left
```

Note that the string is made with a free end at the bridge. The joint then supplies the real boundary. If the end were fixed, there would be nothing to join.

`connect(a, b, stiffness, damping)` joins the two points with a spring and a damper instead of rigidly. Any number of parts can be joined, and two points may be on the same part. All joints are solved together at every sample, by a rule that neither creates nor loses energy.

### Contacts that only push

A joint can pull as well as push. Two cymbals of a hi-hat, or a string near a fret, only push, and only while they touch. For these, use `add_contact()`:

```cpp
const std::size_t rims = hihat.add_contact(hihat.at(top, {0.17}), hihat.at(bottom, {0.17}), 2e5, 1.0, 0.5e-3);   // 0.5 mm apart
hihat.set_gap(rims, -0.2e-3);                                                                                // the foot goes down
```

The first point must lie above the second. A negative gap presses the two together. `set_gap()` can be called while the instrument plays.

## Exciters

### Plucking and striking

The two simplest ways to start a sound happen in an instant:

* `pluck(site, height)` lifts a point to the given height, waits for everything to settle, and lets go. If the part is joined to others, they bend with it, as they do when you pull a guitar string.
* `strike(site, impulse)` gives a point a sudden push, in newton-seconds.

Both add to whatever the instrument is already doing, so you can pluck a string that is still ringing.

### Hammers and mallets

 Exciters are created with `add<Type>()`, which takes the point where they act and their own settings, and returns a reference to them.

`Mallet` is a push with a fixed shape and duration. `Hammer` is a real mass with a felt tip. It flies at the part, compresses, and bounces off when it is ready. This program plays middle C softly, normally and loudly:

```cpp
#include "audphys/audphys.hpp"
#include <algorithm>
#include <cstdio>
#include <numbers>

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi, L = 0.62;
    const strings::String c4(L, 6.34e-3, 670.0, 5e-4, {2.02e11, 1.0});
    const ModalModel wire = strings::stiff_modal_model(c4, 5e-4, Air(), 2 * pi * 9000.0);

    for (const double speed : {0.5, 2.0, 5.0})   // soft, medium, hard [m/s]
    {
        Instrument piano(48000);
        const auto s = piano.add_part(wire);
        Hammer& hammer = piano.add<Hammer>(piano.at(s, {0.12 * L}), 2.97e-3, 4.5e9, 2.5, speed);
        double loudest = 0.0;
        int touching = 0;
        for (int k = 0; k < 960; ++k)   // the first 20 ms
        {
            piano.step();
            loudest = std::max(loudest, hammer.contact_force());
            touching += hammer.contact_force() > 0.0;
        }
        std::printf("%.1f m/s: peak force %5.1f N, in contact %.2f ms, leaves at %.2f m/s\n", speed, loudest, touching / 48.0, hammer.speed());
    }
}
```

It will print:

```none
0.5 m/s: peak force   1.9 N, in contact 2.52 ms, leaves at -0.37 m/s
2.0 m/s: peak force   9.0 N, in contact 2.06 ms, leaves at -1.29 m/s
5.0 m/s: peak force  24.5 N, in contact 1.88 ms, leaves at -3.08 m/s
```

Felt gets stiffer as it is squeezed, so a fast hammer stays on the string for a shorter time. A shorter contact excites higher modes, which is why a piano played loudly is not only louder but also brighter. 

### Bows

A bow grips the string and drags it along until the string's own tension tears it loose. It slips back, is caught again, and the cycle repeats once per period. 

```cpp
#include "audphys/audphys.hpp"
#include <algorithm>
#include <cstdio>
#include <numbers>

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi, L = 0.325;
    const strings::String a4(L, 6e-4, 49.08, 3.5e-4, {2e11, 4e7});

    Instrument violin(48000);
    const auto s = violin.add_part(strings::modal_model(a4, Air(), 2 * pi * 15000));
    Bow& bow = violin.add<Bow>(violin.at(s, {0.1 * L}), 0.0, 0.0);   // at rest, not pressing yet
    violin.add_pickup(violin.at(s, {0.002}));

    int slips = 0;
    bool was_sticking = true;
    std::vector<float> sound;
    for (int k = 0; k < 2 * 48000; ++k)
    {
        const double attack = std::min(1.0, k / 4800.0);   // speed and force rise together over 0.1 s
        bow.set_speed(0.15 * attack);                      // [m/s]
        bow.set_force(0.08 * attack);                      // [N]
        violin.step();
        sound.push_back(float(violin.output()));
        if (k >= 48000 && was_sticking && !bow.sticking()) ++slips;
        was_sticking = bow.sticking();
    }
    const double w = signal::crossing_omega(sound, 48000, 48000, 96000);
    std::printf("the string sounds at %.1f Hz and slips %d times a second\n", w / (2 * pi), slips);
}
```

It will print:

```none
the string sounds at 440.1 Hz and slips 440 times a second
```

One slip per period is what a good bow stroke does. If the bow presses too lightly the string slips several times per period and whistles; if it presses too hard the tone breaks up. With this string, the clean range is about 0.04 to 0.15 N. Note that speed and force rise together at the start, full force at low speed is a common way to get a scratch, for players and for programs.

### Reeds

A clarinet is a tube of air with a valve at one end. For a pipe, the library uses the same machinery with different names: the "force" is the flow of air going in, and the "velocity" is the pressure that comes back.

```cpp
#include "audphys/audphys.hpp"
#include <algorithm>
#include <cstdio>
#include <numbers>

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi;
    const Air air;
    const pipes::Pipe bore(0.57, 0.0075, pipes::End::OpenUnflanged, air);   // 57 cm long, 15 mm across
    const ModalModel column = pipes::input_modal_model(bore, 2 * pi * 8000);

    const double closing = 6000, zeta = 0.3, Z0 = bore.characteristic_impedance();
    const double peak = std::abs(bore.input_impedance(column.omega(0)));
    std::printf("resonances: %.0f, %.0f, %.0f Hz\n", column.omega(0) / (2 * pi), column.omega(1) / (2 * pi), column.omega(2) / (2 * pi));
    std::printf("starts to sound above %.0f Pa\n", closing * Reed::threshold(zeta, Z0, peak));

    for (const double breath : {1800.0, 3000.0})
    {
        Instrument clarinet(48000);
        const auto p = clarinet.add_part(column);
        const Site mouthpiece = clarinet.at(p, {});
        Reed& reed = clarinet.add<Reed>(mouthpiece, 0.0, closing, Reed::open_area(zeta, Z0, closing), air.get_rho());
        clarinet.add_pickup(mouthpiece, Measure::Velocity);   // for a pipe, "velocity" is pressure [Pa]
        float loudest = 0;
        for (int k = 0; k < 48000; ++k)
        {
            reed.set_pressure(breath * std::min(1.0, k / 2000.0));
            clarinet.step();
            if (k > 36000) loudest = std::max(loudest, std::abs(float(clarinet.output())));
        }
        std::printf("blowing at %.0f Pa: the mouthpiece pressure swings by %.0f Pa\n", breath, loudest);
    }
}
```

It will print:

```none
resonances: 147, 443, 740 Hz
starts to sound above 2221 Pa
blowing at 1800 Pa: the mouthpiece pressure swings by 0 Pa
blowing at 3000 Pa: the mouthpiece pressure swings by 3068 Pa
```

The resonances are close to 1 : 3 : 5, because the pipe is closed by the reed at one end and open at the other. And as with a real clarinet, nothing happens until you blow hard enough. `Reed::threshold()` predicts that point from the pipe's own resistance, and the simulation agrees.

To hear the pipe from outside, add `pipes::end_radiator()` and a [microphone](#radiators-and-microphones); see [`clarinet.cpp`](examples/clarinet.cpp).

### Changing the pitch while it sounds

`retune(part, scale)` multiplies all of a part's frequencies by `scale`, and keeps its motion, its joints and its microphones. It is meant to be called many times during a note, for vibrato, slides and bends:

```cpp
#include "audphys/audphys.hpp"
#include <cmath>
#include <cstdio>
#include <numbers>

using namespace audphys;

int main()
{
    const double pi = std::numbers::pi;
    const ModalModel string = strings::modal_model(strings::String(0.65, 3.8e-4, 69.8, 1.5e-4, {2e11, 4e7}), Air(), 2 * pi * 12000);
    Instrument guitar(48000);
    const auto s = guitar.add_part(string);
    guitar.add_pickup(guitar.at(s, {0.02}));
    guitar.pluck(guitar.at(s, {0.12}), 2e-3);

    std::vector<float> sound;
    for (int k = 0; k < 96000; ++k)
    {
        // Hold the note for a second, then bend it up by two semitones over a quarter of a second.
        const double semitones = 2.0 * std::min(1.0, std::max(0.0, (k - 48000) / 12000.0));
        if (k % 32 == 0) guitar.retune(s, std::pow(2.0, semitones / 12.0));
        guitar.step();
        sound.push_back(float(guitar.output()));
    }
    const double before = signal::peak_omega(sound, 48000, string.omega(0), 12000, 36000);
    const double after = signal::peak_omega(sound, 48000, string.omega(0) * std::pow(2.0, 2.0 / 12), 62000, 34000);
    std::printf("%.2f Hz, then %.2f Hz: up by %.1f cents\n", before / (2 * pi), after / (2 * pi), signal::cents(before, after));
}
```

It will print:

```none
329.68 Hz, then 370.05 Hz: up by 200.0 cents
```

It is enough to call `retune()` every few samples. The Studio does so every 32 samples, which is 0.67 ms.

### Writing your own exciter

To add a new way of playing, derive a class from `Exciter` and write one function, `force()`. The library calls it once per sample and tells it four things about the point it acts on:

* `free_y` and `free_v`: where the point would be at the end of this sample, and how fast it would be moving, if your exciter did nothing.
* `gain_y` and `gain_v`: how much each of these changes for every newton you apply.

Your function returns the force. Knowing both the undisturbed motion and the effect of a force lets you solve for the two together, instead of reacting one sample late, which is what makes naive simulations unstable. Here is a finger that rests on a string:

```cpp
#include "audphys/audphys.hpp"
#include <cstdio>
#include <numbers>

using namespace audphys;

// A finger resting on the string: a soft spring with some friction.
class Finger : public Exciter
{
public:
    Finger(Site site, double stiffness, double resistance) : Exciter(site), K(stiffness), R(resistance) {}

    double force(double /*t*/, double /*dt*/, double free_y, double free_v, double gain_y, double gain_v) override
    {
        // We want F = -K y - R v, where y = free_y + gain_y F and v = free_v + gain_v F. Solve for F.
        return -(K * free_y + R * free_v) / (1.0 + K * gain_y + R * gain_v);
    }

private:
    double K, R;
};

int main()
{
    const double pi = std::numbers::pi, L = 0.65;
    const ModalModel string = strings::modal_model(strings::String(L, 3.8e-4, 69.8, 1.5e-4, {2e11, 4e7}), Air(), 2 * pi * 12000);

    Instrument guitar(48000);
    const auto s = guitar.add_part(string);
    guitar.add_pickup(guitar.at(s, {0.02}));
    guitar.add<Finger>(guitar.at(s, {L / 2}), 200.0, 0.5);   // touch the middle: a flageolet
    guitar.pluck(guitar.at(s, {0.12}), 2e-3);

    const auto sound = guitar.render(48000);
    const double w = signal::peak_omega(sound[0], 48000, 2 * string.omega(0), 12000, 36000);
    std::printf("open string %.1f Hz, with the finger %.1f Hz\n", string.omega(0) / (2 * pi), w / (2 * pi));
}
```

It will print:

```none
open string 329.7 Hz, with the finger 659.4 Hz
```

Touching a string in the middle silences every mode that moves there and leaves the ones that do not, so the note jumps up an octave. \

The library also has two ready-made exciters for things that lie against a part: `Rattle`, a loose mass that lifts off and slaps back, such as a snare wire, and `Damper`, a felt or a hand.

## Listening

### Pickups

`add_pickup(site, measure, gain, channel)` records the motion of one point, either `Measure::Displacement` (the default) or `Measure::Velocity`. Pickups that share a channel are added together, and a new channel number creates a new output channel.

### Radiators and microphones

A pickup hears the object. A microphone hears the air. For that, the library needs to know how each mode of a part sends out sound, which is the job of a radiator:

| Radiator                                          | For                                        |
| ------------------------------------------------- | ------------------------------------------ |
| `acoustics::BaffledCircle`                        | A round drumhead or plate                  |
| `acoustics::BaffledRectangle`                     | A rectangular one                          |
| `fem::BaffledMesh`                                | Any flat finite-element part               |
| `membranes::HeadsRadiator`                        | A drum with two heads                      |
| `acoustics::PointSource`, `pipes::end_radiator()` | A small opening, such as the end of a pipe |
| `acoustics::StoredField`                          | A sound field that you computed beforehand |

Attach a radiator to a part with `set_radiator()`, then place one or more microphones:

```cpp
drum.set_radiator(head, std::make_shared<acoustics::BaffledCircle>(model, 0.328, Point{0, 0, 0}));

acoustics::Microphone mic;
mic.position = {0.4, 0.0, 1.2};   // in the room, in metres
mic.axis = {0.0, 0.0, -1.0};      // pointing down at the drum
mic.pattern = 0.5;                // 0 = omni, 0.5 = cardioid, 1 = figure-of-8
drum.add_microphone(mic, 0);      // into channel 0
```

A microphone hears every part that has a radiator, each after its own travel time. Directional microphones respond to the movement of the air as well as its pressure, so they pick up more bass close to a source. The output is in volts, with self-noise added and clipping at the maximum level.

### Rooms

The `audphys::room` namespace computes what a box-shaped room does to a sound. The result is an impulse response: what a microphone would record if you popped a balloon at the source. Any dry sound can then be placed in the room by convolution.

```cpp
#include "audphys/audphys.hpp"
#include <cstdio>
#include <numbers>

using namespace audphys;

int main()
{
    // A 7 x 5 x 3 m room with a fairly absorbent ceiling; surfaces: x = 0, x = lx, y = 0, y = ly, floor, ceiling.
    const room::Shoebox studio{7, 5, 3, {0.1, 0.1, 0.1, 0.1, 0.2, 0.5}};
    std::printf("reverberation time: %.2f s (Eyring), %.2f s (Sabine)\n", room::eyring_t60(studio), room::sabine_t60(studio));

    // An XY pair of cardioids: two capsules in one place, turned 45 degrees to either side of +x.
    const Point ears{4.5, 2.5, 1.5};
    const std::vector<room::Capsule> xy{{ears, {-1, 1, 0}, 0.5}, {ears, {-1, -1, 0}, 0.5}};
    const room::Response response = room::impulse_response(studio, Point{1.5, 1.5, 1.2}, xy, 48000, 1.0);
    std::printf("%zu image sources\n", response.images);

    // Put any dry sound in the room by convolution: here, a plucked string.
    Instrument guitar(48000);
    const auto s = guitar.add_part(strings::modal_model(strings::String(0.65, 3.8e-4, 69.8, 1.5e-4, {2e11, 4e7}), Air(),
                                                        2 * std::numbers::pi * 12000));
    guitar.add_pickup(guitar.at(s, {0.02}));
    guitar.pluck(guitar.at(s, {0.12}), 2e-3);
    const auto dry = guitar.render(2 * 48000);
    std::vector<std::vector<float>> wet;
    for (const auto& channel : response.channels)
    {
        const auto y = fourier::convolve({dry[0].begin(), dry[0].end()}, {channel.begin(), channel.end()});
        wet.emplace_back(y.begin(), y.end());
        for (float& v : wet.back()) v *= 3000.0f;
    }
    write_stereo_wav("string_in_room.wav", 48000, 24, wet[0], wet[1]);
    std::printf("wrote string_in_room.wav, %.1f s\n", wet[0].size() / 48000.0);
}
```

It will print:

```none
reverberation time: 0.47 s (Eyring), 0.53 s (Sabine)
25181 image sources
wrote string_in_room.wav, 3.0 s
```

A flat wall reflects sound like a mirror, so each echo is a straight line from a mirrored copy of the source. The library adds up these copies one by one, here 25,181 of them, and continues with noise that fades at the right rate once the echoes are too dense to tell apart.

Other versions of `impulse_response()` accept walls that absorb each frequency band differently (`room::Absorption`), and sources that face a direction and send out more sound one way than another (`room::Pose` and `room::Directivity`).

### Measuring and saving sound

* `signal::peak_omega()` measures a pitch from the spectrum, and `signal::crossing_omega()` by counting periods.
* `signal::note_omega(n)` returns the frequency of MIDI note `n`, and `signal::cents()` the interval between two frequencies.
* `signal::highpass()` removes motion too slow to hear, and `signal::fade()` ends a note.
* `write_mono_wav()`, `write_stereo_wav()` and `write_wav()` save 16, 24 or 32-bit `.wav` files. Samples beyond ±1 are cut off, so scale your sound first.

## audPhys Studio

### What it is

audPhys Studio is a small music program, a DAW, in which every note is computed from the physics of an instrument. Nothing is sampled. It runs [in your browser](https://mementolanangwitch.github.io/audPhysLib/) with no installation, using the library compiled to WebAssembly, or as a [desktop program](#the-desktop-program).

It is also the library's largest example. The rule that separates the two is simple: general acoustics belongs in the library, and particular instruments, with their sizes, materials and playing styles, belong in the Studio. Everything about it lives in [`apps/daw`](apps/daw/README.md).

When you open it, it shows a string quartet: the opening of Schubert's *Death and the Maiden*, bars 1 to 60, with 921 notes for two violins, viola and cello. Press Play. The first time, the notes have to be rendered; after that they are remembered and start at once. A second demo, **File > Demo: drum set**, plays sixteen bars on a full drum kit.

### The instruments

There are fourteen instruments. The Studio's **Instrument**tab lists the library parts that each one is built from.

| Instrument           | Range                        | Built from                                                                                  |
| -------------------- | ---------------------------- | ------------------------------------------------------------------------------------------- |
| Grand piano          | A1 to C7                     | Stiff steel strings, up to three per note, struck by felt hammers                           |
| Classical guitar     | E2 to B5                     | Nylon strings joined to a braced finite-element top with 86 modes                           |
| Marimba              | A2 to C7                     | Finite-element rosewood or padauk bars, arched so that the first overtone is two octaves up |
| Glockenspiel         | G5 to C8                     | Steel, aluminium or brass bars                                                              |
| Timpani              | D2 to A3                     | Heads loaded by the air on both sides and by the kettle                                     |
| Cymbal               | 22 to 8 inches               | A thin bronze shell with several hundred modes up to 14 kHz                                 |
| Bass drum, toms      | E1 to G2, C2 to G3           | Two heads joined by the air in the shell, struck by a beater that bounces by itself         |
| Snare drum           | C3 to D4                     | The same, with sixteen loose masses for the snare wires                                     |
| Hi-hat               | Five positions               | Two bronze shells whose rims push on each other where they touch                            |
| Clarinet             | D3 to C6                     | A reed on a cylindrical bore                                                                |
| Violin, viola, cello | G3 to A6, C3 to D6, C2 to D5 | Bowed strings driving a body made of measured resonances                                    |

For the cymbal and the hi-hat the keys do not choose a pitch. On the cymbal they choose the size, and on the hi-hat what the foot does.

### Playing controls and construction controls

Every instrument has two groups of controls.

**Playing** controls set where and how it is struck, plucked, bowed or blown: hammer hardness, plucking point, bow force, breath.

**Construction** controls change the object itself: string tension, top wood, bar metal, drum depth, bore radius. When you change one, the Studio does what an instrument maker would do and tunes the instrument again. A cedar guitar top is lighter and softer than a spruce one, so every string gets a new tension. A drum with a different diameter gets a new head tension. The note stays where it was, and the *character* changes.

A changed instrument can be saved under its own name as a **custom instrument** and used on any track.

### The stage and the room

The main view is a floor plan. Each player stands where you drag them and faces where you turn them, and one stereo microphone listens. You can choose between an XY pair, spaced omnis and a Blumlein pair.

The room is a box from 3 × 3 m up to 30 × 30 m, and up to 15 m high. Each of its six surfaces has a material, such as plaster, stone, glass, carpet, curtains or an audience, and each material absorbs a different share of every octave. There are presets for a rehearsal hall, a recording studio, a living room, a concert hall, a stone church, a tiled bathroom and a vocal booth.

Each track reaches the microphone through an impulse response computed by [`room::impulse_response()`](#rooms), which is worked out again whenever something moves. Instruments also have a direction. If you turn a player towards the wall, the bright part of the sound reaches the microphone by way of that wall.

### Pitch and dynamics lines

The bowed strings and the clarinet are played continuously, so a note can change while it sounds. In the piano roll, a **pitch line** bends the note, and a **dynamics line** changes the bow or the breath. Both can be drawn by hand, placed point by point, typed as exact values, or chosen from presets such as *Swell*, *Slide in* and *Fall off*. Vibrato is set by its depth, rate and delay.

These lines do not change a finished recording. They are passed to the engine, which changes the length of the string while the bow keeps driving it.

### Projects, exports and saved notes

* A **project** (`.audphys`) contains the song, the mixer, the stage, the room and any custom instruments it uses.
* **Export** saves the mix as a 48 kHz, 24-bit WAV file, one WAV file per track (*stems*), or the notes as a MIDI file.
* **Saved notes:** every rendered note is kept exactly, sample for sample, so a song is rendered only once. The quartet demo contains 531 different notes. In Chrome on a two-core computer it takes 56 seconds the first time, and 2 seconds after that. A saved note is used only if the engine and every setting are identical.
* **Instrument renders** (`.audrender`) contain every key of an instrument at every loudness step, so that you can render an instrument once and load it elsewhere. Files from the browser and the desktop program are not interchangeable, because their engines round numbers differently.

### The desktop program

The desktop version shows the same page in its own window, but runs the engine natively, on all processor cores but one. To build it on Windows, install MSYS2, open its UCRT64 terminal, and install the window library once:

```bash
pacman -Syu
pacman -S mingw-w64-ucrt-x86_64-webview mingw-w64-ucrt-x86_64-webview2-loader
```

Then build the repository [as usual](#compiling-and-compatibility) and test the result:

```bash
./build/audphys_studio.exe --self-test
```

The self-test renders the demo, saves it, opens it again and exports it, and ends with "self-test passed". `audphys_studio.exe` contains everything it needs except the WebView2 runtime, which is included in Windows 10 and 11. Instructions for Linux, and help for when CMake cannot find the window library, are in [`apps/daw/desktop/README.md`](apps/daw/desktop/README.md).

### Rebuilding the browser engine

If you change the library or an instrument, the browser version needs a new `audphys_daw.wasm`. On Ubuntu 24.04:

```bash
sudo apt install clang lld wasi-libc libc++-18-dev-wasm32 libc++abi-18-dev-wasm32 libclang-rt-18-dev-wasm32
apps/daw/build_wasm.sh
(cd apps/daw/web && python3 -m http.server)    # then open http://localhost:8000
```

Some designs, such as the guitar top and the marimba bars, are computed beforehand and stored in `tables.cpp`. If you change one of those, run `daw_generate_tables` first; it takes about 40 seconds. When a change to `apps/daw/web` is pushed to `master`, GitHub Actions publishes the page.

### Using the Studio's instruments from C++

The Studio's engine is an ordinary C++ library called `daw_engine`, and you can use its instruments without the Studio. `daw::catalogue()` lists them with all their controls, and `daw::render()` plays one note:

```cpp
#include "audphys/audphys.hpp"
#include "instruments.hpp"   // apps/daw/engine
#include <algorithm>
#include <cstdio>
#include <string>

int main()
{
    // Find the marimba, and play middle C with every control at its default.
    const auto& all = daw::catalogue();
    const auto it = std::find_if(all.begin(), all.end(), [](const auto& info) { return std::string(info.id) == "marimba"; });
    std::vector<double> controls;
    for (const auto& control : it->params) controls.push_back(control.def);

    const daw::Stereo note = daw::render(int(it - all.begin()), 60, 0.8, 0.5, controls.data());   // note, velocity, seconds held
    std::printf("%s: %zu samples in two channels\n", it->name, note.left.size());
    const double w = audphys::signal::peak_omega(note.left, daw::RATE, audphys::signal::note_omega(60), 2400, 24000);
    std::printf("%.2f cents from C4\n", audphys::signal::cents(audphys::signal::note_omega(60), w));
    audphys::write_stereo_wav("marimba_C4.wav", int(daw::RATE), 24, note.left, note.right);
}
```

It will print:

```none
Marimba: 86400 samples in two channels
0.05 cents from C4
```

To build this program, link it to `daw_engine` instead of `audphys`:

```cmake
target_link_libraries(my_program PRIVATE daw_engine)
```

## Testing the library

### Automated tests

After building, run the test program from the root folder of the repository:

```bash
./build/audphys_tests            # all 196 tests, about a minute
./build/audphys_tests bessel     # only the tests with "bessel" in their name
```

The tests compare the library with exact solutions, conservation laws and published values. They are also a good source of short usage examples: each one is a few lines long and lives in `tests/test_<module>.cpp`.

### Verification against independent references

The `verification` folder contains Python scripts that recompute the library's results in a different way, using NumPy and SciPy: Bessel functions, bar and plate frequencies, radiation, pipes, and finite elements. Another script analyses the example recordings and checks that the right frequencies are in them. The commands and the full list are in [`verification/README.md`](verification/README.md).

The most recent line-by-line review, in December 2026, added further comparisons:

| Part                                   | Compared with                             | Largest difference                       |
| -------------------------------------- | ----------------------------------------- | ---------------------------------------- |
| One time step of a mode                | A high-order series in extended precision | 5 × 10⁻¹⁵                                |
| Joints without loss, over 10 seconds   | Constant energy                           | 5 × 10⁻¹¹                                |
| Bars, all ten pairs of ends, 309 modes | A separate solution of the same equations | 2 × 10⁻⁸                                 |
| Air carried by a surface               | The closed formula for a piston           | 4 × 10⁻¹⁰                                |
| Finite-element plate, 20 cm across     | The exact disc                            | 1.0% with 8 mm elements, 0.25% with 4 mm |
| Open end of a pipe, without a flange   | Levine and Schwinger's exact result       | 2.8%                                     |

### Known problems and limitations

The same review found some problems that are **not fixed yet**. These are the ones you are most likely to meet:

* **A finite-element part does not move at its curved edge.** The mesh replaces a curve by short straight lines, so a point exactly on the rim lies just outside the mesh and counts as motionless. Until this is fixed, pass such points to `triangulate()` as extra points.
* **`strings::frequency_on_support()` can return a wrong pitch** when the support has a resonance within a few cents of the string's pitch. In the Studio, this leaves the default guitar's A♯2 about a semitone flat.
* **The upper modes of two-headed drums ring too long,** because their sound loss is computed at the wrong frequency.
* **Hard, short contacts lose some energy.** At 48 kHz, a 1 ms hammer blow keeps 88% of its energy where physics keeps it all.
* **`fem::far_field()` is correct for cymbals, but not for bells and bowls.**
* **A pipe closed at its far end** lacks the springiness of the air trapped inside it, so its response at low frequencies is wrong.

Some things are outside the model by design:

* All parts vibrate *linearly*, that is, by small amounts. The swelling crash of a cymbal struck very hard is not modelled.
* Radiation assumes an infinite wall around the part, or uses simple approximations for sound that travels round it.
* Rooms are boxes, without scattering or absorption by the air.
* A finite-element plate with a *simply supported* curved edge converges to a slightly wrong answer. Use free or clamped edges for curves.

## Example programs

Each program in the `examples` folder builds one instrument, prints what it computed, and writes a `.wav` file. Ready-made recordings are in the `samples` folder. The files are meant to be read: each starts with a note on where its numbers come from and which of them are assumptions.

| Program                                                                                            | What it shows                                                                                        |
| -------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------- |
| [`guitar_ej16.cpp`](examples/guitar_ej16.cpp)                                                      | A real set of guitar strings from the manufacturer's data; one string, then a strummed E major chord |
| [`piano_c4.cpp`](examples/piano_c4.cpp)                                                            | Middle C at three loudnesses, from measured string and hammer data                                   |
| [`glockenspiel_sonor.cpp`](examples/glockenspiel_sonor.cpp)                                        | A children's glockenspiel, modelled bar by bar, playing a tune                                       |
| [`marimba_bar.cpp`](examples/marimba_bar.cpp)                                                      | The library as a tuning tool: finding the arch that puts the overtone at four times the note         |
| [`timpani_packer.cpp`](examples/timpani_packer.cpp), [`timpani_air.cpp`](examples/timpani_air.cpp) | The same measured kettledrum without and with the air around it                                      |
| [`clarinet.cpp`](examples/clarinet.cpp)                                                            | A reed on a pipe, with a crescendo, heard inside the mouthpiece and from a metre away                |
| [`bowed_string.cpp`](examples/bowed_string.cpp)                                                    | A violin's A string under a bow                                                                      |
| [`sympathetic_strings.cpp`](examples/sympathetic_strings.cpp)                                      | Three strings on one bridge: pluck one, and only the string at the same pitch answers                |
| [`plate_disc.cpp`](examples/plate_disc.cpp)                                                        | A free steel disc struck with a hard mallet                                                          |
| [`guitar_top.cpp`](examples/guitar_top.cpp)                                                        | A braced guitar top by finite elements, tapped at the bridge                                         |
| [`spectrum_glockenspiel.cpp`](examples/spectrum_glockenspiel.cpp)                                  | The library analysing its own sound with its own Fourier transform                                   |

### Modules

| Header                     | Contents                                                                          |
| -------------------------- | --------------------------------------------------------------------------------- |
| `modal.hpp`                | `Point`, `ModalModel`, `ModalBank`: the common language of the library            |
| `instrument.hpp`           | `Instrument`, the exciters, joints, contacts, pickups and microphones             |
| `air.hpp`                  | The properties of air, also at a given temperature and pressure (`Air::at()`)     |
| `oscillators.hpp`          | A mass on a spring in every damping regime; trapped air and Helmholtz resonators  |
| `strings.hpp`              | Flexible and stiff strings, their losses, and choosing a string for a pitch       |
| `analytic.hpp`             | Textbook string solutions, kept for checking                                      |
| `bars.hpp`                 | Uniform bars by Timoshenko's theory, with any pair of end conditions              |
| `membranes.hpp`            | Drumheads, air loading, kettles, and drums with two heads                         |
| `plates.hpp`               | Thin round and rectangular plates, and how they scale with material and thickness |
| `fem.hpp`                  | Finite elements: meshes, beams, membranes, plates, curved plates, round shells    |
| `acoustics.hpp`            | Sound in air: levels, impedances, radiators, the microphone                       |
| `pipes.hpp`                | Cylindrical pipes, their impedance, and their modes as a part                     |
| `room.hpp`                 | Box-shaped rooms: impulse responses, reverberation time, directional sources      |
| `signal.hpp`               | Note frequencies, measuring pitch, high-pass filter, fades                        |
| `fourier.hpp`              | FFT of any length, real FFT, windows, convolution                                 |
| `special.hpp`              | Bessel functions J, Y, I and K, the zeros of J, and Struve's H                    |
| `linalg.hpp`, `sparse.hpp` | Dense and sparse matrices, linear equations, eigenvalues                          |
| `tools.hpp`                | Root finding and numerical integration                                            |
| `export.hpp`               | Writing `.wav` files                                                              |

### The `ModalModel` class

A set of modes. Copies are independent, except that finite-element models share their mesh.

* `ModalModel(omega, decay_rate, modal_mass, shape)`: Make a part from three lists of equal length and a function `shape(n, p)`.
* `std::size_t count()`: The number of modes.
* `double omega(n)`, `double decay_rate(n)`, `double decay_time(n)`, `double modal_mass(n)`: The properties of mode `n`.
* `double shape(n, p)`: How far point `p` moves in mode `n`.
* `void set_decay_rate(n, rate)`: Change how fast one mode fades.
* `void set_loss_factor(eta)`: Give every mode the loss factor `eta`; higher modes then fade faster, in proportion to their frequency.
* `ModalModel truncated(omega_max)`: A copy with only the modes up to `omega_max`.
* `void set_static_compliance(g)`: Supply the part's exact bend under a steady force. The library's own parts do this for you. It allows accurate joints with few modes.

### The `Instrument` class

A collection of parts that are joined, played and listened to. A point on a part is called a `Site`.

**Building:**

* `Instrument(double sample_rate)`: Create an empty instrument.
* `std::size_t add_part(ModalModel model)`: Add a part and return its number.
* `Site at(std::size_t part, const Point& p)`: Name a point on a part.
* `void connect(Site a, Site b)`: Join two points rigidly.
* `void connect(Site a, Site b, double stiffness, double damping)`: Join them with a spring and a damper.
* `std::size_t add_contact(Site a, Site b, double stiffness, double damping, double gap = 0.0)`: Let two points push on each other when they touch.
* `void set_gap(std::size_t contact, double gap)`: Move the two surfaces of a contact while playing.

**Playing:**

* `void pluck(Site s, double height)`: Hold a point at a height and let go.
* `void strike(Site s, double impulse)`: Give a point a sudden push.
* `E& add<E>(args...)`: Add an exciter of type `E`. The reference stays valid as long as the instrument exists.
* `void retune(std::size_t part, double scale)`: Multiply a part's frequencies by `scale`, relative to the model.

**Listening:**

* `std::size_t add_pickup(Site s, Measure what = Measure::Displacement, double gain = 1.0, std::size_t channel = 0)`: Record the motion of a point.
* `void set_radiator(std::size_t part, std::shared_ptr<const acoustics::Radiator> r)`: Say how a part sends out sound.
* `std::size_t add_microphone(const acoustics::Microphone& mic, std::size_t channel = 0, Air air = {})`: Place a microphone.

**Running:**

* `void step()`: Advance by one sample.
* `double output(std::size_t channel = 0)`: The current sample of a channel.
* `std::vector<std::vector<float>> render(std::size_t samples)`: Advance by many samples and return the sound, as `[channel][sample]`.
* `double energy()`: The energy in all parts and springs, in joules.
* `double time()`, `double dt()`, `double sample_rate()`: The clock.

### The exciters

All are added with `Instrument::add<Type>(site, ...)`:

* `Mallet(site, t0, impulse, contact_time)`: A smooth push of a fixed duration. Keep the contact longer than about three samples.
* `Hammer(site, mass, stiffness, exponent, speed, t0 = 0)`: A flying mass with a felt tip. `contact_force()` and `speed()` report what it is doing.
* `Bow(site, bow_speed, normal_force, mu_static = 0.8, mu_dynamic = 0.3, v0 = 0.1, t_start = 0, t_stop = 1e300)`: Stick-slip friction. Control it with `set_speed()` and `set_force()`.
* `Reed(site, mouth_pressure, closing_pressure, open_area, rho = 1.2)`: A single reed. Control it with `set_pressure()`. The static functions `open_area()` and `threshold()` help to choose its settings.
* `Rattle(site, mass, preload, stiffness = 6e5, damping = 1)`: A loose mass that lies against the part and can jump off.
* `Damper(site, resistance)`: A steady drag. Change it with `set_resistance()`.
* `Exciter(site)`: The base class for [your own](#writing-your-own-exciter).

### Functions that make a part

Each of these returns a `ModalModel` with every mode up to the angular frequency `omega_max`. The argument `eta` is a loss factor: roughly 0.01 to 0.03 for wood, and much less for metal.

| Object                                 | Function                                                                           |
| -------------------------------------- | ---------------------------------------------------------------------------------- |
| Mass on a spring                       | `oscillators::modal_model(oscillator)`                                             |
| Flexible string                        | `strings::modal_model(string, air, omega_max, left, right)`                        |
| Stiff string                           | `strings::stiff_modal_model(string, core_radius, air, omega_max)`                  |
| Uniform bar                            | `bars::modal_model(bar, left, right, omega_max, eta)`                              |
| Round or rectangular drumhead          | `membranes::modal_model(membrane, omega_max, eta)`                                 |
| Drumhead in air                        | `membranes::air_loaded_model(membrane, air, omega_max, eta, cavity_volume, faces)` |
| Drum with two heads                    | `membranes::modal_model(membranes::tuned_heads(...), eta)`                         |
| Round or rectangular plate             | `plates::modal_model(plate, omega_max, eta)`                                       |
| Pipe                                   | `pipes::input_modal_model(pipe, omega_max)`                                        |
| Finite-element beam, membrane or plate | `fem::modal_model(problem, omega_max, eta)`                                        |
| Round shell                            | `fem::modal_model(fem::round_modes(shell, omega_max), eta)`                        |

### The `room` functions

* `Shoebox{lx, ly, lz, absorption}`: A room, with the share of energy that each of its six surfaces absorbs. `uniform()` gives all six the same value.
* `double eyring_t60(room)`, `double sabine_t60(room)`: The reverberation time, in seconds.
* `Response impulse_response(room, source, capsules, rate, length, tail_from = 0.25, ...)`: The sound at each capsule. Two further versions take a `Pose` with a `Directivity`, and an `Absorption` that depends on frequency.
* `Capsule{position, axis, pattern}`: One microphone capsule. For a stereo pair, pass two.
* `Directivity piston(radius)`, `Directivity dipole()`, `Directivity::omni()`: Standard patterns for a source.

### Numerical tools

These work on their own, without any acoustics:

* `brent(f, x0, x1, tolerance, max_steps)`: Find where `f` crosses zero between `x0` and `x1`. The last argument must be a `std::size_t`.
* `gauss_legendre(f, a, b, n)`, `simpson(f, a, b, n)`: Integrate `f` from `a` to `b`.
* `fourier::fft(x)`, `fourier::ifft(X)`, `fourier::rfft(x)`: Fourier transforms of any length, scaled as in NumPy.
* `fourier::convolve(a, b)`, `fourier::window(type, n)`: Convolution and window functions.
* `special::bessel(v, x)`, `special::bessel_zeros(m, count)`: The Bessel function of any real order, and its zeros.
* `linalg::solve(A, b)`, `linalg::eigen_symmetric(A, values, vectors)`: Linear equations and eigenvalues.
* `linalg::lowest_modes(K, M, count, shift)`: The lowest modes of a large sparse system.

Note: The functions in `tools.hpp`, such as `brent()` and `gauss_legendre()`, are in the global namespace, not in `audphys`.

## About the project

### Repository layout

```none
include/audphys/   the headers: interface, equations and sources
src/               the library's code
examples/          one program per instrument
samples/           recordings made by the examples
tests/             the test program
verification/      independent checks in Python, and their reports
notes/             papers and books the library is based on
apps/daw/          audPhys Studio: engine, web page and desktop program
```

### Acknowledgements and sources

The library was written with the assistance of Claude. Its physics comes mainly from the following works; the headers name the source of each formula.

* L. E. Kinsler, A. R. Frey, A. B. Coppens and J. V. Sanders, *Fundamentals of Acoustics*.
* N. H. Fletcher and T. D. Rossing, *The Physics of Musical Instruments*.
* S. M. Han, H. Benaroya and T. Wei, "Dynamics of transversely vibrating beams using four engineering theories", *Journal of Sound and Vibration* 225 (1999).
* A. W. Leissa, *Vibration of Plates*, NASA SP-160.
* F. Silva et al., "Approximation formulae for the acoustic radiation impedance of a cylindrical pipe", *Journal of Sound and Vibration* 322 (2009).
* J. B. Allen and D. A. Berkley's image-source method for rooms (1979).

The quartet in the Studio's demo uses the [OpenScore String Quartets](https://musescore.com/openscore-string-quartets) edition, which is in the public domain (CC0).

# 
