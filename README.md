# audPhysLib

C++20 companion library to Kinsler's *Fundamentals of Acoustics*. Assisted with Claude Opus 5.5.

## Try it

[**audPhys Studio**](https://mementolanangwitch.github.io/audPhysLib/) is a small DAW built with the library and running in your browser: every
note is computed from its physics in WebAssembly. It opens on a string quartet; press Play, move the
players and the microphone, swap or rebuild the instruments, or draw pitch and dynamics lines over the notes.

It also builds as a desktop program (`audphys_studio.exe` on Windows) that runs the engine natively on every
core and saves to your data folder: see [apps/daw/desktop](apps/daw/desktop/README.md).

[![audPhys Studio: a string quartet on the stage, the piano roll showing the violin's pitch lines](apps/daw/studio.png)](https://mementolanangwitch.github.io/audPhysLib/)

## Layout

```
include/audphys/   public headers 
src/               compiled code
tests/             test runner
examples/          one program per instrument 
```

## Build and test

```
cmake -S . -B build
cmake --build build
./build/audphys_tests            
./build/audphys_tests bessel
```

```cmake
add_subdirectory(audphyslib)
target_link_libraries(my_program PRIVATE audphys)
```

```cpp
#include "audphys/audphys.hpp"  
```

Sample instrument

```cpp
using namespace audphys;
Instrument guitar(48000);
auto str    = guitar.add_part(strings::modal_model(my_string, Air(), w_max, strings::End::Free, strings::End::Fixed));
auto bridge = guitar.add_part(oscillators::modal_model(oscillators::Oscillator(0.05, 6.4e4, 3.8)));
guitar.connect(guitar.at(str, {0.0}), guitar.at(bridge, {}));   // string end on the bridge
guitar.add_pickup(guitar.at(str, {0.02}));
guitar.pluck(guitar.at(str, {0.12}), 2e-3);
auto channels = guitar.render(48000);                           // one second
```

A part of any shape comes from the finite-element module.

```cpp
using namespace audphys::fem;
Region top{ Loop::polygon(outline), { Loop::circle(0.043, {0, 0.33}) } };        // outline with a sound hole
Plate plate{ triangulate(top, 0.007), PlateMaterial::orthotropic(12e9, 0.9e9, 0.37, 0.72e9, 420, PI / 2),
             [](const Point& p) { return 0.0025; }, { Edge::Clamped, Edge::Free }, {}, {} };
auto part = guitar.add_part(modal_model(plate, 2 * PI * 1500, 0.012));
```

A new part type only has to produce a `ModalModel`. A new way of playing only has to subclass `Exciter`.

Sound reaches a listener through a `Radiator` attached to a part and a `Microphone` placed in the room:

```cpp
drum.set_radiator(head, std::make_shared<acoustics::BaffledCircle>(model, 0.32, Point{0, 0, 0}));
acoustics::Microphone mic;  mic.position = {0.4, 0.0, 1.2};  mic.pattern = 0.5;   // cardioid
drum.add_microphone(mic, 0);
```

## Modules

| Header            | Contents                                                                                                                                                                                                                                                                                                                                          |
| ----------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `modal.hpp`       | ModalModel and ModalBank (pitch glides while sounding)                                                                                                                                                                                                                                                                                            |
| `instrument.hpp`  | Instrument, Mallet, Hammer, Bow, Reed and connections, pickups, radiators and microphones                                                                                                                                                                                                                                                         |
| `acoustics.hpp`   | Sound in air: plane / spherical waves, SPL, baffled piston and pulsating sphere, modal radiation impedance, radiators. Microphone: pattern, proximity effect, diaphragm, sensitivity, self-noise, clipping,                                                                                                                                       |
| `room.hpp`        | Rectangular rooms: image-source impulse responses to microphone capsules with first-order patterns, Eyring/Sabine reverberation time, statistical late tail, walls absorbing differently in each frequency band (per surface), directional sources.                                                                                               |
| `pipes.hpp`       | Cylindrical pipes with wall losses and closed / unflanged / flanged ends: input impedance, end flow, as a part.                                                                                                                                                                                                                                   |
| `air.hpp`         | Air properties: density, viscosity, sound speed, ratio of specific heats, Prandtl number.                                                                                                                                                                                                                                                         |
| `oscillators.hpp` | Mass-spring-damper, all damping regimes, driven response, Helmholtz resonator.                                                                                                                                                                                                                                                                    |
| `strings.hpp`     | Flexible strings with fixed or free ends, air / internal / support losses, stiff (piano) strings with inharmonicity.                                                                                                                                                                                                                              |
| `bars.hpp`        | Timoshenko beams, all end conditions, static compliance; as a part                                                                                                                                                                                                                                                                                |
| `membranes.hpp`   | Circular membranes and air-loading.                                                                                                                                                                                                                                                                                                               |
| `plates.hpp`      | Thin plates: circular and simply supported rectangular.                                                                                                                                                                                                                                                                                           |
| `fem.hpp`         | Finite elements: meshing of any outline with holes; beams with varying cross-section (Timoshenko); membranes (quadratic triangles); thin plates with varying thickness, isotropic or orthotropic at any grain angle (Morley triangles), flat or curved into thin shells (cymbals, bells, bowls); round shells from their profile alone, to high frequencies; free / fixed / clamped edges, point supports, springs, masses; static compliance; radiation from the mesh |
| `sparse.hpp`      | Sparse symmetric matrices, skyline L D L^T with reverse Cuthill-McKee ordering, eigenvalue counting, shift-invert Lanczos for the lowest modes                                                                                                                                                                                                    |
| `special.hpp`     | Bessel J, Y, I, K and their zeros, Struve H                                                                                                                                                                                                                                                                                                       |
| `fourier.hpp`     | DFT, FFT of any length, real FFT, windows, convolution                                                                                                                                                                                                                                                                                            |
| `linalg.hpp`      | dense matrices, LU solve, Cholesky, symmetric and generalized eigenproblems                                                                                                                                                                                                                                                                       |
| `export.hpp`      | WAV writing, mono / stereo / multichannel                                                                                                                                                                                                                                                                                                         |
| `tools.hpp`       | Brent root finding, bracketing, Simpson and Gauss-Legendre integration                                                                                                                                                                                                                                                                            |

## Example application: audPhys Studio

`apps/daw/` is a small DAW whose ten instruments (piano, classical guitar, marimba, glockenspiel,
timpani, cymbal, clarinet, violin, viola, cello) are designed from the library and compiled to WebAssembly: notes are computed
in the browser. Its stage view places the players and a stereo microphone in a room; each track reaches
the microphone through the room's computed impulse response. A track's instrument can be swapped, and each
instrument rebuilt (materials and sizes) while staying in tune. The demo is a string quartet; bowed and blown
notes follow pitch and dynamics lines drawn over them. See apps/daw/README.md.

# 
