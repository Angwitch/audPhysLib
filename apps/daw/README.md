# audPhys Studio (Step 8: example instruments)

A small DAW whose instruments are physical models built with audPhysLib. The library is compiled to
WebAssembly and renders every note in the browser, on worker threads; Web Audio mixes and plays them.

```
engine/instruments.hpp/.cpp   the seven instrument designs (application code: which parts, how joined,
                              how played, how heard), render() and modes()
engine/generate_tables.cpp    native design program: marimba bar tuning, timpani tensions and microphone
                              fields, the guitar top's finite-element modes -> tables.cpp
engine/tables.cpp             its output (generated; rebuild with the command below)
engine/render_check.cpp       native check: renders low/mid/high notes of each instrument, measures pitch
engine/wasm_api.cpp           the C interface the browser calls
build_wasm.sh                 builds web/audphys_daw.wasm (clang wasm32 + WASI sysroot)
web/                          the app: index.html, daw.css, daw.js, engine.worker.js, audphys_daw.wasm
```

## The stage

The main view is a floor plan: players stand where you drag them, and one stereo microphone (an XY pair of
cardioids, spaced omnis, or Blumlein figure-of-8s) stands and points where you put it. Clicking a player
opens its callout: DAW tooling on top (name, mute, solo, volume, level, distance and arrival time at the
microphone, its clips) and the instrument's own modifications below (its physical parameters). Clicking
the microphone opens its settings and the room's (size, wall absorption, reverberation time).

Each track's rendered sound is treated as what its instrument sends out, measured at 1 m. The room carries
it to each capsule: `room::impulse_response` (direct sound, every wall reflection up to 0.1 s as a mirror
image source, then a reverberant tail at Eyring's decay rate), applied by a Web Audio convolver per track,
recomputed whenever something moves. "Hear the room" off returns to the dry, panned mix.

Players also face a direction (drag the small handle on each, or "Face the mic" in its callout), and each
instrument sends its sound out in its own pattern (`daw::radiation`, built from `room::piston` and
`room::dipole`, power-normalized so the track level is the instrument's sound power):

| Instrument | Radiating part, as modelled | Pattern |
|---|---|---|
| Piano | soundboard under an open lid, 45 cm, tilted 15° up | omni in the bass, broad forward lobe above ~400 Hz |
| Guitar | top plate, 17 cm, facing forward | omni in the bass, forward above ~1 kHz |
| Marimba, glockenspiel | bare bars moving up and down | dipole: loud above and below, silent edge-on (no resonators modelled) |
| Timpani | head facing the ceiling, 36 cm | higher partials go up rather than sideways |
| Clarinet | open end of the 7.5 mm bore, pointing down and forward | nearly omni (no bell) |
| Violin | top plate, 9 cm, facing up and forward | omni low down, up and forward above ~2 kHz |

Patterns act in four bands (below 500 Hz, 500 Hz-2 kHz, 2-8 kHz, above), joined by complementary
linear-phase filters. Each reflection leaves the mirror image of the player, so turning a player toward a
wall sends its bright sound to the microphone by way of that wall. The floor plan draws each pattern at
4 kHz (solid) and, for the selected player, 250 Hz (dashed), as seen at the microphone's height.

## The instruments

| Instrument | Built from | Tuned by |
|---|---|---|
| Grand piano, A1-C7 | 2-3 stiff strings per note (wound bass), Chaigne-Askenfelt felt hammers; bridge force | tension and length scaling; flexible frequency set 1/sqrt(1+B) low so the stiff string lands on the note |
| Classical guitar, E2-B5 | nylon strings, free at the saddle, rigidly joined to a braced spruce top (FEM, 86 modes); two microphones | open strings tuned against the top's pull (by measurement, as a player tunes) |
| Marimba, A2-C7 | rosewood Timoshenko FEM bars with a parabolic undercut, on cords at the nodes | root searches on length and arch depth: f1 = note, f2 = 4 f1 (top four bars cannot reach 4x) |
| Glockenspiel, G5-C8 | steel bars, exact free-free Timoshenko modes | root search on length |
| Timpani, D2-A3 | air-loaded heads (both faces) with a kettle air spring; overhead microphones | root search on tension: the (1,1) mode is the note |
| Clarinet, D3-C6 | quasi-static reed on a cylindrical bore (impedance peaks as modes); microphone at 1 m | bore length per note, then two secant steps on the frequency actually played |
| Violin, G3-A6 | bowed strings (stick-slip friction) driving a body of measured-mobility resonances | string choice and fingered length |

`render_check` output (pitch found in the rendered sound, per instrument) is in
`verification/report_step8.txt`: within 0.2 cents for piano, marimba, glockenspiel, timpani and clarinet,
1.5 cents for violin, and 0 to 4 cents for fretted guitar notes (the top's coupling; open strings exact).

## Build

```
cmake -S . -B build && cmake --build build            # native tools, from the repository root
(cd apps/daw/engine && ../../../build/daw_generate_tables > tables.cpp)   # about 40 s
./build/daw_render_check                              # writes daw_<instrument>.wav demo WAVs
apps/daw/build_wasm.sh                                # needs Ubuntu packages wasi-libc, libc++-18-dev-wasm32,
                                                      # libc++abi-18-dev-wasm32, libclang-rt-18-dev-wasm32
(cd apps/daw/web && python3 -m http.server)           # then open http://localhost:8000
```

In WebAssembly, C++ exceptions stop the call (no unwinding); the worker reloads the module and reports
the note it could not render.
