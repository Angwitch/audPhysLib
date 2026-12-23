# audPhys Studio (example application)

A small DAW whose instruments are physical models built with audPhysLib. The song it opens with is the opening of
Schubert's String Quartet No. 14 in D minor, "Death and the Maiden" (see "The demo" below). The library
is compiled to WebAssembly and renders every note in the browser, on worker threads; Web Audio mixes and plays them.

```
engine/instruments.hpp/.cpp   the fourteen instrument designs (application code: which parts, how joined,
                              how played, how heard), their playing and construction controls, render()
engine/generate_tables.cpp    native design program: marimba bar tuning, timpani tensions and microphone
                              fields, the guitar top's finite-element modes -> tables.cpp
engine/tables.cpp             its output (generated; rebuild with the command below)
engine/render_check.cpp       native check: renders low/mid/high notes of each instrument, measures pitch;
                              `builds` renders every construction control at its limits, `guitar-frets`
                              every guitar note
engine/studio.hpp/.cpp        room responses and radiation patterns for the stage (shared by browser and desktop)
engine/wasm_api.cpp           the C interface the browser calls
desktop/                      the desktop program: the same page in a native window, the engine native
                              (see desktop/README.md)
engine/wasm/mutex             stand-in locks for the browser build, which has one thread per engine
build_wasm.sh                 builds web/audphys_daw.wasm (clang wasm32 + WASI sysroot)
web/                          the app: index.html, daw.css, daw.js, engine.worker.js, audphys_daw.wasm
```

## The demo

Schubert's String Quartet No. 14 in D minor, D. 810 ("Death and the Maiden", 1824), first movement
(Allegro), bars 1-60 at 126 beats a minute: about two minutes, 921 notes for two violins, viola and cello.
It runs from the fortissimo call and the pianissimo chorale to its held chord, through the first theme and
the fortissimo return of the call, to the quiet transition before the second theme (F major, bar 61).

The notes come from the OpenScore String Quartets edition (CC0; musescore.com/openscore-string-quartets,
mirrored at github.com/MALerLab/open-score-string-quartets). `tools/d810_excerpt.py` converts its MusicXML
into `web/score_d810.js` (needs music21): tied notes joined, double stops as single notes, dynamics as
velocities (pp 0.06 to ff 0.9), fz as an accent, crescendos and diminuendos as ramps (with dynamics lines
on the long notes inside them), staccato as half length, the fermata in bar 14 as one extra bar. The studio
adds vibrato to notes held longer than about half a second. Other bars, or another tempo:

```
python3 tools/d810_excerpt.py <path>/sq7397765.musicxml 60 126 web/score_d810.js   # last bar, tempo
```

The loudness range is narrower than a real quartet's: about 10 dB from pianissimo to fortissimo, where
players span 20 dB or more. The bowed strings get louder only by bowing faster; players also move the bow
toward the bridge to play louder, which the model does not do yet.

## What runs on the library

Every sample of every instrument comes from audPhysLib: the page only plays the results. The Instrument tab lists the
library parts each design uses ("audPhysLib parts"), linked to their headers. The rule: general rules and solutions
of acoustics belong in the library; the instruments, which are particular choices, live here. So
`engine/instruments.cpp` holds sizes, materials, how a thing is struck, damped and heard, and how the parts are put
together. The page (`web/daw.js`) still has two pieces of acoustics of its own: the materials' absorption coefficients,
and Eyring's formula for the reverberation chart, which redraws while a wall is dragged.

## The drum set demo

File > **Demo: drum set**: sixteen bars at 104 beats a minute written for it, one track per piece (bass drum,
snare, hi-hat, rack toms, floor tom, ride, crash), standing as a right-handed drummer has them, seen from the
front, in the recording studio. The parts are the text grids of `DRUM_PARTS` in `web/daw.js`: a line is a bar, a
character a sixteenth.

The hi-hat is opened and closed in two places. In the piano roll, select a stroke and press **Closed** or **Open**
(an opened stroke lasts until the next one, when the foot closes it; the rows are the other positions: loose,
pedal, half open). In the Instrument tab the **Foot** switch holds the whole track closed, or open and ringing, or
leaves it to the notes ("By key"); the five pads below it, or the keys A S D F G, play each position.

## Desktop version

`desktop/` builds `audphys_studio` (`audphys_studio.exe` on Windows): the studio in its own window, rendering
on every core but one with the engine compiled natively, saving its working copy to your data folder
instead of the browser's storage, and saving projects and exports through the system's file dialogs.
Build steps: desktop/README.md.

## Saved notes

Every rendered note is kept, sample for sample, so a song renders once and opens at once afterwards: in the
browser's IndexedDB (up to 1 GB), or in files under `%LOCALAPPDATA%\audPhys Studio\renders` (up to 2 GB; Linux:
`~/.cache/audphys-studio/renders`). Nothing is approximated or compressed. A saved note is played only if the
engine build (a hash of the `.wasm` file, or of the engine's sources, compiler and options) and everything that shapes the note are exactly the
same; anything else is rendered. A rebuilt engine deletes the old build's notes, and past the limit the notes
unused for longest go first. The quartet demo is 531 different notes, 356 MB: 56 s to render on two cores, 2 s to
read back. Deleting the folder, or the site's data in the browser, is always safe.

## Instrument renders

**Export render…** (under the selected instrument in the Inspector, in the Instrument tab, and in the File menu)
renders every key of an instrument, at every loudness step, with its present settings, into one `.audrender`
file. **Import renders…** (under the instrument list, and in the File menu) loads any number of them at once; the
files are read a note at a time, so they may be larger than the memory. An imported note is played only where the
engine build, the settings, the key, the loudness, the length and the lines are all the same; every other note is
rendered. Files from the browser and the desktop program are not interchangeable: their engines round differently.

A full marimba is about 0.8 GB. Piano, guitar, hi-hat, clarinet and the strings also depend on how long a note is
held, so the lengths are chosen (in beats at the song's tempo). Notes with pitch or dynamics lines, vibrato
included, are in the file only if the song plays them when it is exported.

## Projects and export

The File menu (top left, beside the project's name; a dot after the name means unsaved changes):

- **New project**, **Open…**, the two demos, **Save**, **Save as…** (Ctrl+N, Ctrl+O, Ctrl+S,
  Ctrl+Shift+S). A project file (`.audphys`) is JSON: the song (tracks, clips, notes and their lines,
  mixer, stage and room) and the custom instruments it uses, so it opens on another computer with
  them. Opening one adds its custom instruments to your list.
- **Recent**: the last projects you saved or opened. The desktop program keeps their paths; a browser
  cannot reopen a path, so it keeps a copy of each of the last six instead.
- **Export**: the **mix** as a WAV file (Ctrl+E; 48 kHz, 24-bit stereo, exactly what you hear: mute and
  solo, volumes, pan or the room, the master compressor); **stems**, one WAV per track (each alone
  through its room position, before the master compressor, all the same length so they line up from
  the start in any editor); and the **notes** as a MIDI file (one track per instrument with a General
  MIDI sound standing in for it; pitch lines become pitch bend with a range of ±12 semitones, dynamics
  lines become expression, CC 11; MIDI bends a whole channel, so overlapping notes on one track share
  a bend).

Export renders faster than real time: any notes not yet rendered are rendered first, then the song is
played through the same audio graph as playback in an `OfflineAudioContext`. The desktop program saves
through the system's file dialogs; Chrome and Edge use their file pickers (stems: pick a folder); other
browsers download the files and open projects with an upload button. The working copy of the song is
also kept between visits (browser storage, or the desktop program's data folder), as before.

## The stage

The main view is a floor plan: players stand where you drag them, and one stereo microphone (an XY pair of
cardioids, spaced omnis, or Blumlein figure-of-8s) stands and points where you put it. Clicking a player
opens its callout: DAW tooling on top (name, mute, solo, volume, level, distance and arrival time at the
microphone, its clips, which instrument it is) and the instrument's own modifications below. Clicking the
microphone opens its settings.

## The room

The room is a box, from a 3 × 3 m booth to a 30 × 30 m hall, up to 15 m high. **Room** (above the plan,
or the link under it) opens its panel:

- **Presets**: rehearsal hall (the default), recording studio, living room, concert hall, stone church,
  tiled bathroom, vocal booth. Choosing one keeps the microphone in the same place relative to the room
  and the players in the same places around it.
- **Size**: width, depth and height sliders; or drag a wall on the plan (half-metre steps), or a corner to
  move two walls at once. Players and the microphone stay where they are unless a wall pushes them.
- **Surfaces**: each of the six (four walls, floor, ceiling) is made of a material: plaster, concrete,
  brick or stone, ceramic tiles, plasterboard, wood panelling, wooden floor, glass, carpet, heavy
  curtains, empty seats or pews, an audience, acoustic ceiling tiles, acoustic panels. Each absorbs a
  different share of the sound at each octave from 125 Hz to 4 kHz (typical published coefficients):
  carpet and curtains take the treble, thin panels and windows the bass, tiles and stone almost
  nothing. Click a wall on the plan to pick its material; walls are drawn in their material's colour.
- **Reverberation by pitch**: how long the room rings at each octave (Eyring's formula), and the volume.

Projects saved before materials existed open with their one absorption on all six surfaces ("Flat,
28% absorbed"), so they sound as they did.

## Choosing, changing and removing instruments

The list on the left: click an instrument to select it (the panel below it then offers "+ New track" and
"Use on" the selected track), double-click to add a track, or drag it onto the stage: onto the floor it
joins there, onto a player (or a track header in the arrangement) it replaces that player's instrument.
The instrument menu in a player's callout and in the Instrument tab does the same. A swapped track keeps
its place, facing, clips and mix; notes outside the new instrument's range move by octaves into it.

A track is removed with the × on its header, "Remove" in its callout, or Delete on the stage; Ctrl+Z
puts the last one back.

**Custom instruments** are named variants of a built-in one: "+ Custom instrument" under the list (a name
and the instrument it is built on), or "Save as custom…" in the Instrument tab from any track. They are
listed under Custom, used like the others, and kept in the browser (localStorage). "Save to <name>" in
the Instrument tab stores a track's changed settings back into its custom instrument (and the other
tracks using it); × in the list removes one (the tracks keep their sound).

## Playing lines (bowed strings and clarinet)

For instruments that are played continuously, the piano roll has three modes: Notes, Pitch line and
Dynamics line. The pitch line bends the note (cents, up to an octave either way); the dynamics line is bow
speed and force together for the strings, breath pressure for the clarinet. Both are edited the same way,
in the lane below the notes (a pitch line can also be drawn over the note itself, one row = a semitone):

- **Presets** set the line of the selected note or the whole clip (click, or keys 1-9). Some stretch with
  the note (Swell, Bend up); others keep their speed, counted from the note's start (Slide in, Scoop) or
  its end (Fall off). "Save as preset…" keeps the selected note's shape and asks which of these it is;
  saving under an existing name updates that preset (↺ resets a built-in). Presets are kept with the
  custom instruments, not in the project file.
- **Tools**, each with its own cursor: **Select** (the arrow, the default) picks notes and points and drags
  points (Shift: ten times finer); **Point** places a point where you click in the lane; **Draw** draws
  freehand, reduced to the points that keep the line within about a pixel and a half. Esc returns to Select.
- **Exact values**: a selected point's time (ms or beats) and value can be typed; the arrow keys nudge it by
  1 ms and 1 cent or 1% (Shift: a tenth); Delete or "Remove point" removes it. With Select, a double-click
  adds or removes a point too.
- **Lowest / Highest** (Quietest / Loudest) stretch the line between two values, keeping its shape.
- **Straight / Smooth**: how the points are joined, for each line of each note. Smooth is a monotone cubic
  (PCHIP): it passes through every point, never leaves the range between two neighbours, and eases into the
  flat part where a line starts or ends inside the note. The page cuts it into straight steps of at most
  2 ms for the engine. The straight line stays visible, dotted, on the selected note.
- **Vibrato** is kept as numbers on top of the pitch line: depth, rate, when it starts and how long it takes
  to grow. Songs saved with vibrato drawn into the line are converted when they open.
- **Zoom**: the wheel over the lane zooms its values, Ctrl+wheel zooms time (down to 1/256 beat across),
  Fit shows the selected note. Ctrl+Z undoes changes to the lines.

Values are double precision and are passed to the engine unrounded, with as many points as a line needs. The
engine reads dynamics at every sample and pitch every 32 samples (0.67 ms at 48 kHz): the string's or
bore's modes are rescaled (`ModalBank::set_frequency_scale` through `Instrument::retune`), so a slide is a
real change of stopped length while the bow keeps driving the string.

## Modifying instruments

Every instrument has two groups of controls. **Playing**: where and how it is struck, plucked, bowed or
blown. **Construction**: what it is made of and its sizes. A change of construction is retuned, as an
instrument maker would, so every note still sounds at its pitch:

| Instrument | Construction controls | How it stays in tune |
|---|---|---|
| Piano | string length (0.6-1.4x: upright to long grand), string tension, strings per note, hammer weight | wire weight solved per note, stiffness correction iterated to convergence |
| Guitar | string tension, scale length, top wood (spruce / cedar), top thickness | the top's modes are scaled (f ~ h sqrt(E/rho), mass ~ rho h, compliance ~ 1/(E h^3)); each note's tension is solved against the top's computed pull, then plucked once, measured and corrected |
| Marimba | bar wood (rosewood / padauk), bar width | a bar of another wood is the rosewood bar scaled by sqrt((E/rho)/(E/rho)_rosewood), which keeps f1 and f2 = 4 f1 exactly; width does not change bending frequencies |
| Glockenspiel | bar metal (steel / aluminium / brass), thickness, width | root search on length, per note and build |
| Timpani | drum size, kettle volume, head weight | the drum is designed in the browser: tension root search over the air-loaded modes, then each mode's sound at the microphones (a few seconds per note, the first time) |
| Cymbal | alloy (two bronzes, brass), edge thickness, bow height, hammering | nothing to tune: the key chooses the size, 22 to 8 inches |
| Bass drum | diameter, depth, front head tension | the head's tension is solved for the note: the lowest mode of the two heads joined by the air inside |
| Snare | diameter, depth, bottom head tension | the same, with the wires off (their weight lowers it by about a semitone) |
| Toms | drum size, depth, bottom head tension | the same; lower keys are bigger drums |
| Hi-hat | alloy, diameter, edge thickness | nothing to tune: the key is what the foot does |
| Clarinet | bore radius, reed strength | bore length solved, then two secant steps on the frequency actually played |
| Violin, viola, cello | string tension, string length, body size | string mass chosen for the open pitch, then each note is bowed once, measured and corrected (a player's intonation: a bowed string sounds a little flat, most on low strings); body size moves every body resonance by 1/size |

`verification/report_builds.txt` has the check: every control at both ends of its range (and every choice),
pitch measured at four notes per instrument.

Each track's rendered sound is treated as what its instrument sends out, measured at 1 m. The room carries
it to each capsule: `room::impulse_response` (direct sound, every wall reflection up to 0.1 s as a mirror
image source, then a reverberant tail at Eyring's decay rate), applied by a Web Audio convolver per track,
recomputed whenever something moves. The response is built in seven frequency bands (edges 250 Hz to
8 kHz, merged with the instrument's own pattern bands), each with the surfaces' absorption for that band
(the mean of the octaves at its ends), so a carpeted room's tail is darker than a tiled one's. It runs
until the longest-ringing band has died away by 60 dB, at most 6 s. "Hear the room" off returns to the
dry, panned mix.

Players also face a direction (drag the small handle on each, or "Face the mic" in its callout), and each
instrument sends its sound out in its own pattern (`daw::radiation`, built from `room::piston` and
`room::dipole`, power-normalized so the track level is the instrument's sound power):

| Instrument | Radiating part, as modelled | Pattern |
|---|---|---|
| Piano | soundboard under an open lid, 45 cm, tilted 15° up | omni in the bass, broad forward lobe above ~400 Hz |
| Guitar | top plate, 17 cm, facing forward | omni in the bass, forward above ~1 kHz |
| Marimba, glockenspiel | bare bars moving up and down | dipole: loud above and below, silent edge-on (no resonators modelled) |
| Timpani | head facing the ceiling, 36 cm | higher partials go up rather than sideways |
| Cymbal | a thin plate open on both faces, its top tilted 25° toward the listener | dipole: loud above and below, quiet edge-on |
| Bass drum | front head, 28 cm, facing forward | omni in the bass, the click forward |
| Snare, toms | top head, 18 and 16 cm, tilted | omni low down, the attack mostly upward |
| Hi-hat | two thin plates lying flat | dipole: loud above and below, quiet edge-on |
| Clarinet | open end of the 7.5 mm bore, pointing down and forward | nearly omni (no bell) |
| Violin | top plate, 9 cm, facing up and forward | omni low down, up and forward above ~2 kHz |

The cymbal is linear: it rings and shimmers like a light or medium stroke. The swelling crash of a hard one,
where big vibrations pass energy to higher modes, is not modelled. Its losses and hammering are chosen by
judgement, not measured. In a MIDI export it goes to the percussion channel (ride 51, crash 49, splash 55, by size), as do the drums and the hi-hat (36, 38, 41-50, 42-46).

The drums leave out the shell's own vibration, sideways modes of the air inside, and any hole in the front head;
a very tight bottom head is held where its waves stay slower than sound. The bass drum's muffling is a lossy
pillow touching the heads from 0.7 to 0.95 of the radius, so it damps each mode by its motion there, and more the higher its pitch: the lowest
hardly moves near the rim and keeps ringing, the overtones die in a few hundredths of a second. The bass drum has a **Preset** menu (Clean boom, the default, and seven others); a preset
sets every control and moves the track's notes to the key it was made for, since the key is the tuning. Drop time slows
the fall of the pitch beyond what a real head does. Its microphones are
close to the heads (the other drums' are at 1 m), where the lowest note is not cancelled by the other head. Muffling, stick and beater stiffness,
the snare wires (sixteen small masses) and the hi-hat's rim contacts and felts are chosen by judgement.

Patterns act in four bands (below 500 Hz, 500 Hz-2 kHz, 2-8 kHz, above), joined by complementary
linear-phase filters. Each reflection leaves the mirror image of the player, so turning a player toward a
wall sends its bright sound to the microphone by way of that wall. The floor plan draws each pattern at
4 kHz (solid) and, for the selected player, 250 Hz (dashed), as seen at the microphone's height.

## The instruments

| Instrument | Built from | Tuned by |
|---|---|---|
| Grand piano, A1-C7 | 2-3 stiff strings per note (wound bass), Chaigne-Askenfelt felt hammers; bridge force | tension and length scaling; flexible frequency set 1/sqrt(1+B) low so the stiff string lands on the note |
| Classical guitar, E2-B5 | nylon strings, free at the saddle, rigidly joined to a braced spruce top (FEM, 86 modes); two microphones | every note's tension solved against the top's computed pull, then corrected by one plucked measurement |
| Marimba, A2-C7 | rosewood Timoshenko FEM bars with a parabolic undercut, on cords at the nodes | root searches on length and arch depth: f1 = note, f2 = 4 f1 (top four bars cannot reach 4x) |
| Glockenspiel, G5-C8 | metal bars, exact free-free Timoshenko modes | root search on length |
| Timpani, D2-A3 | air-loaded heads (both faces) with a kettle air spring; overhead microphones | root search on tension: the (1,1) mode is the note |
| Cymbal, 22 to 8 in (keys C3-F4) | a bronze shell with a bow and a bell (`fem::round_modes`, several hundred modes to 14 kHz), hammering as a mixing of neighbouring modes; two microphones | unpitched: one shell, solved once, scaled to each key's size |
| Bass drum, E1-G2; toms, C2-G3 | two air-loaded heads joined by the air in the shell (`membranes::TwoHeads`); a beater or stick that bounces by itself (`Hammer`); pitch falls as the head's stretching does (`Instrument::retune`); a microphone on each side | scaling the tension until the lowest mode is the note |
| Snare, C3-D4 | the same with a 3 mil bottom head and wires that lose contact and slap back (`Rattle`) | as above, wires off |
| Hi-hat, keys F#2-A#2: closed, loose, pedal, half open, open | two of the cymbal's shells, pushing on each other at the rims wherever they touch (`Instrument::add_contact`); the foot closes an open one when the note ends | unpitched |
| Clarinet, D3-C6 | quasi-static reed on a cylindrical bore (impedance peaks as modes); microphone at 1 m | bore length per note, then two secant steps on the frequency actually played |
| Violin, G3-A6 | bowed strings (stick-slip friction) driving a body of measured-mobility resonances | string choice and fingered length, then measured intonation |
| Viola, C3-D6 | the violin's physics on a 380 mm length, strings C G D A, a body 17% larger | as the violin |
| Cello, C2-D5 | 690 mm strings C G D A, the body's resonances 2.6 times lower, twice the bow force (heavy strings) | as the violin |

`render_check` output (pitch found in the rendered sound, per instrument) is in
`verification/report_builds.txt` (the earlier `report_step8.txt` is the Step 8 record): within 0.2 cents
for piano, marimba, glockenspiel, timpani and clarinet, 1.5 cents for violin and viola, 2.5 cents for the
cello's lowest notes, and 0.7 cents for every note of the guitar; slides on the pitch line land within
0.7 cents. Hard strokes on the bass drum and toms start sharp and settle on
the note. (Step 8's guitar tuned only the open strings, which left some fretted notes, B2 on the A
string worst, up to 60 cents sharp; each note is now tuned on its own.)

## Build

```
cmake -S . -B build && cmake --build build            # native tools, from the repository root
(cd apps/daw/engine && ../../../build/daw_generate_tables > tables.cpp)   # about 40 s
./build/daw_render_check                              # writes daw_<instrument>.wav demo WAVs
apps/daw/build_wasm.sh                                # needs Ubuntu packages wasi-libc, libc++-18-dev-wasm32,
                                                      # libc++abi-18-dev-wasm32, libclang-rt-18-dev-wasm32
(cd apps/daw/web && python3 -m http.server)           # then open http://localhost:8000
```

In WebAssembly, C++ exceptions stop the call (no unwinding); the worker reloads the module before it takes
the next message, and reports the note it could not render.
