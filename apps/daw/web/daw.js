// audPhys Studio: a small DAW whose instruments are physical models from audPhysLib, rendered note by
// note in WebAssembly workers and mixed with Web Audio.
{
'use strict';
const $ = (s) => document.querySelector(s);
const el = (tag, cls, text) => { const e = document.createElement(tag); if (cls) e.className = cls; if (text != null) e.textContent = text; return e; };
const clamp = (x, a, b) => Math.min(b, Math.max(a, x));
const NAMES = ['C', 'C#', 'D', 'D#', 'E', 'F', 'F#', 'G', 'G#', 'A', 'A#', 'B'];
const noteName = (p) => NAMES[p % 12] + (Math.floor(p / 12) - 1);
const isBlack = (p) => [1, 3, 6, 8, 10].includes(p % 12);
const COLOR = { piano: '#5b8de0', guitar: '#d39a45', marimba: '#c9654a', glock: '#e3cf55', timpani: '#9a6ed6', clarinet: '#45b8a0', violin: '#d75c8f', viola: '#f08fbf', cello: '#9b4a7a', cymbal: '#b9c2cc', kick: '#c0503c', snare: '#e09a72', tom: '#7f8fd0', hihat: '#d6c890' };
// Struck or plucked instruments whose sound still depends on when the note ends (dampers; the hi-hat's foot)
const STOPS = ['piano', 'guitar', 'hihat'];
const BPB = 4;  // beats per bar
const SONG_KEY = 'audphys-studio-song-v2';  // v2: the string quartet demo (older saved songs are left alone)
// Where the song and custom instruments are kept: the browser's storage, or, in the desktop program, files
// in the user's data folder (read once at start, written in the background)
const store = {
  native: typeof window.audphysStoreSave === 'function',
  files: {},
  async load() { if (this.native) { try { this.files = (await window.audphysStoreLoad()) || {}; } catch (e) { this.files = {}; } } },
  get(k) {
    if (this.native) return this.files[k] ?? null;
    try { return localStorage.getItem(k); } catch (e) { return null; }
  },
  set(k, v) {
    if (this.native) { this.files[k] = v; window.audphysStoreSave(k, v).catch(() => status('Could not save to the data folder.')); return; }
    try { localStorage.setItem(k, v); } catch (e) { /* private mode */ }
  },
  remove(k) {
    if (this.native) { delete this.files[k]; window.audphysStoreSave(k, null).catch(() => {}); return; }
    try { localStorage.removeItem(k); } catch (e) { /* ignore */ }
  },
};
let uid = 1;

// ================================================================================================
// Demo song: the opening of Schubert's String Quartet No. 14 in D minor, D. 810 ("Death and the Maiden",
// 1824), first movement, bars 1-60: about two minutes. The notes and markings come from score_d810.js
// (made by tools/d810_excerpt.py from the OpenScore String Quartets edition, CC0); the longer notes get
// vibrato here, and the bowed strings follow it as they play.
// ================================================================================================
const N = (p, s, d, v = 0.7) => ({ p, s, d, v });
const DEMO_NAME = 'Death and the Maiden (demo)';
// Vibrato at time t [s] of a note, in cents
const vibratoAt = (v, t) => (t <= v.delay ? 0 : v.depth * (v.fade > 0 ? Math.min(1, (t - v.delay) / v.fade) : 1) * Math.sin(2 * Math.PI * v.rate * (t - v.delay)));
// Songs saved before vibrato was kept as numbers have it sampled into the pitch line: read the numbers back
// where every sample agrees with them (any other line is left as it is)
function modernLines(s) {
  const spb = 60 / s.tempo;
  for (const t of s.tracks) for (const c of t.clips) for (const n of c.notes) {
    const p = n.x && n.x.p; if (!p || n.x.v || p.length < 10) continue;
    const delay = Math.min(0.35, 0.3 * n.d * spb), unit = { depth: 1, rate: 5.4, delay, fade: 0.35 };
    const wave = p.filter(([b]) => b * spb > delay + 1e-6), head = p.filter(([b]) => b * spb <= delay + 1e-6);
    let top = [0, 0];
    for (const [b, v] of wave) { const u = vibratoAt(unit, b * spb); if (Math.abs(u) > Math.abs(top[0])) top = [u, v]; }
    const depth = Math.round(top[1] / top[0]);
    if (wave.length < 8 || !(depth > 0) || wave.some(([b, v]) => Math.abs(vibratoAt({ ...unit, depth }, b * spb) - v) > 0.11)) continue;
    n.x.v = { ...unit, depth, delay: +delay.toFixed(9) };
    if (head.some((q) => q[1])) n.x.p = head; else delete n.x.p;
  }
  return s;
}

// The quartet from score_d810.js: one track per player, one clip per section, vibrato on notes held long
// enough to carry it (wider on the first violin), and the score's crescendos and diminuendos as dynamics
// lines on the long notes inside them
function demoSong() {
  const S = window.SCORE_D810;
  const stage = defaultStage();
  const seats = [{ x: 3.7, y: 4.9 }, { x: 4.9, y: 3.5 }, { x: 7.1, y: 3.5 }, { x: 8.3, y: 4.9 }];
  const mix = [[-5, -0.45, 14], [-7, -0.15, 11], [-6, 0.15, 11], [-6, 0.45, 9]];  // volume, pan, vibrato depth
  if (!S) {  // the score file did not load: an empty quartet
    const tracks = ['Violin I', 'Violin II', 'Viola', 'Cello'].map((name, i) => ({ id: uid++, name, inst: ['violin', 'violin', 'viola', 'cello'][i], vol: mix[i][0], pan: mix[i][1], mute: false, solo: false, params: null, pos: seats[i], clips: [{ id: uid++, bar: 0, len: 4, name: 'Clip', notes: [] }] }));
    tracks.forEach((t) => { t.facing = faceMic(stage, t.pos); });
    return { tempo: 120, bars: 8, loop: [0, 4], stage, tracks };
  }
  const spb = 60 / S.tempo;
  const tracks = S.parts.map((P, i) => {
    const clips = S.phrases.map(([from, to, name]) => ({ id: uid++, bar: from, len: to - from, name, notes: [] }));
    for (const [p, start, d, v, line] of P.notes) {
      const c = clips.find((k) => start >= k.bar * BPB && start < (k.bar + k.len) * BPB) || clips[clips.length - 1];
      const n = N(p, +(start - c.bar * BPB).toFixed(4), d, v), x = {};
      if (d * spb >= 0.5) x.v = { depth: mix[i][2], rate: 5.4, delay: +Math.min(0.35, 0.3 * d * spb).toFixed(9), fade: 0.35 };
      if (line) x.d = line;
      if (x.v || x.d) n.x = x;
      c.notes.push(n);
    }
    return { id: uid++, name: P.name, inst: P.inst, vol: mix[i][0], pan: mix[i][1], mute: false, solo: false, params: null, pos: seats[i], clips };
  });
  tracks.forEach((t) => { t.facing = faceMic(stage, t.pos); });
  return { tempo: S.tempo, bars: S.bars + 1, loop: [0, S.bars], stage, tracks };
}
// ================================================================================================
// Drum set demo: sixteen bars written for it, one track per piece of the kit, standing as a right-handed
// drummer has them, seen from the front, in the recording studio. Each line below is one bar of sixteenths:
// a digit is a stroke, its loudness (1 = 0.1 .. 9 = 0.95); for the toms and the hi-hat, letters name the
// drum or the foot, and capitals are the louder strokes.
// ================================================================================================
const DRUMS_NAME = 'Drum set (demo)';
const DRUM_PARTS = [
  { name: 'Bass drum', inst: 'kick', vol: -12, pan: 0, at: [4.5, 3.0], key: 32, bars: [
    '8...............', '8.........6.....', '8.......8.6.....', '8.......8.68....',
    '8.....6.8.......', '8..6..6.8.......', '8.....6.8..6....', '8..6..6.8.......',
    '8.....6.8.6.....', '8..6..6.8.6.....', '8.....6.8.6.....', '8..6....8.......',
    '8.8...6...8.6...', '8.8...6...8.6...', '8.......8.......', '9...............'] },
  { name: 'Snare', inst: 'snare', vol: 2, pan: 0.1, at: [5.25, 2.3], key: 55, bars: [
    '................', '................', '............1.2.', '........2.3.4567',
    '....8.......8...', '....8..1.1..8...', '....8.......8..1', '....8..1.1..8.45',
    '....8..1.1..8...', '....8..1.1..8..1', '....8..1.1..8...', '....8...8.....66',
    '....8..1....8.1.', '....8..1....8.1.', '8.66............', '9...............'] },
  // c closed, l loose, p pedal, h half open, o open (it closes on the next letter)
  { name: 'Hi-hat', inst: 'hihat', vol: 4, pan: 0.35, at: [6.35, 2.5], hat: true, bars: [
    'C.c.C.c.C.c.C.c.', 'C.c.C.c.C.c.C.o.', 'C.c.C.c.C.c.C.c.', 'C.c.C.c.........',
    '..c.C.c.C.c.C.c.', 'C.c.C.c.C.c.C.O.', 'C.c.C.c.C.c.C.cc', 'C.c.C.c.C.O.p...',
    '....p.......p...', '....p.......p...', '....p.......p...', '....p.......p...',
    'L.L.L.L.L.L.L.L.', 'L.L.L.L.L.L.H...', '....p.......p...', 'p...............'] },
  { name: 'Rack toms', inst: 'tom', vol: 1, pan: -0.05, at: [3.85, 1.85], tom: { h: 50, m: 46 }, bars: [
    '................', '................', '................', '................',
    '................', '................', '................', '................',
    '................', '................', '................', 'H.hhM.mm........',
    '................', '................', '....H.hhM.mm....', '................'] },
  { name: 'Floor tom', inst: 'tom', vol: -2, pan: -0.3, at: [3.1, 2.9], tom: { f: 40 }, bars: [
    '................', '................', '................', '................',
    '................', '................', '................', '................',
    '................', '................', '................', '........F.ff....',
    '..f...f...f...f.', '..f...f...f.F.ff', '............F.fF', '................'] },
  { name: 'Ride', inst: 'cymbal', vol: 4, pan: -0.45, at: [2.35, 2.0], key: 50, bars: [
    '................', '................', '................', '................',
    '................', '................', '................', '................',
    '..5.7.5.7.5.7.5.', '7.5.7.5.7.5.7.5.', '7.5.7.5.7.5.7.5.', '................',
    '................', '................', '................', '................'] },
  { name: 'Crash', inst: 'cymbal', vol: 6, pan: 0.3, at: [5.65, 1.2], key: 54, params: { 0: 0.6, 1: 0.95 }, bars: [
    '................', '................', '................', '................',
    '9...............', '................', '................', '................',
    '9...............', '................', '................', '................',
    '9...............', '................', '................', '9...............'] },
];
function drumSong() {
  const stage = { on: true, room: presetRoom('studio'), mic: { x: 4.5, y: 5.2, facing: -Math.PI / 2, kind: 0, gain: 10 } };
  const SECTIONS = [[0, 4, 'Build'], [4, 4, 'Groove'], [8, 4, 'Ride'], [12, 4, 'Toms']], FOOT = { c: 42, l: 43, p: 44, h: 45, o: 46 };
  const tracks = DRUM_PARTS.map((P) => {
    const clips = [];
    for (const [bar, len, name] of SECTIONS) {
      const line = P.bars.slice(bar, bar + len).join(''), notes = [];
      [...line].forEach((ch, i) => {
        if (ch === '.') return;
        const low = ch.toLowerCase(), loud = ch !== low, digit = '123456789'.includes(ch);
        const p = P.hat ? FOOT[low] : P.tom ? P.tom[low] : P.key;
        const v = digit ? (+ch === 9 ? 0.95 : +ch / 10) : P.hat ? (low === 'p' ? 0.6 : loud ? 0.7 : 0.45) : loud ? 0.85 : 0.65;
        let d = 0.25;  // an open hi-hat sounds until the next stroke on it
        if (P.hat && (low === 'o' || low === 'h')) { let k = i + 1; while (k < line.length && line[k] === '.') k++; d = (k - i) / 4; }
        notes.push(N(p, i / 4, d, v));
      });
      if (notes.length) clips.push({ id: uid++, bar, len, name, notes });
    }
    const pos = { x: P.at[0], y: P.at[1] };
    return { id: uid++, name: P.name, inst: P.inst, vol: P.vol, pan: P.pan, mute: false, solo: false, params: defaults(P.inst).map((v, k) => (P.params && k in P.params ? P.params[k] : v)), pos, facing: faceMic(stage, pos), clips };
  });
  return { tempo: 104, bars: 18, loop: [0, 17], stage, tracks };
}

// ---- The room: a box whose six surfaces are each made of a material. A material absorbs a fraction of
// the sound energy that hits it, different at each octave (125, 250, 500, 1000, 2000, 4000 Hz): typical
// published coefficients (Kinsler, Fundamentals of Acoustics, and standard tables). Hard surfaces reflect
// nearly everything; carpet and curtains take the treble; thin panels and windows resonate and take bass.
const MATERIALS = {
  plaster: { name: 'Plaster', a: [0.013, 0.015, 0.02, 0.03, 0.04, 0.05], color: '#e4ded2' },
  concrete: { name: 'Concrete, painted', a: [0.10, 0.05, 0.06, 0.07, 0.09, 0.08], color: '#9aa0a8' },
  brick: { name: 'Brick or stone', a: [0.03, 0.03, 0.03, 0.04, 0.05, 0.07], color: '#b4694e' },
  tiles: { name: 'Ceramic tiles', a: [0.01, 0.01, 0.01, 0.01, 0.02, 0.02], color: '#cde4ea' },
  plasterboard: { name: 'Plasterboard on studs', a: [0.29, 0.10, 0.05, 0.04, 0.07, 0.09], color: '#cfcac0' },
  wood_panel: { name: 'Wood panelling', a: [0.42, 0.21, 0.10, 0.08, 0.06, 0.06], color: '#b07a40' },
  wood_floor: { name: 'Wooden floor', a: [0.15, 0.11, 0.10, 0.07, 0.06, 0.07], color: '#8d5b30' },
  glass: { name: 'Glass (windows)', a: [0.35, 0.25, 0.18, 0.12, 0.07, 0.04], color: '#78b6d6' },
  carpet: { name: 'Carpet on concrete', a: [0.02, 0.06, 0.14, 0.37, 0.60, 0.65], color: '#8a4f78' },
  curtains: { name: 'Heavy curtains', a: [0.14, 0.35, 0.55, 0.72, 0.70, 0.65], color: '#a8323f' },
  seats: { name: 'Seats or pews, empty', a: [0.19, 0.37, 0.56, 0.67, 0.61, 0.59], color: '#7a5640' },
  audience: { name: 'Audience in seats', a: [0.39, 0.57, 0.80, 0.94, 0.92, 0.87], color: '#c49a6c' },
  ceiling_tiles: { name: 'Acoustic ceiling tiles', a: [0.70, 0.66, 0.72, 0.92, 0.88, 0.75], color: '#b9c3ca' },
  panels: { name: 'Acoustic panels', a: [0.20, 0.65, 0.95, 0.95, 0.95, 0.90], color: '#55708a' },
};
const OCTAVES = [125, 250, 500, 1000, 2000, 4000];
// The six surfaces, in the engine's order: x = 0, x = width, y = 0, y = depth (left, right, top and
// bottom of the floor plan), floor, ceiling
const SURFACES = [['left', 'Left wall'], ['right', 'Right wall'], ['top', 'Top wall'], ['bottom', 'Bottom wall'], ['floor', 'Floor'], ['ceiling', 'Ceiling']];
const ROOM_MIN = { w: 3, d: 3, h: 2.4 }, ROOM_MAX = { w: 30, d: 30, h: 15 };
const ROOM_PRESETS = {
  rehearsal: { name: 'Rehearsal hall', w: 12, d: 9, h: 5, s: { left: 'plasterboard', right: 'plasterboard', top: 'wood_panel', bottom: 'curtains', floor: 'wood_floor', ceiling: 'ceiling_tiles' } },
  studio: { name: 'Recording studio', w: 9, d: 7, h: 3.5, s: { left: 'panels', right: 'wood_panel', top: 'panels', bottom: 'glass', floor: 'wood_floor', ceiling: 'panels' } },
  living: { name: 'Living room', w: 6, d: 5, h: 2.7, s: { left: 'plasterboard', right: 'glass', top: 'plasterboard', bottom: 'curtains', floor: 'carpet', ceiling: 'plaster' } },
  hall: { name: 'Concert hall', w: 26, d: 30, h: 15, s: { left: 'wood_panel', right: 'wood_panel', top: 'wood_panel', bottom: 'plaster', floor: 'audience', ceiling: 'plaster' } },
  church: { name: 'Stone church', w: 16, d: 30, h: 15, s: { left: 'brick', right: 'brick', top: 'brick', bottom: 'brick', floor: 'seats', ceiling: 'plaster' } },
  bathroom: { name: 'Tiled bathroom', w: 3.5, d: 3, h: 2.5, s: { left: 'tiles', right: 'tiles', top: 'tiles', bottom: 'glass', floor: 'tiles', ceiling: 'plaster' } },
  booth: { name: 'Vocal booth', w: 3, d: 3, h: 2.4, s: { left: 'panels', right: 'panels', top: 'panels', bottom: 'panels', floor: 'carpet', ceiling: 'panels' } },
};
// A surface is a material's key, or a number: the same absorption at every frequency (projects saved
// before materials existed)
const absorptionOf = (v) => (typeof v === 'number' ? OCTAVES.map(() => v) : (MATERIALS[v] || MATERIALS.plaster).a);
const surfaceName = (v) => (typeof v === 'number' ? `Flat, ${Math.round(100 * v)}% absorbed` : (MATERIALS[v] || MATERIALS.plaster).name);
const surfaceColor = (v) => (typeof v === 'number' ? '#9aa0a8' : (MATERIALS[v] || MATERIALS.plaster).color);
// What the engine takes: 6 surfaces x 6 octaves, surface by surface
const wallsOf = (R) => SURFACES.flatMap(([k]) => absorptionOf(R.surfaces[k]));
// Eyring's reverberation time at each octave: T60 = 0.161 V / (-S ln(1 - mean absorption))
function octaveT60(R) {
  const area = { left: R.d * R.h, right: R.d * R.h, top: R.w * R.h, bottom: R.w * R.h, floor: R.w * R.d, ceiling: R.w * R.d };
  const V = R.w * R.d * R.h, S = 2 * (R.w * R.d + R.w * R.h + R.d * R.h);
  return OCTAVES.map((_, k) => {
    const A = SURFACES.reduce((sum, [key]) => sum + area[key] * absorptionOf(R.surfaces[key])[k], 0);
    return 0.161 * V / (-S * Math.log(1 - Math.min(A / S, 0.999)));
  });
}
function presetRoom(key) { const p = ROOM_PRESETS[key]; return { w: p.w, d: p.d, h: p.h, preset: key, surfaces: { ...p.s } }; }
// Older projects: one absorption for every surface. Their rooms keep it (as flat surfaces) and sound the same.
function fixStage(stage) {
  const R = stage.room;
  if (!R.surfaces) {
    const a = typeof R.alpha === 'number' ? R.alpha : 0.28;
    R.surfaces = Object.fromEntries(SURFACES.map(([k]) => [k, a]));
    R.preset = 'custom';
  }
  delete R.alpha;
  for (const [k] of SURFACES) if (R.surfaces[k] == null || (typeof R.surfaces[k] !== 'number' && !MATERIALS[R.surfaces[k]])) R.surfaces[k] = 'plaster';
  if (!ROOM_PRESETS[R.preset]) R.preset = 'custom';
  return stage;
}
// A rehearsal hall, the microphone in the middle facing the players, who stand in an arc
function defaultStage() {
  return { on: true, room: presetRoom('rehearsal'), mic: { x: 6, y: 6.4, facing: -Math.PI / 2, kind: 0, gain: 10 } };
}
function faceMic(stage, pos) { return Math.atan2(stage.mic.y - pos.y, stage.mic.x - pos.x); }
function arcPosition(stage, i, n) {
  const m = stage.mic, r = 3.9, a = Math.PI * (1.06 + 0.88 * (n > 1 ? i / (n - 1) : 0.5));
  return { x: clamp(m.x + r * Math.cos(a), 0.6, stage.room.w - 0.6), y: clamp(m.y + r * Math.sin(a), 0.6, stage.room.d - 0.6) };
}

// ================================================================================================
// Engine: a pool of WebAssembly workers that render notes; a cache of rendered notes
// ================================================================================================
const engine = {
  cat: null, workers: [], idle: [], queue: [], cache: new Map(), pending: new Map(), jobs: new Map(), nextId: 1,
  rendered: 0, ms: 0, listeners: [],
  id: '',        // which build of the engine this is ('' when it cannot be told)
  loads: [], loading: 0,  // notes being read from imported renders
  native: typeof window.audphysRender === 'function',
  async start() {
    if (this.native) return this.startNative();
    const n = clamp((navigator.hardwareConcurrency || 4) - 1, 2, 4);
    const boot = (w) => new Promise((res, rej) => {
      w.onmessage = (e) => (e.data.type === 'ready' ? (this.id = e.data.engine || '', res(e.data.catalogue)) : rej(new Error(e.data.message)));
      w.onerror = (e) => rej(e);
      w.postMessage({ type: 'init' });
    });
    let first = null;
    try {
      for (let i = 0; i < n; i++) {
        const w = new Worker('engine.worker.js');
        const cat = await boot(w);
        first = first || cat;
        this.adopt(w);
      }
    } catch (err) {
      if (!first) { first = await this.mainThread(); }
    }
    this.cat = first;
    this.byId = Object.fromEntries(this.cat.map((c, i) => [c.id, { ...c, index: i }]));
    return this.cat;
  },
  // The desktop program: the engine runs natively on its own threads; each slot here is one note in flight
  async startNative() {
    const cat = await window.audphysCatalogue();
    try { this.id = await window.audphysEngine(); } catch (e) { this.id = ''; }
    const threads = Math.max(2, +(await window.audphysThreads()) || 2);
    const f32 = (b64) => { const s = atob(b64), u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); return new Float32Array(u.buffer); };
    for (let k = 0; k < threads; k++) {
      const slot = {
        postMessage: async (m) => {
          try {
            if (m.type === 'render') {
              const r = await window.audphysRender(m.inst, m.note, m.vel, m.hold, m.params, m.curve, !!m.once);
              slot.onmessage({ data: { type: 'done', id: m.id, L: f32(r.L), R: f32(r.R), ms: r.ms } });
            } else if (m.type === 'room') {
              const q = m.room, r = await window.audphysRoom(q.lx, q.ly, q.lz, q.walls, q.sx, q.sy, q.sz, q.mx, q.my, q.mz, q.facing, q.kind, q.seed, q.inst, q.yaw);
              slot.onmessage({ data: { type: 'room', id: m.id, L: f32(r.L), R: f32(r.R), t60: r.t60 } });
            } else if (m.type === 'pattern') {
              const r = await window.audphysPattern(m.inst, m.elev);
              slot.onmessage({ data: { type: 'pattern', id: m.id, data: Float64Array.from(r.data), summary: r.summary } });
            }
          } catch (err) { slot.onmessage({ data: { type: 'error', id: m.id, message: String(err && err.message || err) } }); }
        },
      };
      this.adopt(slot);
    }
    this.cat = cat;
    this.byId = Object.fromEntries(this.cat.map((c, i) => [c.id, { ...c, index: i }]));
    return this.cat;
  },
  // Fallback when workers are not allowed: the same code on the main thread
  async mainThread() {
    const bytes = await (await fetch('audphys_daw.wasm')).arrayBuffer();
    try { this.id = 'web-' + [...new Uint8Array(await crypto.subtle.digest('SHA-256', bytes))].map((b) => b.toString(16).padStart(2, '0')).join(''); } catch (e) { this.id = ''; }
    let mem;
    const wasi = new Proxy({}, { get: () => () => 0 });
    const { instance } = await WebAssembly.instantiate(bytes, { wasi_snapshot_preview1: wasi });
    const ex = instance.exports; mem = ex.memory; ex._initialize();
    const p = ex.daw_catalogue(), b = new Uint8Array(mem.buffer);
    let e = p; while (b[e]) e++;
    const cat = JSON.parse(new TextDecoder().decode(b.subarray(p, e)));
    const fake = {
      postMessage: (m) => setTimeout(() => {
        try {
          if (m.type === 'keep') { fake.onmessage({ data: { type: 'kept', id: m.id } }); return; }
          if (m.type === 'render') {
            new Float64Array(mem.buffer, ex.daw_params(), 12).set(Array.from({ length: 12 }, (_, k) => m.params[k] ?? 0));
            const at = ex.daw_curve(m.curve.length);  // first: it may move the memory
            new Float64Array(mem.buffer, at, m.curve.length).set(m.curve);
            const f = ex.daw_render(m.inst, m.note, m.vel, m.hold);
            fake.onmessage({ data: { type: 'done', id: m.id, L: new Float32Array(mem.buffer, ex.daw_left(), f).slice(), R: new Float32Array(mem.buffer, ex.daw_right(), f).slice() } });
          } else if (m.type === 'room') {
            const r = m.room;
            new Float64Array(mem.buffer, ex.daw_walls(), 36).set(r.walls);
            const f = ex.daw_room(r.lx, r.ly, r.lz, r.sx, r.sy, r.sz, r.mx, r.my, r.mz, r.facing, r.kind, r.seed, r.inst, r.yaw);
            fake.onmessage({ data: { type: 'room', id: m.id, L: new Float32Array(mem.buffer, ex.daw_room_left(), f).slice(), R: new Float32Array(mem.buffer, ex.daw_room_right(), f).slice(), t60: ex.daw_room_t60() } });
          } else if (m.type === 'pattern') {
            const d = new Float64Array(4 * 72);
            for (let b = 0; b < 4; b++) d.set(new Float64Array(mem.buffer, ex.daw_pattern(m.inst, b, m.elev, 72), 72), b * 72);
            const p = ex.daw_radiation(m.inst), bytes = new Uint8Array(mem.buffer); let e = p; while (bytes[e]) e++;
            fake.onmessage({ data: { type: 'pattern', id: m.id, data: d, summary: new TextDecoder().decode(bytes.subarray(p, e)) } });
          }
        } catch (err) { fake.onmessage({ data: { type: 'error', id: m.id, message: String(err) } }); }
      }, 0),
    };
    this.adopt(fake);
    return cat;
  },
  adopt(w) {
    this.workers.push(w);
    w.onmessage = (e) => this.reply(w, e.data);
    this.idle.push(w);
    this.pump();
  },
  reply(w, d) {
    try { this.handle(w, d); } catch (err) { status('Engine: ' + err.message); }
    this.pump();
    for (const f of this.listeners) f();
  },
  handle(w, d) {
    const job = this.jobs.get(d.id);
    this.jobs.delete(d.id);
    this.idle.push(w);
    if (!job) return;
    const call = (f, arg) => { try { f(arg); } catch (err) { status('Engine: ' + err.message); } };
    if (job.msg.once) { call(job.cb, d.type === 'done' ? d : null); return; }
    if (d.type === 'kept' || job.msg.type === 'keep') return;
    const waiting = this.pending.get(job.key) || [];
    this.pending.delete(job.key);
    if (d.type === 'done') {
      const item = { L: d.L, R: d.R, buf: null };
      this.cache.set(job.key, item);
      this.rendered++; this.ms += d.ms || 0;
      for (const cb of waiting) call(cb, item);
    } else if (d.type === 'room' || d.type === 'pattern') {
      if (job.cb) call(job.cb, d);
    } else {
      for (const cb of waiting) call(cb, null);
      if (job.cb && job.msg.type === 'room') call(job.cb, {});  // a room that failed: no response, and no wait
      status(`Could not render ${noteName(job.msg.note)}: ${d.message}`);
    }
  },
  pump() {
    while (this.idle.length && this.queue.length) {
      this.queue.sort((a, b) => a.pri - b.pri);
      const job = this.queue.shift();
      const w = this.idle.pop();
      const id = this.nextId++;
      job.msg.id = id;
      this.jobs.set(id, job);
      w.postMessage(job.msg);
    }
  },
  key(spec) { return `${spec.inst}|${spec.note}|${spec.vel}|${spec.hold}|${spec.params.join(',')}|${spec.lines}`; },
  // Ask for a note; cb(item) when ready (now, if cached). pri: lower runs first.
  request(spec, pri, cb) {
    const k = this.key(spec);
    const hit = this.cache.get(k);
    if (hit) { cb && cb(hit); return k; }
    if (this.pending.has(k)) {
      if (cb) this.pending.get(k).push(cb);
      const q = this.queue.find((j) => j.key === k) || this.loads.find((j) => j.key === k);
      if (q) q.pri = Math.min(q.pri, pri);
      return k;
    }
    this.pending.set(k, cb ? [cb] : []);
    const msg = this.message(spec), from = importedNote(spec.inst, msg);
    if (from) { this.loads.push({ key: k, pri, msg, from }); this.pumpLoads(); return k; }
    this.queue.push({ key: k, pri, msg });
    this.pump();
    return k;
  },
  message(spec) { return { type: 'render', inst: this.byId[spec.inst].index, note: spec.note, vel: spec.vel, hold: spec.hold, params: spec.params, curve: spec.curve }; },
  // Notes found in an imported render are read from its file, a few at a time. One that cannot be read
  // (the file has moved, or is damaged) is rendered instead.
  pumpLoads() {
    while (this.loading < 4 && this.loads.length) {
      this.loads.sort((a, b) => a.pri - b.pri);
      const job = this.loads.shift();
      this.loading++;
      readImported(job.from).then((item) => {
        const waiting = this.pending.get(job.key) || [];
        this.pending.delete(job.key);
        this.cache.set(job.key, item);
        this.rendered++;
        for (const cb of waiting) { try { cb(item); } catch (err) { status('Engine: ' + err.message); } }
        // a browser cannot reopen the file by itself next time, so the notes used are saved
        if (!this.native && this.workers.length) this.queue.push({ key: 'keep|' + job.key, pri: 1e8, msg: { ...job.msg, type: 'keep', L: item.L, R: item.R } });
      }, () => { this.queue.push({ key: job.key, pri: job.pri, msg: job.msg }); }).finally(() => {
        this.loading--; this.pump(); this.pumpLoads();
        for (const f of this.listeners) f();
      });
    }
  },
  // A note for an instrument's export: after everything the song needs, and kept nowhere but in the reply
  renderOnce(spec, cb) {
    this.queue.push({ key: 'once|' + this.nextId + '|' + Math.random(), pri: 1e9, cb, msg: { ...this.message(spec), once: true } });
    this.pump();
  },
  // Another song is opening: drop the notes still waiting that nothing has asked to hear
  forget() {
    const wanted = (j) => {
      if (j.msg.type !== 'render' || j.msg.once || (this.pending.get(j.key) || []).length) return true;
      this.pending.delete(j.key);
      return false;
    };
    this.queue = this.queue.filter(wanted);
    this.loads = this.loads.filter(wanted);
  },
  // tag: a newer request with the same tag replaces one still waiting (the stage's rooms while dragging)
  room(spec, cb, tag) {
    if (tag) this.queue = this.queue.filter((j) => j.tag !== tag);
    this.queue.push({ key: 'room|' + Math.random(), pri: -5e8, cb, tag, msg: { type: 'room', room: spec, params: [] } });
    this.pump();
  },
  pattern(inst, elev, cb) {
    this.queue.push({ key: 'pattern|' + Math.random(), pri: -6e8, cb, msg: { type: 'pattern', inst: this.byId[inst].index, elev, params: [] } });
    this.pump();
  },
  outstanding() { const song = (j) => j.msg.type === 'render' && !j.msg.once; return this.queue.filter(song).length + [...this.jobs.values()].filter(song).length + this.loads.length + this.loading; },
};

// A pitch moved by octaves into an instrument's range (for notes written for another instrument)
function fold(p, info) {
  while (p < info.lowest) p += 12;
  while (p > info.highest) p -= 12;
  return clamp(p, info.lowest, info.highest);
}
// The points of a note's line as the engine joins them, by straight steps: a smooth line is cut into steps of at
// most 2 ms and at least 32 to a stretch (within about 0.1% of the stretch's height)
function densePoints(x, k, d, spb) {
  const pts = x[k] || []; if (!x[SMOOTH[k]] || pts.length < 2) return pts;
  const out = [pts[0]];
  for (let i = 1; i < pts.length; i++) {
    const [b0, v0] = pts[i - 1], [b1, v1] = pts[i], h = b1 - b0, n = h <= 1e-9 || v0 === v1 ? 1 : Math.max(32, Math.ceil(h * spb * 500));
    for (let j = 1; j < n; j++) { const b = b0 + h * j / n; out.push([b, smoothAt(pts, b, d)]); }
    out.push(pts[i]);
  }
  return out;
}
// A note's whole pitch line, vibrato included, as points [beat, cents]: `rate` points a second where it curves
function pitchPoints(x, d, spb, rate) {
  const v = x.v, p = densePoints(x, 'p', d, spb); if (!v) return p;
  const at = (b) => [b, (lineAt(p, b) ?? 0) + vibratoAt(v, b * spb)], bs = p.map((q) => q[0]), dt = 1 / rate / spb, b0 = v.delay / spb;
  if (b0 >= d) return p;
  bs.push(0, b0, d); if (v.fade) bs.push(b0 + v.fade / spb);
  for (let k = 1, b; (b = b0 + k * dt) < d; k++) bs.push(b);
  bs.sort((a, b) => a - b);
  const out = [];
  for (const b of bs) {
    if (out.length && b - out[out.length - 1][0] < 1e-9) { const q = p.filter((r) => Math.abs(r[0] - b) < 1e-9); if (q.length > 1) out.push([b, q[q.length - 1][1] + vibratoAt(v, b * spb)]); continue; }  // a jump in the line stays one
    out.push(at(b));
  }
  return out;
}
// A note's pitch and dynamics lines as the engine takes them: [n, t, cents, ..., m, t, level, ...] in
// seconds from the note's start, unrounded (only for instruments that follow them)
function curveOf(x, d, spb) {
  if (!x) return [0, 0];
  const flat = (list) => [list.length, ...list.flatMap(([b, v]) => [b * spb, v])];
  return [...flat(pitchPoints(x, d, spb, x.v ? clamp(48 * x.v.rate, 100, 1500) : 0)), ...flat(densePoints(x, 'd', d, spb))];  // the engine follows pitch 1500 times a second
}
// Note -> render spec: velocity and hold are quantized so that repeated notes share one rendering
function specFor(track, note) {
  const info = engine.byId[track.inst];
  const spb = 60 / song.tempo;
  const p = fold(note.p, info);
  const vel = Math.round(clamp(note.v, 0.05, 1) * 20) / 20;
  let hold = 0;
  if (info.sustained || STOPS.includes(track.inst)) hold = Math.max(0.0625, Math.round(note.d * spb * 16) / 16);
  const x = info.expressive ? note.x : null;
  return { inst: track.inst, note: p, vel, hold, params: track.params, lines: x ? JSON.stringify([x.p, x.v, x.d, spb, x.sp, x.sd, (x.v || x.sp || x.sd) && note.d]) : '', get curve() { return curveOf(x, note.d, spb); } };
}

// ================================================================================================
// Audio graph and transport
// ================================================================================================
let song = null, ctx = null, master = null, masterAn = null, masterMeterAn = null;
const buses = new Map();  // track id -> {gain, pan, an}
let playing = false, posBeat = 0, t0 = 0, b0 = 0, schedBeat = 0, timer = null, loopOn = true, clickOn = false;
const voices = new Set();
let missed = 0;

function ensureAudio() {
  if (ctx) return;
  // at the engine's own rate, so rendered notes and room responses need no conversion
  const AC = window.AudioContext || window.webkitAudioContext;
  try { ctx = new AC({ latencyHint: 'interactive', sampleRate: 48000 }); } catch (e) { ctx = new AC({ latencyHint: 'interactive' }); }
  master = ctx.createGain();
  master.gain.value = dbToGain(song.masterVol ?? 0);
  const comp = ctx.createDynamicsCompressor();
  comp.threshold.value = -8; comp.knee.value = 6; comp.ratio.value = 10; comp.attack.value = 0.003; comp.release.value = 0.25;
  masterAn = ctx.createAnalyser(); masterAn.fftSize = 8192; masterAn.smoothingTimeConstant = 0.75;
  masterMeterAn = ctx.createAnalyser(); masterMeterAn.fftSize = 1024;
  master.connect(comp); comp.connect(masterAn); masterAn.connect(ctx.destination); comp.connect(masterMeterAn);
  for (const t of song.tracks) bus(t);
}
const dbToGain = (db) => (db <= -60 ? 0 : Math.pow(10, db / 20));
function bus(t) {
  if (!ctx) return null;
  let b = buses.get(t.id);
  if (!b) {
    // direct path: gain -> pan -> direct; room path: gain -> mono -> two convolvers (crossfaded) -> stage
    b = { gain: ctx.createGain(), pan: ctx.createStereoPanner(), an: ctx.createAnalyser(), direct: ctx.createGain(),
          mono: ctx.createGain(), conv: [ctx.createConvolver(), ctx.createConvolver()], wet: [ctx.createGain(), ctx.createGain()],
          stage: ctx.createGain(), active: -1, info: null };
    b.an.fftSize = 1024;
    b.mono.channelCount = 1; b.mono.channelCountMode = 'explicit'; b.mono.channelInterpretation = 'speakers';
    b.gain.connect(b.pan); b.pan.connect(b.direct); b.direct.connect(b.an);
    b.gain.connect(b.mono);
    for (let k = 0; k < 2; k++) { b.conv[k].normalize = false; b.wet[k].gain.value = 0; b.mono.connect(b.conv[k]); b.conv[k].connect(b.wet[k]); b.wet[k].connect(b.stage); }
    b.stage.connect(b.an);
    b.an.connect(master);
    buses.set(t.id, b);
    stageIR(t);
  }
  return b;
}
function applyMix() {
  if (!ctx) return;
  const solo = song.tracks.some((t) => t.solo);
  for (const t of song.tracks) {
    const b = bus(t);
    const audible = !t.mute && (!solo || t.solo);
    b.gain.gain.setTargetAtTime(audible ? dbToGain(t.vol) : 0, ctx.currentTime, 0.01);
    b.pan.pan.setTargetAtTime(t.pan, ctx.currentTime, 0.01);
    const room = song.stage.on && b.active >= 0;
    b.direct.gain.setTargetAtTime(room ? 0 : 1, ctx.currentTime, 0.03);
    b.stage.gain.setTargetAtTime(room ? dbToGain(song.stage.mic.gain) : 0, ctx.currentTime, 0.03);
  }
  master.gain.setTargetAtTime(dbToGain(song.masterVol ?? 0), ctx.currentTime, 0.01);
}
function bufferOf(item) {
  if (!item.buf) {
    item.buf = ctx.createBuffer(2, item.L.length, 48000);
    item.buf.copyToChannel(item.L, 0); item.buf.copyToChannel(item.R, 1);
  }
  return item.buf;
}
function startVoice(item, track, when, release) {
  const src = ctx.createBufferSource();
  src.buffer = bufferOf(item);
  const g = ctx.createGain();
  src.connect(g); g.connect(bus(track).gain);
  src.start(when);
  const v = { src, g, track, release };
  voices.add(v);
  src.onended = () => { voices.delete(v); g.disconnect(); };
  return v;
}

const spb = () => 60 / song.tempo;
const songBeatAt = (time) => {
  const t = b0 + (time - t0) / spb();
  if (!loopOn || b0 >= song.loop[1] * BPB) return t;
  const L0 = song.loop[0] * BPB, L1 = song.loop[1] * BPB;
  return t < L1 ? t : L0 + ((t - L1) % (L1 - L0));
};

function play() {
  ensureAudio();
  ctx.resume();
  if (playing) return pause();
  if (loopOn && posBeat >= song.loop[1] * BPB) posBeat = song.loop[0] * BPB;
  playing = true; missed = 0;
  t0 = ctx.currentTime + 0.06; b0 = posBeat; schedBeat = posBeat;
  applyMix();
  schedule();
  timer = setInterval(schedule, 25);
  $('#btn-play').classList.add('on');
}
function pause() {
  playing = false;
  clearInterval(timer);
  posBeat = songBeatAt(ctx.currentTime);
  for (const v of voices) { v.g.gain.setTargetAtTime(0, ctx.currentTime, 0.02); v.src.stop(ctx.currentTime + 0.1); }
  $('#btn-play').classList.remove('on');
}
function stop() { if (playing) pause(); posBeat = posBeat === 0 ? 0 : (loopOn ? song.loop[0] * BPB : 0); drawPlayhead(); }

// Schedule every note whose start falls in the next 0.3 s of playback (timeline beats map to song
// beats through the cycle)
function schedule() {
  const horizon = (ctx.currentTime + 0.3 - t0) / spb() + b0;
  const L0 = song.loop[0] * BPB, L1 = song.loop[1] * BPB;
  const looping = loopOn && b0 < L1;
  while (schedBeat < horizon - 1e-9) {
    // map a stretch of timeline beats [schedBeat, end) to song beats [s0, s0 + (end - schedBeat))
    let s0 = schedBeat, end = horizon;
    if (looping && schedBeat >= L1) { const k = Math.floor((schedBeat - L1) / (L1 - L0)); s0 = L0 + (schedBeat - L1 - k * (L1 - L0)); end = Math.min(horizon, schedBeat + (L1 - s0)); }
    else if (looping) end = Math.min(horizon, L1);
    const s1 = s0 + (end - schedBeat);
    const at = (sb) => t0 + (schedBeat + (sb - s0) - b0) * spb();
    const solo = song.tracks.some((t) => t.solo);
    for (const t of song.tracks) {
      if (t.mute || (solo && !t.solo)) continue;
      for (const c of t.clips)
        for (const n of c.notes) {
          const b = c.bar * BPB + n.s;
          if (n.s >= c.len * BPB || b < s0 - 1e-9 || b >= s1 - 1e-9) continue;
          const item = engine.cache.get(engine.key(specFor(t, n)));
          if (item) startVoice(item, t, Math.max(at(b), ctx.currentTime));
          else { missed++; engine.request(specFor(t, n), -1e6); }
        }
    }
    if (clickOn) for (let b = Math.ceil(s0 - 1e-9); b < s1 - 1e-9; b++) click(at(b), b % BPB === 0);
    schedBeat = end;
    if (!looping && s1 >= song.bars * BPB) { setTimeout(stop, Math.max(0, (at(s1) - ctx.currentTime) * 1000)); break; }
  }
}
function click(when, accent) {
  const o = ctx.createOscillator(), g = ctx.createGain();
  o.frequency.value = accent ? 1760 : 1320;
  g.gain.setValueAtTime(0.0001, when); g.gain.exponentialRampToValueAtTime(0.3, when + 0.002); g.gain.exponentialRampToValueAtTime(0.0001, when + 0.05);
  o.connect(g); g.connect(master); o.start(when); o.stop(when + 0.06);
}

// Render every note of the song, earliest first (and the current part of the song before the rest)
function prefetch() {
  if (!engine.cat) return;
  for (const t of song.tracks)
    for (const c of t.clips)
      for (const n of c.notes) if (n.s < c.len * BPB) {
        const b = c.bar * BPB + n.s;
        const dist = b >= posBeat ? b - posBeat : b - posBeat + 1000;
        engine.request(specFor(t, n), dist);
      }
}

// ================================================================================================
// State helpers
// ================================================================================================
let selTrack = 0, selClip = null, selInst = 'piano';
const track = () => song.tracks[selTrack];
const clipOf = () => (selClip ? song.tracks.flatMap((t) => t.clips).find((c) => c.id === selClip) : null);
const trackOfClip = (id) => song.tracks.find((t) => t.clips.some((c) => c.id === id));
function defaults(inst) { return engine.byId[inst].params.map((p) => p.def); }

// Custom instruments: named variants of a built-in one (its construction and playing settings), kept in
// this browser and listed under the built-in instruments. A list key is a built-in id or 'custom:<id>'.
const LIB_KEY = 'audphys-studio-instruments';
let customs = [];
function loadCustoms() { try { customs = JSON.parse(store.get(LIB_KEY) || '[]'); } catch (e) { customs = []; } }
function saveCustoms() { store.set(LIB_KEY, JSON.stringify(customs)); }
const customOf = (key) => (typeof key === 'string' && key.startsWith('custom:') ? customs.find((c) => 'custom:' + c.id === key) : null);
// What a list key plays: the built-in instrument, its settings, and the name to show
function resolve(key) {
  const cu = customOf(key);
  if (cu && engine.byId[cu.base]) {
    const d = defaults(cu.base);
    return { inst: cu.base, name: cu.name, custom: cu.id, params: d.map((v, k) => (k < cu.params.length ? cu.params[k] : v)) };
  }
  const info = engine.byId[key] || engine.byId[engine.cat[0].id];
  return { inst: info.id, name: info.name, custom: null, params: defaults(info.id) };
}
const keyOfTrack = (t) => (t.custom && customs.some((c) => c.id === t.custom) ? 'custom:' + t.custom : t.inst);
function status(msg) { $('#status-left').textContent = msg; }
let saveTimer = null;
function changed(renderNeeded = true) {
  clearTimeout(saveTimer);
  saveTimer = setTimeout(() => { store.set(SONG_KEY, JSON.stringify(song)); rememberProject(); }, 400);
  markDirty();
  if (renderNeeded) prefetch();
}

// ================================================================================================
// Transport UI
// ================================================================================================
function fmtPos(beat) {
  const bar = Math.floor(beat / BPB) + 1, b = Math.floor(beat % BPB) + 1, tick = Math.floor((beat % 1) * 4) + 1;
  return `${String(bar).padStart(2, ' ')}. ${b}. ${tick}`;
}
function fmtTime(sec) { const m = Math.floor(sec / 60), s = sec - 60 * m; return `${String(m).padStart(2, '0')}:${s.toFixed(3).padStart(6, '0')}`; }

// ================================================================================================
// Browser and inspector
// ================================================================================================
function renderBrowser() {
  const list = $('#inst-list');
  list.innerHTML = '';
  const row = (key, name, color, small, removable) => {
    const r = el('div', 'inst' + (key === selInst ? ' on' : ''));
    r.dataset.inst = key;
    const i = el('i'); i.style.background = color;
    r.append(i, el('span', null, name), el('small', null, small));
    r.title = `${name}: click to select, double-click to add a track, or drag it onto the stage (onto a player to swap)`;
    r.draggable = true;
    // selecting only restyles the rows: rebuilding them here would swallow the second click of a double-click
    r.onclick = () => { selInst = key; for (const x of list.querySelectorAll('.inst')) x.classList.toggle('on', x.dataset.inst === key); renderInspector(); };
    r.ondblclick = () => addTrack(key);
    r.ondragstart = (e) => { selInst = key; e.dataTransfer.setData('text/x-audphys-inst', key); e.dataTransfer.setData('text/plain', name); e.dataTransfer.effectAllowed = 'copy'; };
    if (removable) {
      const x = el('button', 'inst-x', '×'); x.title = `Remove ${name} from the list (tracks using it keep their sound)`;
      x.onclick = (e) => {
        e.stopPropagation();
        if (!x.dataset.armed) { x.dataset.armed = '1'; x.textContent = 'Remove?'; x.classList.add('armed'); return; }
        removeCustom(key);
      };
      x.ondblclick = (e) => e.stopPropagation();
      r.append(x);
    }
    list.append(r);
  };
  for (const c of engine.cat) row(c.id, c.name, COLOR[c.id], c.family, false);
  if (customs.length) list.append(el('div', 'inst-sep', 'Custom'));
  for (const cu of customs) if (engine.byId[cu.base]) row('custom:' + cu.id, cu.name, COLOR[cu.base], engine.byId[cu.base].name, true);
  if (imports.length) list.append(el('div', 'inst-sep', 'Imported renders'));
  for (const im of imports) {
    const key = keyOfImport(im), r = el('div', 'inst'), i = el('i'); i.style.background = COLOR[im.inst];
    r.append(i, el('span', null, im.name), el('small', null, `${im.count} notes`));
    r.title = `${im.file}: its notes play from the file wherever ${im.name} is used with these settings. Click to select, double-click to add a track.`;
    r.onclick = () => { selInst = key; renderBrowser(); };
    r.ondblclick = () => addTrack(key);
    const x = el('button', 'inst-x', '×'); x.title = 'Stop using this file (it is not deleted)';
    x.onclick = (e) => { e.stopPropagation(); dropImport(im); };
    x.ondblclick = (e) => e.stopPropagation();
    r.append(x);
    list.append(r);
  }
  const add = el('button', 'inst-add', '+ Custom instrument');
  add.onclick = () => { customForm = true; renderInspector(); };
  const im = el('button', 'inst-add', '+ Import renders…'); im.title = 'Load one or more exported instruments (.audrender)';
  im.onclick = importRenders;
  list.append(add, im);
  renderInspector();
}
let customForm = false;
function removeCustom(key) {
  const cu = customOf(key); if (!cu) return;
  customs = customs.filter((c) => c !== cu); saveCustoms();
  for (const t of song.tracks) if (t.custom === cu.id) delete t.custom;
  if (selInst === key) selInst = cu.base;
  renderBrowser(); renderDock(); changed(false);
  status(`Removed ${cu.name} from the list; tracks that used it keep its sound.`);
}
function createCustom(name, base, params, fromTrack) {
  const cu = { id: Date.now().toString(36) + Math.floor(Math.random() * 1e4).toString(36), name: name.trim() || engine.byId[base].name, base, params: [...params] };
  customs.push(cu); saveCustoms();
  selInst = 'custom:' + cu.id;
  if (fromTrack) { fromTrack.custom = cu.id; fromTrack.name = cu.name; renderAll(); changed(false); }
  else addTrack(selInst);
  renderBrowser();
  return cu;
}
function renderInspector() {
  if (!engine.cat) return;
  const t = track(), box = $('#inspector');
  box.innerHTML = '';
  if (customForm) {
    const f = el('div', 'pick');
    f.append(el('div', 'insp-name', 'New custom instrument'));
    const name = el('input', 'text-in'); name.placeholder = 'Name'; name.value = 'My instrument'; name.setAttribute('aria-label', 'Name of the new instrument');
    const base = el('select', 'text-in'); base.setAttribute('aria-label', 'Built on');
    for (const c of engine.cat) { const o = el('option', null, c.name); o.value = c.id; if (c.id === resolve(selInst).inst) o.selected = true; base.append(o); }
    const acts = el('div', 'pick-acts');
    const ok = el('button', 'sbtn', 'Create'), no = el('button', 'sbtn', 'Cancel');
    ok.onclick = () => { customForm = false; createCustom(name.value, base.value, defaults(base.value)); tab = 'device'; renderDock(); status('Shape it in the Instrument tab, then press Save to keep the changes.'); };
    no.onclick = () => { customForm = false; renderInspector(); };
    name.onkeydown = (e) => { if (e.key === 'Enter') ok.click(); if (e.key === 'Escape') no.click(); };
    acts.append(ok, no);
    f.append(el('label', 'mini-label', 'Built on'), base, el('label', 'mini-label', 'Name'), name, acts);
    box.append(f);
    requestAnimationFrame(() => { name.focus(); name.select(); });
    return;
  }
  const pick = resolve(selInst), info = engine.byId[pick.inst];
  const card = el('div', 'pick');
  const nm = el('div', 'insp-name');
  const i = el('i'); i.style.background = COLOR[pick.inst];
  nm.append(i, el('span', null, pick.name));
  card.append(nm, el('div', 'pick-range', `${pick.custom ? info.name + ' · ' : ''}${noteName(info.lowest)}-${noteName(info.highest)}`));
  const acts = el('div', 'pick-acts');
  const add = el('button', 'sbtn', '+ New track'); add.onclick = () => addTrack(selInst);
  acts.append(add);
  const ex = el('button', 'sbtn', 'Export render…'); ex.title = `Render every key of ${pick.name} into one file`;
  ex.onclick = () => renderPanel({ inst: pick.inst, params: pick.params, custom: pick.custom });
  acts.append(ex);
  if (t && keyOfTrack(t) !== selInst) {
    const sw = el('button', 'sbtn', `Use on ${t.name}`); sw.title = `Swap ${t.name}'s instrument; its notes, place and mix stay`;
    sw.onclick = () => changeInstrument(t, selInst);
    acts.append(sw);
  }
  card.append(acts);
  box.append(card);
  if (!t) return;
  const ti = engine.byId[t.inst];
  let ready = 0, notes = 0;
  for (const c of t.clips) for (const n of c.notes) { notes++; if (engine.cache.has(engine.key(specFor(t, n)))) ready++; }
  const rows = [['Track', t.name], ['Instrument', t.custom ? (customs.find((c) => c.id === t.custom) || {}).name || ti.name : ti.name], ['Rendered', `${ready}/${notes} notes`]];
  for (const [k, v] of rows) { const r = el('div', 'insp-row'); r.append(el('span', null, k), el('span', null, String(v))); box.append(r); }
}

// Swap a track's instrument: notes move by octaves into the new range; place, facing, clips and mix stay
function changeInstrument(t, key) {
  if (!t || keyOfTrack(t) === key) return;
  const r = resolve(key), inst = r.inst;
  const from = engine.byId[t.inst], to = engine.byId[inst], was = t.name;
  const fromName = t.custom ? ((customs.find((c) => c.id === t.custom) || {}).name || from.name) : from.name;
  let moved = 0;
  for (const c of t.clips) for (const n of c.notes) { const q = fold(n.p, to); if (q !== n.p) { n.p = q; moved++; } }
  // a name that only says what the instrument was ("Piano", "Grand Piano 2") follows the swap
  const base = t.name.replace(/\s+\d+$/, '').trim().toLowerCase();
  const auto = base.length > 0 && (from.name.toLowerCase().includes(base) || fromName.toLowerCase().includes(base));
  if (auto) {
    const n = song.tracks.filter((x) => x !== t && (x.name === r.name || x.name.startsWith(r.name + ' '))).length;
    t.name = r.name + (n ? ' ' + (n + 1) : '');
  }
  t.inst = inst;
  t.params = r.params;
  if (r.custom) t.custom = r.custom; else delete t.custom;
  selInst = key;
  roll.scroll = null;
  ensureAudio(); applyMix();
  stageIR(t, true);
  renderAll();
  changed();
  status(`${was} is now ${/^[aeiou]/i.test(r.name) ? 'an' : 'a'} ${r.name}${t.name !== was ? ` (renamed ${t.name})` : ''}${moved ? `; ${moved} note${moved > 1 ? 's' : ''} moved by octaves into its range (${noteName(to.lowest)}-${noteName(to.highest)})` : ''}. Rendering its notes.`);
}

// ================================================================================================
// Arrangement
// ================================================================================================
let barW = 72;
function renderArrange() {
  const heads = $('#track-heads'), lanes = $('#lanes'), ruler = $('#ruler');
  heads.innerHTML = ''; lanes.innerHTML = ''; ruler.innerHTML = '';
  const W = song.bars * barW;
  lanes.style.width = ruler.style.width = W + 'px';
  for (let b = 0; b < song.bars; b++) { const m = el('div', 'bar', String(b + 1)); m.style.left = b * barW + 'px'; ruler.append(m); }
  const lb = el('div', 'loopband'); lb.style.left = song.loop[0] * barW + 'px'; lb.style.width = (song.loop[1] - song.loop[0]) * barW + 'px';
  lb.style.opacity = loopOn ? 0.9 : 0.3; ruler.append(lb);
  song.tracks.forEach((t, ti) => {
    // header
    const h = el('div', 'th' + (ti === selTrack ? ' on' : ''));
    const chip = el('div', 'chip'); chip.style.background = COLOR[t.inst];
    const ms = el('div', 'msbox');
    const mb = el('button', 'ms m' + (t.mute ? ' on' : ''), 'M'); mb.title = 'Mute';
    const sb = el('button', 'ms s' + (t.solo ? ' on' : ''), 'S'); sb.title = 'Solo';
    const meter = el('canvas'); meter.width = 6; meter.height = 40; meter.dataset.track = t.id;
    mb.onclick = (e) => { e.stopPropagation(); t.mute = !t.mute; applyMix(); renderArrange(); renderMixer(); changed(false); };
    sb.onclick = (e) => { e.stopPropagation(); t.solo = !t.solo; applyMix(); renderArrange(); renderMixer(); changed(false); };
    const xb = el('button', 'ms x', '×'); xb.title = `Remove ${t.name} (Ctrl+Z puts it back)`;
    xb.onclick = (e) => { e.stopPropagation(); removeTrack(t); };
    ms.append(mb, sb, xb, meter);
    h.append(chip, el('div', 'tname', t.name), ms, el('div', 'tinst', t.custom ? ((customs.find((c) => c.id === t.custom) || {}).name || engine.byId[t.inst].name) : engine.byId[t.inst].name));
    h.onclick = () => selectTrack(ti);
    h.ondragover = (e) => { if ([...e.dataTransfer.types].includes('text/x-audphys-inst')) { e.preventDefault(); h.classList.add('drop'); } };
    h.ondragleave = () => h.classList.remove('drop');
    h.ondrop = (e) => { const inst = e.dataTransfer.getData('text/x-audphys-inst'); h.classList.remove('drop'); if (inst) { e.preventDefault(); selectTrack(ti); changeInstrument(t, inst); } };
    heads.append(h);
    // lane
    const lane = el('div', 'lane' + (ti === selTrack ? ' on' : ''));
    for (let b = 0; b < song.bars; b++) {
      const g = el('div', 'gridbar'); g.style.left = b * barW + 'px'; lane.append(g);
      if (barW >= 56) for (let q = 1; q < BPB; q++) { const gb = el('div', 'gridbeat'); gb.style.left = (b + q / BPB) * barW + 'px'; lane.append(gb); }
    }
    lane.onpointerdown = (e) => { if (e.target === lane || e.target.classList.contains('gridbar') || e.target.classList.contains('gridbeat')) selectTrack(ti); };
    lane.ondblclick = (e) => {
      if (e.target.closest('.clip')) return;
      const r = lane.getBoundingClientRect();
      addClip(ti, Math.floor((e.clientX - r.left) / barW));
    };
    for (const c of t.clips) lane.append(clipEl(t, ti, c));
    lanes.append(lane);
  });
  $('#playhead').style.height = (26 + song.tracks.length * 56) + 'px';
  drawPlayhead();
}
function clipEl(t, ti, c) {
  const d = el('div', 'clip' + (c.id === selClip ? ' on' : ''));
  d.dataset.clip = c.id;
  d.style.left = c.bar * barW + 'px'; d.style.width = c.len * barW - 1 + 'px';
  d.style.background = `linear-gradient(${COLOR[t.inst]}, color-mix(in srgb, ${COLOR[t.inst]} 70%, #000))`;
  d.append(el('div', 'cname', c.name));
  // mini piano roll
  const ns = c.notes.filter((n) => n.s < c.len * BPB);
  if (ns.length) {
    const lo = Math.min(...ns.map((n) => n.p)), hi = Math.max(...ns.map((n) => n.p)) + 1;
    const svgNS = 'http://www.w3.org/2000/svg';
    const svg = document.createElementNS(svgNS, 'svg');
    svg.setAttribute('viewBox', `0 0 ${c.len * BPB} ${Math.max(hi - lo, 6)}`);
    svg.setAttribute('preserveAspectRatio', 'none');
    for (const n of ns) {
      const r = document.createElementNS(svgNS, 'rect');
      r.setAttribute('x', n.s); r.setAttribute('width', Math.max(0.08, Math.min(n.d, c.len * BPB - n.s) - 0.04));
      r.setAttribute('y', hi - n.p - 1 + (Math.max(hi - lo, 6) - (hi - lo)) / 2); r.setAttribute('height', 0.8);
      r.setAttribute('fill', '#111c'); svg.append(r);
    }
    d.append(svg);
  }
  const handle = el('div', 'handle');
  d.append(handle);
  d.onpointerdown = (e) => {
    e.stopPropagation();
    const startX = e.clientX, bar0 = c.bar, len0 = c.len, resize = e.target === handle;
    // selecting redraws the lanes (this element is replaced), so the drag follows the window, and moves
    // whichever element now shows this clip
    selectTrack(ti, c.id);
    let moved = false;
    const move = (m) => {
      const db = Math.round((m.clientX - startX) / barW);
      if (resize) c.len = clamp(len0 + db, 1, 64);
      else c.bar = clamp(bar0 + db, 0, song.bars - 1);
      moved = true;
      const live = document.querySelector(`.clip[data-clip="${c.id}"]`);
      if (live) { live.style.left = c.bar * barW + 'px'; live.style.width = c.len * barW - 1 + 'px'; }
    };
    const up = () => {
      window.removeEventListener('pointermove', move); window.removeEventListener('pointerup', up); window.removeEventListener('pointercancel', up);
      if (moved) { growSong(); renderArrange(); changed(); }
    };
    window.addEventListener('pointermove', move); window.addEventListener('pointerup', up); window.addEventListener('pointercancel', up);
  };
  return d;
}
function growSong() {
  const end = Math.max(16, ...song.tracks.flatMap((t) => t.clips.map((c) => c.bar + c.len)));
  song.bars = end + 2;
}
function selectTrack(ti, clipId) {
  const sameTrack = ti === selTrack;
  selTrack = ti;
  if (clipId !== undefined) selClip = clipId;
  else if (!sameTrack) { const c = song.tracks[ti].clips[0]; selClip = c ? c.id : null; }
  selInst = song.tracks[ti].inst;
  renderArrange(); renderBrowser(); renderDock();
}
function addTrack(key, at) {
  const r = resolve(key), inst = r.inst;
  const info = engine.byId[inst];
  const n = song.tracks.filter((t) => t.name === r.name || t.name.startsWith(r.name + ' ')).length;
  const m = song.stage.mic, [fx, fy] = micFacingVec();
  const pos = at ? { x: clamp(at.x, 0.4, song.stage.room.w - 0.4), y: clamp(at.y, 0.4, song.stage.room.d - 0.4) }
    : { x: clamp(m.x + 2.5 * fx + (Math.random() - 0.5) * 2, 0.6, song.stage.room.w - 0.6), y: clamp(m.y + 2.5 * fy + (Math.random() - 0.5) * 2, 0.6, song.stage.room.d - 0.6) };
  song.tracks.push({ id: uid++, name: r.name + (n ? ' ' + (n + 1) : ''), inst, ...(r.custom ? { custom: r.custom } : {}), vol: -6, pan: 0, mute: false, solo: false, params: r.params, clips: [], pos, facing: faceMic(song.stage, pos) });
  ensureAudio(); applyMix();
  selectTrack(song.tracks.length - 1);
  addClip(song.tracks.length - 1, Math.floor(posBeat / BPB));
  const t = song.tracks[song.tracks.length - 1];
  stageIR(t, true);
  if (mainView === 'stage') selectOnStage({ type: 'track', id: t.id });
  renderStage();
  status(`Added ${r.name}. Draw notes in the piano roll.`);
}
let lastRemoved = null;
function removeTrack(t) {
  const i = song.tracks.indexOf(t); if (i < 0) return;
  song.tracks.splice(i, 1);
  const b = buses.get(t.id); if (b) { try { b.an.disconnect(); } catch (e) { /* already gone */ } buses.delete(t.id); }
  lastRemoved = { t, i };
  lineUndo.length = 0;  // Ctrl+Z now means this removal
  stageSel = null;
  selTrack = clamp(selTrack >= i ? selTrack - 1 : selTrack, 0, Math.max(0, song.tracks.length - 1));
  const c = song.tracks[selTrack] && song.tracks[selTrack].clips[0]; selClip = c ? c.id : null;
  applyMix(); renderAll(); changed(false);
  status(`Removed ${t.name}. Ctrl+Z puts it back.`);
}
function restoreTrack() {
  if (!lastRemoved) return;
  const { t, i } = lastRemoved; lastRemoved = null;
  song.tracks.splice(Math.min(i, song.tracks.length), 0, t);
  buses.delete(t.id); if (ctx) { bus(t); applyMix(); stageIR(t, true); }
  selectTrack(song.tracks.indexOf(t)); renderAll(); changed(false);
  status(`Restored ${t.name}.`);
}
function addClip(ti, bar) {
  const t = song.tracks[ti];
  const c = { id: uid++, bar: clamp(bar, 0, 200), len: 4, name: 'Clip', notes: [] };
  t.clips.push(c);
  growSong();
  selectTrack(ti, c.id);
  changed(false);
}
function deleteClip() {
  const c = clipOf(); if (!c) return;
  const t = trackOfClip(c.id);
  t.clips = t.clips.filter((x) => x.id !== c.id);
  selClip = null; renderArrange(); renderDock(); changed(false);
}
function duplicateClip() {
  const c = clipOf(); if (!c) return;
  const t = trackOfClip(c.id);
  const d = { ...c, id: uid++, bar: c.bar + c.len, notes: c.notes.map((n) => (n.x ? { ...n, x: structuredClone(n.x) } : { ...n })) };
  t.clips.push(d); growSong(); selClip = d.id; renderArrange(); renderDock(); changed();
}

// Moving the play position by dragging a playhead (arrange view or piano roll): playback pauses while
// dragging and continues from where it is dropped
let seekDrag = null;
function seekStart() { seekDrag = { was: playing }; if (playing) pause(); }
function seekTo(beat) { posBeat = clamp(Math.round(beat * 4) / 4, 0, song.bars * BPB); drawPlayhead(); if (tab === 'roll') drawRoll(); }
function seekEnd() { const was = seekDrag && seekDrag.was; seekDrag = null; if (was) play(); }
function drawPlayhead() {
  const ph = $('#playhead');
  const b = playing && ctx ? songBeatAt(ctx.currentTime) : posBeat;
  ph.style.left = (b / BPB) * barW + 'px';
  $('#lcd-pos').textContent = fmtPos(Math.max(0, b));
  $('#lcd-time').textContent = fmtTime(Math.max(0, b) * spb());
  return b;
}

// ruler: click to place the playhead, drag to set the cycle
{
  const ruler = $('#ruler');
  ruler.onpointerdown = (e) => {
    const r = ruler.getBoundingClientRect();
    const bar = (x) => clamp(Math.round((x - r.left) / barW), 0, song.bars);
    const a = bar(e.clientX);
    ruler.setPointerCapture(e.pointerId);
    let dragged = false;
    ruler.onpointermove = (m) => {
      const b = bar(m.clientX);
      if (b !== a) { dragged = true; song.loop = [Math.min(a, b), Math.max(a, b)]; loopOn = true; $('#btn-loop').classList.add('on'); renderArrange(); }
    };
    ruler.onpointerup = (m) => {
      ruler.onpointermove = null;
      if (!dragged) {
        const beat = clamp(((m.clientX - r.left) / barW) * BPB, 0, song.bars * BPB);
        const was = playing;
        if (was) pause();
        posBeat = Math.round(beat * 4) / 4;
        drawPlayhead();
        if (was) play();
      } else changed(false);
    };
  };
  const grab = document.querySelector('#playhead .ph-grab');
  grab.addEventListener('pointerdown', (e) => {
    e.preventDefault(); e.stopPropagation();
    grab.setPointerCapture(e.pointerId);
    seekStart();
    const move = (m) => {
      const sc = $('#lanes-scroll'), r = sc.getBoundingClientRect();
      if (m.clientX > r.right - 30) sc.scrollLeft += 14;  // dragged to an edge: the view scrolls along
      else if (m.clientX < r.left + 30) sc.scrollLeft -= 14;
      seekTo(((m.clientX - r.left + sc.scrollLeft) / barW) * BPB);
    };
    grab.onpointermove = move;
    grab.onpointerup = grab.onpointercancel = () => { grab.onpointermove = grab.onpointerup = grab.onpointercancel = null; seekEnd(); };
  });
  const sideways = (e) => {
    if (!e.altKey) return;
    e.preventDefault();
    $('#lanes-scroll').scrollLeft += Math.abs(e.deltaY) >= Math.abs(e.deltaX) ? e.deltaY : e.deltaX;
  };
  $('#lanes-scroll').addEventListener('wheel', sideways, { passive: false });
  $('#track-heads').addEventListener('wheel', sideways, { passive: false });
  $('#lanes-scroll').addEventListener('scroll', () => {
    $('#track-heads').scrollTop = $('#lanes-scroll').scrollTop;
    if (!follow.auto) follow.userAt = performance.now();  // the user scrolled: hold off following for a moment
    follow.auto = false;
  });
}

// ================================================================================================
// Lower zone: tabs
// ================================================================================================
let tab = 'roll';
for (const b of document.querySelectorAll('.tab')) b.onclick = () => { tab = b.dataset.tab; renderDock(); };
function renderDock() {
  for (const b of document.querySelectorAll('.tab')) b.classList.toggle('on', b.dataset.tab === tab);
  for (const v of document.querySelectorAll('.view')) v.classList.toggle('on', v.id === 'view-' + tab);
  const t = track(), c = clipOf();
  $('#dock-info').textContent = t ? `${t.name} · ${engine.byId[t.inst].name}${c && tab === 'roll' ? ` · clip “${c.name}” bars ${c.bar + 1}-${c.bar + c.len}` : ''}` : '';
  document.body.classList.remove('lines');
  if (tab === 'roll') drawRoll();
  if (tab === 'device') renderDevice();
  if (tab === 'mixer') renderMixer();
}

// ================================================================================================
// Piano roll
// ================================================================================================
// view: the window of time shown (x0 = first beat in view, span = beats across), per clip; userAt: when the
// user last scrolled it sideways (following playback waits a moment after that)
const roll = { cv: $('#roll'), keyW: 54, rowH: 13, velH: 64, barH: 10, scroll: null, sel: null, drag: null, mode: 'notes', pt: null, tool: 'select', smooth: { p: false, d: false }, lane: { p: [-250, 250], d: [0, 1] }, view: null, userAt: -1e9 };
const MIN_SPAN = 1 / 256;  // beats across at the closest zoom on a line (about 2 ms)
const ROLL_SPAN = 8 * BPB;  // a new clip shows at most 8 bars at a time
const HINTS = {
  notes: 'Click to add, drag to move, drag the right edge to lengthen, double-click to delete. Bars below: velocity.',
};
function rollMode() {
  const t = track(), expressive = t && engine.byId[t.inst].expressive;
  if (!expressive) roll.mode = 'notes';
  $('#roll-mode').hidden = !expressive;
  document.body.classList.toggle('lines', roll.mode !== 'notes' && tab === 'roll');  // the lower zone is taller while a line is edited
  $('#line-tools').hidden = !expressive || roll.mode !== 'notes';
  $('#ln-bar').hidden = $('#ln-adjust').hidden = roll.mode === 'notes';
  for (const id of ['#snap', '#newlen']) $(id).parentElement.hidden = roll.mode !== 'notes';  // only for placing notes
  for (const b of document.querySelectorAll('#roll-mode .segb')) b.classList.toggle('on', b.dataset.mode === roll.mode);
  $('#roll-hint').textContent = $('#roll-hint').title = roll.mode === 'notes' ? HINTS.notes : `${TOOLS[roll.tool].name}: ${TOOLS[roll.tool].hint} Wheel over the lane: zoom values; Ctrl+wheel: zoom time.`;
  return roll.mode;
}
for (const b of document.querySelectorAll('#roll-mode .segb')) b.onclick = () => {
  const before = roll.velH;
  roll.mode = b.dataset.mode; drawRoll();
  if (roll.scroll && roll.velH !== before) { roll.scroll.top += (roll.velH - before) / 2 / roll.rowH; drawRoll(); }  // the lane's height changed: keep the same notes in the middle
};
// ---- The two lines a note can carry ----
// note.x = { p: pitch points [[beat, cents], ...], d: dynamics points [[beat, level 0..1], ...],
//            sp, sd: 1 where that line is smooth (a monotone cubic) rather than straight between points,
//            v: vibrato { depth (cents), rate (Hz), delay, fade (seconds) } on top of the pitch points }
// Points are kept as typed or drawn (double precision) and reach the engine unrounded.
const LINES = {
  p: { mode: 'pitch', hard: [-1200, 1200], view: [-250, 250], per: 1, unit: 'cents', gap: 0.1, low: 'Lowest', high: 'Highest', name: 'pitch line', flat: () => 0, key: 'audphys-studio-pitch' },
  d: { mode: 'dyn', hard: [0, 1], view: [0, 1], per: 100, unit: '%', gap: 0.001, low: 'Quietest', high: 'Loudest', name: 'dynamics line', flat: (n) => n.v, key: 'audphys-studio-dynamics' },
};
// The mouse's tools in the line modes, each with its own cursor
const TOOLS = {
  select: { name: 'Select', hint: 'click a note or a point; drag a point to move it (Shift: finer).', icon: (c) => `<path fill="${c}" d="M6 3v16l4.2-3.9 2.7 6 2.6-1.2-2.7-5.8H18.5z"/>` },
  point: { name: 'Point', hint: 'click in the lane to place a point; keep holding to adjust it. Esc: back to Select.', icon: (c) => `<path fill="none" stroke="${c}" stroke-width="2" d="M10 1v5M10 14v5M1 10h5M14 10h5M20 16v7M16.500 19.500h7"/><circle cx="10" cy="10" r="2.500" fill="${c}"/>` },
  draw: { name: 'Draw', hint: 'drag in the lane, or over a note on the pitch line, to draw freehand. Esc: back to Select.', icon: (c) => `<path fill="${c}" d="M3 21l1.200-5L15.500 4.700l3.800 3.800L8 19.800zM16.800 3.400l1.200-1.200a1.400 1.400 0 0 1 2 0l1.800 1.800a1.400 1.400 0 0 1 0 2l-1.200 1.200z"/>` },
};
const toolCursor = (id, x, y) => `url("data:image/svg+xml,${encodeURIComponent(`<svg xmlns="http://www.w3.org/2000/svg" width="24" height="24" viewBox="0 0 24 24"><g stroke="#000" stroke-width="5" stroke-linejoin="round" opacity=".7">${TOOLS[id].icon('#000').replace(/stroke-width="2"/, 'stroke-width="5"')}</g>${TOOLS[id].icon('#fff')}</svg>`)}") ${x} ${y}, crosshair`;
const CURSORS = { point: toolCursor('point', 10, 10), draw: toolCursor('draw', 3, 21) };
const lineKind = () => (roll.mode === 'pitch' ? 'p' : roll.mode === 'dyn' ? 'd' : null);
const tidy = (v) => +v.toFixed(12);  // stored without floating-point dust
const shown = (v) => String(+v.toFixed(8));
// What the lines' tools act on: the selected note, or every note of the clip when none is selected
function lineTargets() {
  const c = clipOf(); if (!c) return [];
  return roll.sel && c.notes.includes(roll.sel) ? [roll.sel] : c.notes;
}
const targetName = (which) => (which.length === 1 ? 'the selected note' : `all ${which.length} notes of the clip`);
const ptsOf = (n, k) => (n.x && n.x[k]) || [];
function setLine(n, k, value) {
  const x = { ...n.x };
  if (value && (k === 'v' ? value.depth : value.length)) { if (k !== 'v' && !x[k] && roll.smooth[k]) x[SMOOTH[k]] = 1; x[k] = value; }
  else { delete x[k]; delete x[SMOOTH[k]]; }
  if (x.p || x.d || x.v) n.x = x; else delete n.x;
}
function setSmooth(n, k, on) { if (!ptsOf(n, k).length) return; const x = { ...n.x }; if (on) x[SMOOTH[k]] = 1; else delete x[SMOOTH[k]]; n.x = x; }
// Ctrl+Z for the lines: each entry is the clip's lines as they were before one edit
const lineUndo = [];
const linesOf = (c) => c.notes.map((n) => [n, n.x ? JSON.stringify(n.x) : null]);
function rememberLines() { const c = clipOf(); if (c) { lineUndo.push({ c, was: linesOf(c) }); if (lineUndo.length > 50) lineUndo.shift(); } }
function undoLines() {
  while (lineUndo.length) {
    const { c, was } = lineUndo.pop();
    if (!song.tracks.some((t) => t.clips.includes(c))) continue;  // from a clip or project no longer open
    const diff = was.filter(([n, x]) => c.notes.includes(n) && (n.x ? JSON.stringify(n.x) : null) !== x);
    if (!diff.length) continue;
    for (const [n, x] of diff) if (x) n.x = JSON.parse(x); else delete n.x;
    roll.pt = null;
    linesEdited('Undid the last change to the lines.');
    return true;
  }
  return false;
}
function linesEdited(msg) { drawRoll(); renderArrange(); changed(); if (msg) status(msg); }

// Presets. A shape is a few points [position, value]; `from` says what a position means:
//   'note'   part of the note's length, 0..1: the shape stretches with the note
//   'start'  seconds after the note's start   'end'  seconds before its end: these keep their speed
// A pitch preset can also carry vibrato (v). Saved presets are kept beside the custom instruments; one
// saved under a built-in name replaces it until it is reset.
const BUILTIN = {
  p: [
    { name: 'Vibrato', from: 'note', pts: [], v: { depth: 16, rate: 5.4, delay: 0.35, fade: 0.35 } },
    { name: 'Wide vibrato', from: 'note', pts: [], v: { depth: 40, rate: 5, delay: 0.2, fade: 0.4 } },
    { name: 'Slide in', from: 'start', pts: [[0, -100], [0.14, 0]] },
    { name: 'Slide down in', from: 'start', pts: [[0, 100], [0.14, 0]] },
    { name: 'Scoop', from: 'start', pts: [[0, -40], [0.07, -35], [0.22, 0]] },
    { name: 'Bend up', from: 'note', pts: [[0, 0], [0.3, 0], [0.55, 200], [1, 200]] },
    { name: 'Bend and back', from: 'note', pts: [[0, 0], [0.3, 0], [0.5, 100], [0.7, 0], [1, 0]] },
    { name: 'Fall off', from: 'end', pts: [[0.3, 0], [0, -200]] },
  ],
  d: [
    { name: 'Crescendo', from: 'note', pts: [[0, 0.3], [1, 0.9]] },
    { name: 'Diminuendo', from: 'note', pts: [[0, 0.9], [1, 0.3]] },
    { name: 'Swell', from: 'note', pts: [[0, 0.35], [0.55, 0.85], [1, 0.45]] },
    { name: 'Accent', from: 'note', pts: [[0, 0.95], [0.1, 0.9], [0.3, 0.5], [1, 0.45]] },
    { name: 'Drop and build', from: 'note', pts: [[0, 0.9], [0.15, 0.3], [1, 0.85]] },
    { name: 'Soft start', from: 'note', pts: [[0, 0.15], [0.35, 0.7], [1, 0.7]] },
    { name: 'Fade out', from: 'note', pts: [[0, 0.75], [0.5, 0.6], [1, 0.1]] },
  ],
};
const lineSaved = { p: [], d: [] }, lineLast = { p: '', d: '' };
let lineForm = false, lineSig = null, lineSlide = null;
function loadLinePresets() {
  for (const k of ['p', 'd']) {
    try { lineSaved[k] = JSON.parse(store.get(LINES[k].key) || '[]').filter((p) => p && typeof p.name === 'string' && Array.isArray(p.pts) && (p.pts.length || p.v)); } catch (e) { lineSaved[k] = []; }
  }
}
const isBuiltin = (k, name) => BUILTIN[k].some((p) => p.name === name);
const linePresets = (k) => [...BUILTIN[k].map((p) => lineSaved[k].find((q) => q.name === p.name) || p), ...lineSaved[k].filter((p) => !isBuiltin(k, p.name))];
function storePresets(k) { store.set(LINES[k].key, JSON.stringify(lineSaved[k])); lineSig = null; }
// A preset's points on a note of d beats. A shape in seconds that is too long for the note is squeezed into 80% of it
function placeShape(preset, d, spb) {
  const { from, pts } = preset;
  if (from !== 'start' && from !== 'end') return pts.map(([f, v]) => [tidy(f * d), v]);
  const longest = Math.max(1e-9, ...pts.map((q) => q[0])), squeeze = Math.min(1, 0.8 * d * spb / longest);
  return pts.map(([s, v]) => [tidy(from === 'start' ? s * squeeze / spb : d - s * squeeze / spb), v]);
}
function applyLinePreset(k, preset) {
  const which = lineTargets(), spb = 60 / song.tempo; if (!preset || !which.length) return;
  rememberLines();
  for (const n of which) {
    if (preset.pts.length) { setLine(n, k, placeShape(preset, n.d, spb)); if (preset.smooth != null) setSmooth(n, k, preset.smooth); }
    const dur = n.d * spb;
    if (preset.v && (which.length === 1 || dur >= 0.5)) setLine(n, 'v', { ...preset.v, delay: tidy(Math.min(preset.v.delay, Math.round(300 * dur) / 1000)) });  // over a clip, short notes stay plain
  }
  lineLast[k] = preset.name; roll.pt = null;
  if (roll.mode !== 'notes') showValues(k, which.flatMap((n) => ptsOf(n, k).map((q) => q[1])));
  linesEdited(`${preset.name} on ${targetName(which)}. Ctrl+Z undoes it.`);
}
function savePreset(k, name, from, n) {
  name = name.trim().slice(0, 24); if (!name) return;
  const same = linePresets(k).find((p) => p.name.toLowerCase() === name.toLowerCase()), spb = 60 / song.tempo;
  if (same) name = same.name;
  const line = ptsOf(n, k), pts = line.filter(([b]) => b <= n.d);
  if (line.some(([b]) => b > n.d)) pts.push([n.d, lineAt(line, n.d)]);
  const p = { name, from, pts: pts.map(([b, v]) => [tidy(from === 'start' ? b * spb : from === 'end' ? (n.d - b) * spb : b / n.d), v]) };
  if (line.length) p.smooth = !!n.x[SMOOTH[k]];
  if (k === 'p' && n.x && n.x.v) p.v = { ...n.x.v };
  const at = lineSaved[k].findIndex((q) => q.name === name);
  if (at >= 0) lineSaved[k][at] = p; else lineSaved[k].push(p);
  lineLast[k] = name; lineForm = false; storePresets(k); drawRoll();
  status(same ? `Updated the preset ${name}. Notes already using it keep their lines.` : `Saved the preset ${name}.`);
}
// The lowest and highest value among the targets' lines
function lineRange(k, which) {
  let lo = Infinity, hi = -Infinity;
  for (const n of which) for (const [, v] of ptsOf(n, k)) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
  return lo <= hi ? [lo, hi] : null;
}
// Lowest and highest: the lines are stretched between the new values, keeping their shapes
function stretchLines(k, end, v) {
  if (!lineSlide) {
    const which = lineTargets(), range = lineRange(k, which); if (!range) return;
    rememberLines();
    lineSlide = { range, was: which.filter((n) => ptsOf(n, k).length).map((n) => [n, n.x[k]]) };
  }
  const [lo, hi] = lineSlide.range, { gap, hard } = LINES[k], flat = hi - lo < 1e-9;
  const to = end === 'lo' ? [Math.min(v, hi - gap), hi] : [lo, Math.max(v, lo + gap)];
  for (const [n, pts] of lineSlide.was) setLine(n, k, pts.map(([b, q]) => [b, tidy(clamp(flat ? v : to[0] + (q - lo) / (hi - lo) * (to[1] - to[0]), ...hard))]));
  drawRoll();
}
const VIB = [['depth', '±', 'cents', 1, 16, 1200], ['rate', '', 'Hz', 1, 5.4, 50], ['delay', 'after', 'ms', 1000, 0.2, 60], ['fade', 'ease', 'ms', 1000, 0.35, 60]];
function setVibrato(key, value) {
  const which = lineTargets(), some = which.filter((n) => n.x && n.x.v), start = Object.fromEntries(VIB.map((q) => [q[0], q[4]]));
  rememberLines();
  for (const n of some.length ? some : which) setLine(n, 'v', { ...start, ...(n.x && n.x.v), [key]: value });
  linesEdited(`Vibrato on ${targetName(some.length ? some : which)}.`);
}
// The part of the value range the lane shows, widened when needed to hold these values
function showValues(k, values) {
  const V = roll.lane[k]; if (!values.length) return;
  const lo = Math.min(...values), hi = Math.max(...values), pad = 0.08 * (Math.max(hi, V[1]) - Math.min(lo, V[0]));
  roll.lane[k] = [lo < V[0] ? Math.max(LINES[k].hard[0], lo - pad) : V[0], hi > V[1] ? Math.min(LINES[k].hard[1], hi + pad) : V[1]];
}
function fitLane() {
  const k = lineKind(); if (!k) return;
  const which = lineTargets(), wave = k === 'p' ? Math.max(0, ...which.map((n) => (n.x && n.x.v ? n.x.v.depth : 0))) : 0;
  let r = lineRange(k, which); if (wave) r = r ? [r[0] - wave, r[1] + wave] : [-wave, wave];
  if (!r) roll.lane[k] = [...LINES[k].view];
  else {
    const pad = Math.max((r[1] - r[0]) * 0.12, LINES[k].gap * 5);
    roll.lane[k] = [Math.max(LINES[k].hard[0], r[0] - pad), Math.min(LINES[k].hard[1], r[1] + pad)];
  }
  if (roll.sel && roll.view) { roll.view.span = roll.sel.d * 1.15; roll.view.x0 = roll.sel.s - roll.sel.d * 0.05; roll.userAt = performance.now(); }
  drawRoll();
}
function presetIcon(k, p) {
  const at = p.from === 'start' || p.from === 'end' ? placeShape(p, 0.4, 1).map(([b, v]) => [b / 0.4, v]) : p.pts;
  let all = at.length ? [[0, at[0][1]], ...at, [1, at[at.length - 1][1]]] : [];
  if (p.v && !at.length) for (let i = 0; i <= 28; i++) all.push([i / 28, (i < 6 ? 0 : 1) * p.v.depth / 40 * Math.sin((i - 6) * p.v.rate / 5)]);
  const lo = k === 'd' ? 0 : Math.min(p.pts.length ? 0 : -1, ...all.map((q) => q[1])), hi = k === 'd' ? 1 : Math.max(p.pts.length ? 0 : 1, ...all.map((q) => q[1]));
  const s = el('span', 'ln-icon');
  s.innerHTML = `<svg width="30" height="16" aria-hidden="true"><polyline points="${all.map(([f, v]) => `${(1 + 28 * f).toFixed(1)},${(14 - 12 * (v - lo) / (hi - lo || 1)).toFixed(1)}`).join(' ')}"/></svg>`;
  return s;
}
function numIn(label, max, commit) {
  const i = el('input', 'num-in'); i.type = 'number'; i.step = 'any'; i.setAttribute('aria-label', label); i.title = label;
  i.onchange = () => { const v = parseFloat(i.value); if (Number.isFinite(v)) commit(v); else drawRoll(); };
  i.onkeydown = (e) => { if (e.key === 'Enter' || e.key === 'Escape') i.blur(); };
  return i;
}
const show = (input, text) => { if (document.activeElement !== input && input.value !== text) input.value = text; };
// The bars above the roll in the two line modes. Rebuilt when what they offer changes; the values follow the lines
function lineBar() {
  const k = lineKind(), K = LINES[k], c = clipOf(), which = lineTargets(), one = !!c && !!roll.sel && c.notes.includes(roll.sel);
  const range = lineRange(k, which), vib = k === 'p' ? which.filter((n) => n.x && n.x.v) : [];
  const canSave = one && (ptsOf(roll.sel, k).length > 0 || vib.length > 0), box = $('#ln-bar'), adjust = $('#ln-adjust');
  if (!canSave) lineForm = false;
  const sig = [k, one, which.length, lineForm].join('|');
  if (sig !== lineSig) {
    lineSig = sig; box.innerHTML = adjust.innerHTML = '';
    const seg = el('div', 'seg');
    const s1 = el('button', 'segb' + (one ? ' on' : ''), 'Selected note'), s2 = el('button', 'segb' + (one ? '' : ' on'), `Clip${c ? ` (${c.notes.length})` : ''}`);
    s1.disabled = !one; s1.title = one ? '' : 'Click a note to select it';
    s2.title = 'Every note of the clip'; s2.onclick = () => { roll.sel = null; drawRoll(); };
    seg.append(s1, s2); seg.setAttribute('aria-label', 'What the presets change');
    const list = el('div', 'ln-list');
    linePresets(k).forEach((p, i) => {
      const saved = lineSaved[k].includes(p), chip = el('span', 'ln-chip');
      const b = el('button', 'sbtn'); b.append(presetIcon(k, p), el('span', null, p.name)); b.disabled = !which.length;
      b.title = i < 9 ? `Key ${i + 1}` : p.name; b.onclick = () => applyLinePreset(k, p);
      chip.append(b);
      if (saved) {
        const back = isBuiltin(k, p.name), x = el('button', 'sbtn ln-x', back ? '↺' : '×');
        x.title = back ? `Reset ${p.name} to its original shape` : `Delete ${p.name}`; x.setAttribute('aria-label', x.title);
        x.onclick = () => { lineSaved[k] = lineSaved[k].filter((q) => q !== p); storePresets(k); drawRoll(); status(back ? `${p.name} is back to its original shape.` : `Deleted the preset ${p.name}. Notes using it keep their lines.`); };
        chip.append(x);
      }
      list.append(chip);
    });
    const clear = el('button', 'sbtn', 'Clear'); clear.id = 'ln-clear'; clear.title = k === 'p' ? 'Remove the pitch line and the vibrato' : 'Remove the dynamics line: the note plays at its velocity';
    clear.onclick = () => { const w = lineTargets(); rememberLines(); for (const n of w) { setLine(n, k, null); if (k === 'p') setLine(n, 'v', null); } roll.pt = null; linesEdited(`Cleared the ${K.name} on ${targetName(w)}.`); };
    const fit = el('button', 'sbtn', 'Fit'); fit.title = 'Zoom to the selected note and the values of its line'; fit.onclick = fitLane;
    list.append(clear, fit);
    const join = el('div', 'seg'); join.id = 'ln-join'; join.setAttribute('aria-label', 'How the points are joined');
    for (const [on, label, tip] of [[false, 'Straight', 'Straight lines between the points'], [true, 'Smooth', 'A curve through the same points that never overshoots them (monotone cubic); the straight line stays visible, dotted']]) {
      const b = el('button', 'segb', label); b.title = tip; b.dataset.smooth = on ? '1' : '';
      b.onclick = () => {
        const w = lineTargets().filter((n) => ptsOf(n, k).length);
        roll.smooth[k] = on; rememberLines(); for (const n of w) setSmooth(n, k, on);
        linesEdited(w.length ? `${label} ${K.name} on ${targetName(w)}.` : `New lines will be ${label.toLowerCase()}.`);
      };
      join.append(b);
    }
    list.append(join);
    if (lineForm) {
      const n = roll.sel, name = el('input', 'text-in'); name.value = lineLast[k]; name.placeholder = 'Preset name'; name.maxLength = 24; name.setAttribute('aria-label', 'Preset name');
      const from = el('select', 'text-in'); from.setAttribute('aria-label', 'How the preset fits other notes');
      for (const [v, t] of [['note', 'Stretches with the note'], ['start', 'Fixed time from the start'], ['end', 'Fixed time from the end']]) { const o = el('option', null, t); o.value = v; from.append(o); }
      const last = linePresets(k).find((p) => p.name === lineLast[k]); if (last && last.from) from.value = last.from;
      const ok = el('button', 'sbtn'), no = el('button', 'sbtn', 'Cancel');
      const word = () => { ok.textContent = linePresets(k).some((p) => p.name.toLowerCase() === name.value.trim().toLowerCase()) ? 'Update' : 'Save'; ok.disabled = !name.value.trim(); };
      name.oninput = word; word();
      ok.onclick = () => savePreset(k, name.value, from.value, n);
      no.onclick = () => { lineForm = false; drawRoll(); };
      name.onkeydown = (e) => { if (e.key === 'Enter') ok.click(); if (e.key === 'Escape') no.click(); };
      adjust.append(name, from, ok, no);
      requestAnimationFrame(() => { name.focus(); name.select(); });
    } else {
      for (const [end, label] of [['lo', K.low], ['hi', K.high]]) {
        const g = el('span', 'ln-field'), r = el('input'); g.append(el('span', null, label), r);
        r.type = 'range'; r.dataset.end = end; r.setAttribute('aria-label', label);
        r.oninput = () => stretchLines(k, end, r.value / K.per);
        r.onchange = () => { lineSlide = null; r.blur(); linesEdited(); };
        const i = numIn(`${label}, ${K.unit}`, 0, (v) => { lineSlide = null; stretchLines(k, end, clamp(v / K.per, ...K.hard)); lineSlide = null; showValues(k, (lineRange(k, lineTargets()) || [])); linesEdited(); });
        i.dataset.num = end; g.append(i, el('span', null, K.unit)); adjust.append(g);
      }
      if (k === 'p') {
        const g = el('span', 'ln-field'); g.append(el('span', null, 'Vibrato'));
        for (const [key, before, unit, per, , max] of VIB) {
          if (before) g.append(el('span', null, before));
          const i = numIn(`Vibrato ${key}, ${unit}`, max, (v) => setVibrato(key, clamp(v / per, key === 'rate' ? 0.1 : 0, max))); i.dataset.vib = key;
          g.append(i, el('span', null, unit));
        }
        adjust.append(g);
      }
      const sv = el('button', 'sbtn', 'Save as preset…'); sv.id = 'ln-save';
      sv.onclick = () => { lineForm = true; drawRoll(); };
      adjust.append(sv);
    }
    const tools = el('div', 'seg'); tools.id = 'ln-tools'; tools.setAttribute('aria-label', 'What the mouse does');
    for (const [id, t] of Object.entries(TOOLS)) {
      const b = el('button', 'segb'); b.dataset.tool = id; b.title = `${t.name}: ${t.hint}`; b.setAttribute('aria-label', t.name);
      b.innerHTML = `<svg width="18" height="18" viewBox="0 0 24 24" aria-hidden="true">${t.icon('currentColor')}</svg>`;
      b.onclick = () => { roll.tool = id; drawRoll(); status(`${t.name}: ${t.hint}`); };
      tools.append(b);
    }
    box.append(tools, seg, list);
  }
  for (const b of document.querySelectorAll('#ln-tools .segb')) { const on = b.dataset.tool === roll.tool; b.classList.toggle('on', on); b.setAttribute('aria-pressed', on); }
  $('#ln-clear').disabled = !range && !vib.length;
  const drawn = which.filter((n) => ptsOf(n, k).length), soft = drawn.filter((n) => n.x[SMOOTH[k]]).length;
  for (const b of document.querySelectorAll('#ln-join .segb')) b.classList.toggle('on', b.dataset.smooth ? (drawn.length ? soft === drawn.length : roll.smooth[k]) : (drawn.length ? soft === 0 : !roll.smooth[k]));  // neither: a mixture
  if (lineForm) return;
  const sv = $('#ln-save'); sv.disabled = !canSave; sv.title = canSave ? "Keep this note's shape; saving under an existing name updates that preset" : `Select a note that has a ${K.name}`;
  const wide = k === 'd' ? [0, 100] : range && (range[0] < -200 || range[1] > 200) ? [-1200, 1200] : [-200, 200];
  for (const r of adjust.querySelectorAll('input[type=range]')) {
    r.disabled = !range;
    if (lineSlide && document.activeElement === r) continue;
    r.min = wide[0]; r.max = wide[1]; r.step = 1;
    r.value = range ? K.per * range[r.dataset.end === 'lo' ? 0 : 1] : 0;
  }
  for (const i of adjust.querySelectorAll('[data-num]')) { i.disabled = !range; show(i, range ? shown(K.per * range[i.dataset.num === 'lo' ? 0 : 1]) : ''); }
  for (const i of adjust.querySelectorAll('[data-vib]')) {
    const per = VIB.find((q) => q[0] === i.dataset.vib)[3], v = vib.map((n) => n.x.v[i.dataset.vib]), mixed = v.some((q) => q !== v[0]);
    i.disabled = !which.length; i.placeholder = mixed ? 'mixed' : 'off'; show(i, v.length && !mixed ? shown(per * v[0]) : '');
  }
}
// The selected point, typed exactly: its time from the note's start and its value. roll.pt = { n, k, i }
function pointNow() {
  const p = roll.pt;
  return p && tab === 'roll' && p.k === lineKind() && p.n === roll.sel && clipOf() && clipOf().notes.includes(p.n) && ptsOf(p.n, p.k)[p.i] ? p : null;
}
function pointBounds(p) { const pts = ptsOf(p.n, p.k); return [p.i ? pts[p.i - 1][0] : 0, pts[p.i + 1] ? Math.min(p.n.d, pts[p.i + 1][0]) : p.n.d]; }
function placePoint(p, b, v) {
  const lim = pointBounds(p), at = [tidy(clamp(b, ...lim)), tidy(clamp(v, ...LINES[p.k].hard))];
  setLine(p.n, p.k, ptsOf(p.n, p.k).map((q, i) => (i === p.i ? at : q)));
  return at;
}
function typePoint(b, v) {
  const p = pointNow(); if (!p) return;
  const [b0, v0] = p.n.x[p.k][p.i];
  rememberLines();
  const at = placePoint(p, b ?? b0, v ?? v0);
  showValues(p.k, [at[1]]);
  linesEdited(b != null && Math.abs(at[0] - b) > 1e-8 ? 'A point stays between its neighbours and inside the note.' : v != null && Math.abs(at[1] - v) > 1e-8 ? `A ${LINES[p.k].name} goes from ${LINES[p.k].per * LINES[p.k].hard[0]} to ${LINES[p.k].per * LINES[p.k].hard[1]} ${LINES[p.k].unit}.` : null);
}
function deletePoint(p) {
  rememberLines();
  setLine(p.n, p.k, ptsOf(p.n, p.k).filter((q, i) => i !== p.i));
  roll.pt = null; linesEdited();
}
$('#pt-remove').onclick = () => { const p = pointNow(); if (p) deletePoint(p); };
const timeUnit = () => ($('#pt-unit').value === 'ms' ? 60000 / song.tempo : 1);  // per beat
function pointBar() {
  const p = pointNow(), box = $('#pt-edit'); box.hidden = !p; if (!p) return;
  const [b, v] = p.n.x[p.k][p.i];
  show($('#pt-time'), shown(b * timeUnit())); show($('#pt-value'), shown(v * LINES[p.k].per));
  $('#pt-value-unit').textContent = LINES[p.k].unit;
  $('#pt-name').textContent = `Point ${p.i + 1} of ${p.n.x[p.k].length}`;
}
$('#pt-time').onchange = (e) => { const v = parseFloat(e.target.value); if (Number.isFinite(v)) typePoint(v / timeUnit(), null); e.target.blur(); drawRoll(); };
$('#pt-value').onchange = (e) => { const v = parseFloat(e.target.value), p = pointNow(); if (Number.isFinite(v) && p) typePoint(null, v / LINES[p.k].per); e.target.blur(); drawRoll(); };
for (const id of ['#pt-time', '#pt-value']) $(id).onkeydown = (e) => { if (e.key === 'Enter' || e.key === 'Escape') e.target.blur(); };
$('#pt-unit').onchange = (e) => { e.target.blur(); drawRoll(); };
for (const b of document.querySelectorAll('#line-tools .sbtn')) b.onclick = () => {
  const which = lineTargets(); if (!which.length) return;
  if (b.dataset.line) { applyLinePreset(b.dataset.line, linePresets(b.dataset.line).find((p) => p.name === b.textContent)); return; }
  rememberLines(); for (const n of which) delete n.x;
  linesEdited(`Cleared the lines on ${targetName(which)}.`);
};
// Keys in the line modes: 1-9 presets; with a point selected, arrows nudge it (Shift: a tenth) and Delete removes it
function lineKeys(e) {
  const k = tab === 'roll' ? lineKind() : null; if (!k || e.ctrlKey || e.metaKey || e.altKey) return false;
  if (/^[1-9]$/.test(e.key)) { const p = linePresets(k)[e.key - 1]; if (p) applyLinePreset(k, p); return true; }
  if (e.key === 'Escape' && roll.tool !== 'select') { roll.tool = 'select'; drawRoll(); status(`Select: ${TOOLS.select.hint}`); return true; }
  const p = pointNow(); if (!p) return false;
  if (e.key === 'Delete' || e.key === 'Backspace') { deletePoint(p); return true; }
  const to = { ArrowUp: [0, 1], ArrowDown: [0, -1], ArrowRight: [1, 0], ArrowLeft: [-1, 0] }[e.key]; if (!to) return false;
  const [b, v] = p.n.x[k][p.i], f = e.shiftKey ? 0.1 : 1;
  typePoint(to[0] ? b + to[0] * f * 0.001 * song.tempo / 60 : null, to[1] ? v + to[1] * f / LINES[k].per : null);  // 1 ms, 1 cent, 1%
  return true;
}
// A line's value at beat b of a note (flat past both ends)
function lineAt(pts, b) {
  if (!pts || !pts.length) return null;
  if (b <= pts[0][0]) return pts[0][1];
  for (let k = 1; k < pts.length; k++) if (b <= pts[k][0]) { const [a0, v0] = pts[k - 1], [a1, v1] = pts[k]; return a1 > a0 ? v0 + (v1 - v0) * (b - a0) / (a1 - a0) : v1; }
  return pts[pts.length - 1][1];
}
// A smooth line: a monotone cubic (Fritsch and Carlson's condition, with the slopes of PCHIP) through the same
// points. It passes through every point, never leaves the range between two neighbours, and moving a point
// changes only the stretches near it. Where the line starts or ends inside the note it meets the flat
// part beside it with no slope, so a slide eases into its note. Two points at one time stay a jump.
const slopeCache = new WeakMap();  // lines are replaced, never changed in place
function slopesOf(pts, d) {
  const kept = slopeCache.get(pts); if (kept && kept.d === d) return kept.m;
  const m = pts.map(() => [0, 0]);  // at each point: the slope arriving and leaving
  const edge = (h0, h1, s0, s1) => {  // one-sided, from the two nearest stretches
    const e = ((2 * h0 + h1) * s0 - h0 * s1) / (h0 + h1);
    return e * s0 <= 0 ? 0 : s0 * s1 <= 0 && Math.abs(e) > 3 * Math.abs(s0) ? 3 * s0 : e;
  };
  for (let a = 0, z; a < pts.length; a = z + 1) {
    for (z = a; z + 1 < pts.length && pts[z + 1][0] - pts[z][0] > 1e-9; z++);  // a stretch without jumps: a..z
    if (z === a) continue;
    const h = (i) => pts[i + 1][0] - pts[i][0], s = (i) => (pts[i + 1][1] - pts[i][1]) / h(i);
    for (let i = a + 1; i < z; i++) {
      const s0 = s(i - 1), s1 = s(i), w0 = 2 * h(i) + h(i - 1), w1 = h(i) + 2 * h(i - 1);
      m[i][0] = m[i][1] = s0 * s1 <= 0 ? 0 : (w0 + w1) / (w0 / s0 + w1 / s1);
    }
    m[a][1] = a === 0 && pts[0][0] > 1e-9 ? 0 : z - a === 1 ? s(a) : edge(h(a), h(a + 1), s(a), s(a + 1));
    m[z][0] = z === pts.length - 1 && pts[z][0] < d - 1e-9 ? 0 : z - a === 1 ? s(a) : edge(h(z - 1), h(z - 2), s(z - 1), s(z - 2));
  }
  slopeCache.set(pts, { d, m });
  return m;
}
function smoothAt(pts, b, d) {
  if (!pts || !pts.length) return null;
  if (b <= pts[0][0]) return pts[0][1];
  let lo = 0, hi = pts.length - 1; if (b > pts[hi][0]) return pts[hi][1];
  while (hi - lo > 1) { const k = (lo + hi) >> 1; if (pts[k][0] < b) lo = k; else hi = k; }  // the first point at or after b
  const [b0, v0] = pts[lo], [b1, v1] = pts[hi], h = b1 - b0; if (h <= 1e-9) return v1;
  const m = slopesOf(pts, d), t = (b - b0) / h, u = 1 - t;
  const v = v0 * (1 + 2 * t) * u * u + m[lo][1] * h * t * u * u + v1 * t * t * (3 - 2 * t) - m[hi][0] * h * t * t * u;
  return clamp(v, Math.min(v0, v1), Math.max(v0, v1));  // (rounding only)
}
// The value of a note's line k ('p' or 'd') at beat b, straight or smooth; null without a line
const SMOOTH = { p: 'sp', d: 'sd' };
const lineValue = (x, k, b, d) => (x[SMOOTH[k]] ? smoothAt(x[k], b, d) : lineAt(x[k], b));
// Freehand: replace the stretch of the line between the last point drawn and this one
function drawInto(pts, from, b, v) {
  const lo = Math.min(from ?? b, b), hi = Math.max(from ?? b, b);
  const keep = pts.filter(([q]) => q < lo - 1e-9 || q > hi + 1e-9);
  if (from != null && from !== b) keep.push([from, lineAt(pts, from) ?? v]);
  keep.push([b, v]);
  keep.sort((x, y) => x[0] - y[0]);
  return keep;
}
// A drawn line reduced to the few points that keep it within tol, so that it can be adjusted by its points
function simplify(pts, tol) {
  if (pts.length < 3) return pts;
  const [a, b] = [pts[0], pts[pts.length - 1]];
  let worst = 0, at = 0;
  for (let k = 1; k < pts.length - 1; k++) {
    const e = Math.abs(pts[k][1] - lineAt([a, b], pts[k][0]));
    if (e > worst) { worst = e; at = k; }
  }
  return worst <= tol ? [a, b] : [...simplify(pts.slice(0, at + 1), tol).slice(0, -1), ...simplify(pts.slice(at), tol)];
}
// The points of a note's line that show and can be dragged: always on the selected note, on others where there is room
const lineHandles = (G, n) => { const q = ptsOf(n, G.k); return n === roll.sel || n.d * G.pxb >= 12 * q.length ? q : []; };
function rollGeom() {
  const cv = roll.cv, r = cv.getBoundingClientRect();
  const t = track(), c = clipOf();
  const info = engine.byId[t.inst];
  const beats = c ? c.len * BPB : 16;
  if (!roll.view || roll.view.clip !== (c && c.id)) roll.view = { clip: c && c.id, x0: 0, span: Math.min(beats, ROLL_SPAN) };
  const V = roll.view;
  V.span = clamp(V.span, roll.mode === 'notes' ? Math.min(beats, BPB) : MIN_SPAN, beats);
  V.x0 = clamp(V.x0, 0, Math.max(0, beats - V.span));
  const barH = V.span < beats - 1e-9 ? roll.barH : 0;  // the scrollbar along the bottom, when the clip is wider than the view
  const k = lineKind();
  roll.velH = Math.round(k ? clamp(r.height * 0.55, 70, 200) : clamp(r.height * 0.22, 40, 64));
  const gridH = r.height - roll.velH - barH;
  const rows = info.highest - info.lowest + 1;
  roll.rowH = t.inst === 'hihat' ? clamp(Math.floor(gridH / rows), 13, 32) : 13;  // the hi-hat has only five rows
  if (roll.scroll == null || roll.scroll.inst !== t.inst) {
    // centre the notes in view
    const ns = c && c.notes.length ? c.notes.map((n) => n.p) : [Math.round((info.lowest + info.highest) / 2)];
    const mid = (Math.min(...ns) + Math.max(...ns)) / 2;
    roll.scroll = { inst: t.inst, top: clamp(info.highest - mid - gridH / roll.rowH / 2, 0, Math.max(0, rows - gridH / roll.rowH)) };
  }
  roll.scroll.top = clamp(roll.scroll.top, 0, Math.max(0, rows - gridH / roll.rowH));
  const pxb = (r.width - roll.keyW) / V.span, x0 = V.x0;
  // the lane: values lo..hi of the line being edited (velocity: 0..1)
  const [lo, hi] = k ? roll.lane[k] : [0, 1], base = gridH + roll.velH - (k ? 7 : 4), tall = roll.velH - (k ? 14 : 10), perPx = (hi - lo) / tall;
  return { k, lo, hi, perPx, laneY: (v) => base - (v - lo) / perPx, laneV: (y) => lo + (base - y) * perPx,
    W: r.width, H: r.height, gridH, barH, barY: r.height - barH, info, c, t, beats, pxb, x0, span: V.span, top: roll.scroll.top,
    yOf: (p) => (info.highest - p - roll.scroll.top) * roll.rowH, pOf: (y) => Math.floor(info.highest - roll.scroll.top - y / roll.rowH + 1),
    xOf: (b) => roll.keyW + (b - x0) * pxb, bOf: (x) => (x - roll.keyW) / pxb + x0 };
}
// ---- Hi-hat: the selected stroke is closed or open (the keys' names stand on the piano roll's keyboard). An
// opened one lasts until the next stroke on the hi-hat, at most a bar, since the foot closes it when it ends.
const HAT_KEYS = { 42: 'Closed', 43: 'Loose', 44: 'Pedal', 45: 'Half', 46: 'Open' };
const HAT_FOOT = 7;  // the Foot switch among the hi-hat's controls: 0 by key, 1 closed, 2 open
function hatTools() {
  const t = track(), box = $('#hat-tools'), c = clipOf();
  box.hidden = t.inst !== 'hihat';
  if (box.hidden) return;
  const n = c && c.notes.includes(roll.sel) ? roll.sel : null, foot = Math.round(t.params[HAT_FOOT] || 0);
  for (const b of box.querySelectorAll('.segb')) {
    b.disabled = !n || foot > 0;
    b.classList.toggle('on', foot > 0 ? +b.dataset.hat === (foot === 1 ? 42 : 46) : !!n && n.p === +b.dataset.hat);
    b.title = foot > 0 ? 'The Foot switch in the Instrument tab holds the whole track; set it to "By key" to choose stroke by stroke'
      : n ? `Make this stroke ${b.textContent.toLowerCase()}` : 'Select a stroke in the grid first';
  }
}
function setHat(p) {
  const c = clipOf(), n = roll.sel;
  if (!c || !c.notes.includes(n) || n.p === p) return;
  n.p = p;
  if (p === 46) {
    const next = Math.min(c.len * BPB, n.s + BPB, ...c.notes.filter((m) => m.s > n.s + 1e-6).map((m) => m.s));
    n.d = Math.max(n.d, next - n.s);
  } else n.d = Math.min(n.d, 0.25);
  drawRoll(); renderArrange(); changed();
  audition(p, n.v, true);
}
for (const b of document.querySelectorAll('#hat-tools .segb')) b.onclick = () => setHat(+b.dataset.hat);

function drawRoll() {
  if (!engine.cat || !track()) return;
  rollMode();
  hatTools();
  const cv = roll.cv, dpr = window.devicePixelRatio || 1, r = cv.getBoundingClientRect();
  if (!r.width) return;
  cv.width = Math.round(r.width * dpr); cv.height = Math.round(r.height * dpr);
  const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0);
  const G = rollGeom();
  if (roll.pt && roll.pt.n !== roll.sel) roll.pt = null;
  if (G.k) lineBar();
  pointBar();
  g.fillStyle = '#17181b'; g.fillRect(0, 0, G.W, G.H);
  if (!G.c) {
    g.fillStyle = '#9aa0a8'; g.font = '14px Tahoma, Verdana, sans-serif';
    g.fillText('Select a clip in the arrangement (or double-click an empty lane to make one).', roll.keyW + 20, 40);
    return;
  }
  const col = COLOR[G.t.inst];
  const timeArea = (y0, h, left = 0) => { g.save(); g.beginPath(); g.rect(roll.keyW - left, y0, G.W - roll.keyW + left, h); g.clip(); };
  timeArea(0, G.gridH);
  // rows
  for (let p = G.info.highest; p >= G.info.lowest; p--) {
    const y = G.yOf(p); if (y > G.gridH || y < -roll.rowH) continue;
    g.fillStyle = isBlack(p) ? '#1b1d21' : '#23262b'; g.fillRect(roll.keyW, y, G.W, roll.rowH);
    g.fillStyle = '#121315'; g.fillRect(roll.keyW, y + roll.rowH - 1, G.W, 1);
  }
  // beat and bar lines
  const snap = +$('#snap').value;
  for (let b = Math.floor(G.x0 / snap) * snap; b <= Math.min(G.beats, G.x0 + G.span) + 1e-9; b += snap) {
    const x = Math.round(G.xOf(b)) + 0.5;
    g.fillStyle = b % BPB === 0 ? '#585c64' : (b % 1 === 0 ? '#353840' : '#26282d');
    g.fillRect(x, 0, 1, G.gridH);
  }
  // notes
  for (const n of G.c.notes) {
    const y = G.yOf(n.p); if (y > G.gridH || y < -roll.rowH) continue;
    const x = G.xOf(n.s), w = Math.max(3, n.d * G.pxb - 1);
    g.fillStyle = col; g.globalAlpha = 0.45 + 0.55 * n.v; g.fillRect(x, y + 1, w, roll.rowH - 2); g.globalAlpha = 1;
    g.strokeStyle = n === roll.sel ? '#ffd24a' : '#000a'; g.lineWidth = n === roll.sel ? 2 : 1; g.strokeRect(x + 0.5, y + 1.5, w - 1, roll.rowH - 3);
    if (w > 26 && roll.rowH >= 12) { g.fillStyle = '#0b0b0cdd'; g.font = '10px Tahoma, sans-serif'; g.fillText(G.t.inst === 'hihat' ? HAT_KEYS[n.p] || '' : noteName(n.p), x + 3, y + roll.rowH - 3); }
  }
  // pitch lines over the notes, vibrato included
  const mode = rollMode(), spb = 60 / song.tempo;
  // the part in view of a value along a note: exact at the line's points, one sample a pixel under vibrato
  const trace = (n, pts, vib, yOf, smooth) => {
    const b0 = Math.max(0, G.x0 - n.s), b1 = Math.min(n.d, G.x0 + G.span - n.s); if (b1 <= b0) return false;
    const at = (b) => ((smooth ? smoothAt(pts, b, n.d) : lineAt(pts, b)) ?? 0) + (vib ? vibratoAt(vib, b * spb) : 0);
    g.beginPath(); g.moveTo(G.xOf(n.s + b0), yOf(at(b0)));
    if (vib || smooth) for (let b = b0, step = 1 / G.pxb; b < b1; b += step) g.lineTo(G.xOf(n.s + b), yOf(at(b)));
    else for (const [b, v] of pts) if (b >= b0 && b <= b1) g.lineTo(G.xOf(n.s + b), yOf(v));
    g.lineTo(G.xOf(n.s + b1), yOf(at(b1)));
    return true;
  };
  if (G.info.expressive) for (const n of G.c.notes) {
    const pts = ptsOf(n, 'p'), vib = n.x && n.x.v; if (!pts.length && !vib) continue;
    const yc = G.yOf(n.p) + roll.rowH / 2;
    if (!trace(n, pts, vib, (v) => yc - (v / 100) * roll.rowH, n.x.sp)) continue;
    g.strokeStyle = mode === 'pitch' ? '#ffffff' : '#ffffffaa'; g.lineWidth = mode === 'pitch' ? 2 : 1.4; g.stroke();
  }
  // bar numbers along the top of the grid (the song's bars)
  g.fillStyle = '#8b9099'; g.font = '10px Tahoma, sans-serif';
  for (let b = Math.ceil(G.x0 / BPB) * BPB; b < G.x0 + G.span; b += BPB) g.fillText(String(G.c.bar + b / BPB + 1), G.xOf(b) + 3, 10);
  g.restore();
  // keyboard
  for (let p = G.info.highest; p >= G.info.lowest; p--) {
    const y = G.yOf(p); if (y > G.gridH || y < -roll.rowH) continue;
    g.fillStyle = isBlack(p) ? '#202124' : '#e9ebee'; g.fillRect(0, y, roll.keyW - 2, roll.rowH - 1);
    if (p % 12 === 0) { g.fillStyle = '#333'; g.font = '10px Tahoma, sans-serif'; g.fillText(noteName(p), roll.keyW - 26, y + roll.rowH - 3); }
    if (G.t.inst === 'hihat') { g.fillStyle = isBlack(p) ? '#e9ebee' : '#222'; g.font = '11px Tahoma, sans-serif'; g.fillText(HAT_KEYS[p], 6, y + roll.rowH / 2 + 4); }
  }
  g.fillStyle = '#000'; g.fillRect(roll.keyW - 2, 0, 2, G.gridH);
  // velocity lane
  const vy = G.gridH;
  g.fillStyle = '#111214'; g.fillRect(0, vy, G.W, roll.velH);
  g.fillStyle = '#3a3d43'; g.fillRect(0, vy, G.W, 1);
  g.fillStyle = '#8b9099'; g.font = '11px Tahoma, sans-serif'; if (!G.k) g.fillText('Velocity', 6, vy + 16);
  if (G.k) {  // the lane's scale
    const per = LINES[G.k].per, raw = (G.hi - G.lo) * per / (roll.velH / 26), ten = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 5, 10].map((q) => q * ten).find((q) => q >= raw), digits = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
    g.textAlign = 'right'; g.font = '10px Tahoma, sans-serif';
    for (let i = Math.ceil(G.lo * per / step - 1e-9); i * step <= G.hi * per + 1e-9; i++) {
      const y = Math.round(G.laneY(i * step / per));
      g.fillStyle = G.k === 'p' && i === 0 ? '#4d525b' : '#26282d'; g.fillRect(roll.keyW, y, G.W, 1);
      g.fillStyle = '#8b9099'; g.fillText((G.k === 'p' && i > 0 ? '+' : '') + (i * step).toFixed(digits) + (G.k === 'd' ? '%' : ''), roll.keyW - 6, y + 3);
    }
    g.textAlign = 'left';
  }
  timeArea(vy + 1, roll.velH - 1, G.k ? 6 : 0);  // room for a point at the left edge
  // the selected note is drawn last, and notes sounding with it are dimmed
  const S = G.c.notes.includes(roll.sel) ? roll.sel : null, over = (n) => S && n !== S && n.s < S.s + S.d - 1e-9 && n.s + n.d > S.s + 1e-9;
  if (G.k) for (const n of S ? [...G.c.notes.filter((m) => m !== S), S] : G.c.notes) {
    g.globalAlpha = over(n) ? 0.3 : 1;
    const pts = ptsOf(n, G.k), vib = G.k === 'p' && n.x && n.x.v, x0 = Math.max(roll.keyW - 6, G.xOf(n.s)), x1 = Math.min(G.W, G.xOf(n.s + n.d));
    if (x1 < roll.keyW - 6 || x0 > G.W) continue;
    g.fillStyle = n === roll.sel ? '#ffffff16' : '#ffffff0d'; g.fillRect(x0, vy + 4, x1 - x0 - 1, roll.velH - 8);
    const smooth = pts.length > 1 && n.x[SMOOTH[G.k]];
    if (smooth && n === roll.sel && trace(n, pts, null, G.laneY)) { g.setLineDash([2, 4]); g.strokeStyle = '#ffffff66'; g.lineWidth = 1; g.stroke(); g.setLineDash([]); }  // the straight line, to compare
    if (vib && trace(n, pts, vib, G.laneY, smooth)) { g.strokeStyle = '#ffffff88'; g.lineWidth = 1; g.stroke(); }
    if (trace(n, pts.length ? pts : [[0, LINES[G.k].flat(n)]], null, G.laneY, smooth)) {
      g.setLineDash(pts.length ? [] : [3, 3]); g.strokeStyle = n === roll.sel ? '#ffd24a' : col; g.lineWidth = 2; g.stroke(); g.setLineDash([]);
    }
    lineHandles(G, n).forEach((q, i) => {
      const x = G.xOf(n.s + q[0]), y = G.laneY(q[1]);
      if (q[0] > n.d + 1e-6 || x < roll.keyW - 6 || x > G.W + 6) return;
      const held = roll.pt && roll.pt.n === n && roll.pt.k === G.k && roll.pt.i === i;
      g.beginPath(); g.arc(x, y, held ? 5.5 : 4, 0, 7); g.fillStyle = held ? '#fff' : '#111214'; g.fill();
      g.strokeStyle = n === roll.sel ? '#ffd24a' : col; g.lineWidth = 2; g.stroke();
    });
  } else for (const n of G.c.notes) {
    const x = G.xOf(n.s), h = (roll.velH - 10) * n.v;
    g.fillStyle = n === roll.sel ? '#ffd24a' : col; g.fillRect(x, vy + roll.velH - 4 - h, 4, h);
    g.fillRect(x, vy + roll.velH - 4 - h, Math.min(14, Math.max(4, n.d * G.pxb - 2)), 2);
  }
  g.restore();
  timeArea(0, G.gridH + roll.velH);
  // clip end beyond which notes are not played
  g.fillStyle = '#00000088';
  for (const n of G.c.notes) if (n.s >= G.c.len * BPB) g.fillRect(G.xOf(n.s), G.yOf(n.p), 30, roll.rowH);
  // playhead inside the clip
  const pb = (playing && ctx ? songBeatAt(ctx.currentTime) : posBeat) - G.c.bar * BPB;
  if (pb >= 0 && pb <= G.beats) { g.fillStyle = '#fff'; g.fillRect(Math.round(G.xOf(pb)), 0, 1, G.gridH + roll.velH); }
  g.restore();
  // scrollbar: the whole clip along the bottom, the part in view as the thumb
  if (G.barH) {
    const tw = G.W - roll.keyW, th = rollThumb(G);
    g.fillStyle = '#1c1e21'; g.fillRect(0, G.barY, G.W, G.barH);
    g.fillStyle = '#8f959e'; g.fillRect(th.x, G.barY + 2, th.w, G.barH - 4);
    if (pb >= 0 && pb <= G.beats) { g.fillStyle = '#fff'; g.fillRect(roll.keyW + tw * pb / G.beats, G.barY, 1, G.barH); }
  }
}
// The scrollbar's thumb: where the view lies within the clip
function rollThumb(G) {
  const tw = G.W - roll.keyW;
  return { x: roll.keyW + tw * G.x0 / G.beats, w: Math.max(18, tw * G.span / G.beats) };
}
// Scrolls the view so that beat x0 is at its left edge
function rollScrollTo(x0, byUser) {
  if (!roll.view) return;
  roll.view.x0 = x0;
  if (byUser) roll.userAt = performance.now();
  drawRoll();
}
{
  const cv = roll.cv;
  const hit = (G, x, y) => G.c.notes.find((n) => y >= G.yOf(n.p) && y < G.yOf(n.p) + roll.rowH && x >= G.xOf(n.s) && x <= G.xOf(n.s) + Math.max(3, n.d * G.pxb));
  // the playhead line, if it is in this clip, and whether x is on it
  const onPlayhead = (G, x) => {
    const pb = (playing && ctx ? songBeatAt(ctx.currentTime) : posBeat) - G.c.bar * BPB;
    return x >= roll.keyW && pb >= 0 && pb <= G.beats && Math.abs(x - G.xOf(pb)) <= 4;
  };
  // the line's point under the pointer (the selected note's first): { n, k, i }
  const pointHit = (G, x, y) => {
    let best = null, bd = 9;
    for (const n of G.c.notes) lineHandles(G, n).forEach(([b, v], i) => {
      if (b > n.d + 1e-6) return;
      const d = Math.hypot(x - G.xOf(n.s + b), y - G.laneY(v)) - (n === roll.sel ? 3 : 0);
      if (d < bd) { bd = d; best = { n, k: G.k, i }; }
    });
    return best;
  };
  const inLane = (G, y) => y >= G.gridH && y < G.gridH + roll.velH;
  cv.addEventListener('pointerdown', (e) => {
    const G = rollGeom(); if (!G.c) return;
    const r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
    const snap = +$('#snap').value;
    cv.setPointerCapture(e.pointerId);
    if (G.barH && y >= G.barY) {  // the scrollbar: drag the thumb, or click either side of it to turn a page
      const th = rollThumb(G);
      if (x >= th.x && x <= th.x + th.w) roll.drag = { mode: 'hscroll', x0: x, v0: G.x0 };
      else rollScrollTo(G.x0 + (x < th.x ? -1 : 1) * G.span * 0.9, true);
      return;
    }
    const point = G.k && inLane(G, y) && x >= roll.keyW - 9 ? pointHit(G, x, y) : null;
    // the playhead can be dragged, except in a line's lane, where a line often starts right at it
    if (!(G.k && y >= G.gridH) && onPlayhead(G, x)) { roll.drag = { mode: 'seek' }; seekStart(); return; }
    const spanAt = (x0) => G.c.notes.filter((n) => x0 >= G.xOf(n.s) && x0 <= G.xOf(n.s + n.d));
    if (point) {  // a point of the line: the ends stay at the note's ends, the others move between their neighbours
      const [b, v] = ptsOf(point.n, G.k)[point.i], ends = b <= 1e-9 || b >= point.n.d - 1e-9;
      roll.sel = point.n; roll.pt = point;
      roll.drag = { mode: 'point', p: point, b, v, ends, x, y, x0: x, y0: y, moved: false };
      drawRoll(); return;
    }
    if (G.k && x >= roll.keyW) {  // a click selects the note (or none); the Point and Draw tools then edit its line
      const lane = y >= G.gridH, under = spanAt(x), near = (a, m) => (Math.abs(G.yOf(m.p) + roll.rowH / 2 - y) < Math.abs(G.yOf(a.p) + roll.rowH / 2 - y) ? m : a);
      const n = lane ? (under.includes(roll.sel) ? roll.sel : under[0]) : G.k === 'p' && under.length ? under.reduce(near) : hit(G, x, y);
      roll.sel = n || null; roll.pt = null;
      if (n && lane && roll.tool === 'point') {  // place a point here, held until the button is released
        const flat = LINES[G.k].flat(n), pts = ptsOf(n, G.k).length ? ptsOf(n, G.k) : [[0, flat], [n.d, flat]], b = drawnBeat(G, n, x), v = drawnValue(G, n, y, true);
        rememberLines();
        setLine(n, G.k, drawInto(pts, null, b, v));
        roll.pt = { n, k: G.k, i: n.x[G.k].findIndex((q) => q[0] === b) };
        roll.drag = { mode: 'point', p: roll.pt, b, v, ends: b <= 1e-9 || b >= n.d - 1e-9, x, y, x0: x, y0: y, moved: true };
      }
      if (n && roll.tool === 'draw' && (lane || G.k === 'p')) roll.drag = { mode: 'line', n, lane, last: null, x0: x, y0: y };
      drawRoll(); return;
    }
    if (y >= G.gridH) {  // velocity lane
      roll.drag = { mode: 'vel' };
      setVel(G, x, y);
      return;
    }
    if (x < roll.keyW) { const p = G.pOf(y); audition(p, 0.75); roll.drag = { mode: 'key', p }; return; }
    let n = hit(G, x, y);
    if (n) {
      roll.sel = n;
      const right = G.xOf(n.s) + n.d * G.pxb;
      roll.drag = { mode: right - x < 7 ? 'len' : 'move', n, x0: x, y0: y, s0: n.s, p0: n.p, d0: n.d };
      if (roll.drag.mode === 'move') audition(n.p, n.v, true);
    } else {
      const p = G.pOf(y);
      if (p < G.info.lowest || p > G.info.highest) return;
      const s = clamp(Math.floor(G.bOf(x) / snap) * snap, 0, G.beats - snap);
      n = { p, s, d: +$('#newlen').value, v: roll.sel ? roll.sel.v : 0.7 };
      G.c.notes.push(n);
      roll.sel = n;
      roll.drag = { mode: 'len', n, x0: x, y0: y, s0: n.s, p0: n.p, d0: n.d, fresh: true };
      audition(p, n.v, true);
    }
    drawRoll();
  });
  // Drawn values are rounded to a neat step finer than a pixel, so a closer zoom draws more exactly
  const neat = (v, perPx) => { const q = 10 ** Math.floor(Math.log10(perPx)); return tidy(Math.round(v / q) * q); };
  const drawnBeat = (G, n, x) => clamp(neat(G.bOf(x) - n.s, 1 / G.pxb), 0, n.d);
  const drawnValue = (G, n, y, lane) => clamp(lane ? neat(G.laneV(y), G.perPx) : neat((G.yOf(n.p) + roll.rowH / 2 - y) / roll.rowH * 100, 100 / roll.rowH), ...LINES[G.k].hard);
  function drawLine(G, x, y) {
    const d = roll.drag, n = d.n;
    if (d.last == null) {
      if (Math.hypot(x - d.x0, y - d.y0) < 4) return;  // still a click
      rememberLines();
      const b0 = drawnBeat(G, n, d.x0);
      setLine(n, G.k, drawInto(ptsOf(n, G.k), null, b0, drawnValue(G, n, d.y0, d.lane)));
      d.last = b0;
    }
    const b = drawnBeat(G, n, x), v = drawnValue(G, n, y, d.lane);
    setLine(n, G.k, drawInto(ptsOf(n, G.k), d.last, b, v));
    if (!d.lane) showValues(G.k, [v]);
    d.last = b; drawRoll();
  }
  function movePoint(G, x, y, fine) {
    const d = roll.drag;
    if (!d.moved) { if (Math.hypot(x - d.x0, y - d.y0) < 3) return; d.moved = true; rememberLines(); }  // (from here the point keeps up with the pointer, those first pixels included)
    const f = fine ? 0.1 : 1;  // Shift: ten times finer
    d.b = clamp(d.b + (x - d.x) * f / G.pxb, ...pointBounds(d.p)); d.v = clamp(d.v - (y - d.y) * f * G.perPx, ...LINES[G.k].hard);
    d.x = x; d.y = y;
    placePoint(d.p, d.ends ? ptsOf(d.p.n, G.k)[d.p.i][0] : neat(d.b, f / G.pxb), neat(d.v, f * G.perPx));
    drawRoll();
  }
  function setVel(G, x, y) {
    const v = clamp((G.gridH + roll.velH - 4 - y) / (roll.velH - 10), 0.05, 1);
    let best = null, bd = 1e9;
    for (const n of G.c.notes) { const d = Math.abs(G.xOf(n.s) - x); if (d < bd && d < 12) { bd = d; best = n; } }
    if (best) { best.v = Math.round(v * 100) / 100; roll.sel = best; drawRoll(); }
  }
  cv.addEventListener('pointermove', (e) => {
    const G = rollGeom(); if (!G.c) return;
    const r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
    if (!roll.drag) {
      const n = y < G.gridH ? hit(G, x, y) : null;
      cv.style.cursor = G.barH && y >= G.barY ? 'default' : G.k && inLane(G, y) && pointHit(G, x, y) ? 'grab' : !(G.k && y >= G.gridH) && onPlayhead(G, x) ? 'ew-resize' : G.k ? (roll.tool !== 'select' && x >= roll.keyW && (inLane(G, y) || (roll.tool === 'draw' && G.k === 'p' && y < G.gridH)) && G.c.notes.some((m) => x >= G.xOf(m.s) && x <= G.xOf(m.s + m.d)) ? CURSORS[roll.tool] : 'default') : y >= G.gridH ? 'ns-resize' : (x < roll.keyW ? 'pointer' : (n ? (G.xOf(n.s) + n.d * G.pxb - x < 7 ? 'ew-resize' : 'move') : 'crosshair'));
      return;
    }
    const d = roll.drag, snap = +$('#snap').value;
    if (d.mode === 'hscroll') { rollScrollTo(d.v0 + (x - d.x0) * G.beats / (G.W - roll.keyW), true); return; }
    if (d.mode === 'seek') {
      if (x > G.W - 24) rollScrollTo(G.x0 + 0.25, true); else if (x < roll.keyW + 24) rollScrollTo(G.x0 - 0.25, true);  // dragged to an edge
      seekTo(G.c.bar * BPB + clamp(G.bOf(x), 0, G.beats)); return;
    }
    if (d.mode === 'line') { drawLine(G, x, y); return; }
    if (d.mode === 'point') { movePoint(G, x, y, e.shiftKey); return; }
    if (d.mode === 'vel') { setVel(G, x, y); return; }
    if (d.mode === 'key') return;
    if (d.mode === 'move') {
      d.n.s = clamp(Math.round((d.s0 + (x - d.x0) / G.pxb) / snap) * snap, 0, G.beats - snap);
      const p = clamp(d.p0 + Math.round(-(y - d.y0) / roll.rowH), G.info.lowest, G.info.highest);
      if (p !== d.n.p) { d.n.p = p; audition(p, d.n.v, true); }
    } else if (d.mode === 'len') {
      d.n.d = Math.max(snap, Math.round((d.d0 + (x - d.x0) / G.pxb) / snap) * snap);
    }
    drawRoll();
  });
  cv.addEventListener('pointerup', () => {
    const d = roll.drag;
    if (d && ((d.mode === 'line' && d.last == null) || (d.mode === 'point' && !d.moved))) { roll.drag = null; return; }  // a click: it only selected
    if (d && d.mode === 'line') { const G = rollGeom(); setLine(d.n, G.k, simplify(ptsOf(d.n, G.k), 1.5 * (d.lane ? G.perPx : 100 / roll.rowH / 2))); }
    if (roll.drag && roll.drag.mode === 'seek') seekEnd();
    else if (roll.drag && roll.drag.mode !== 'key' && roll.drag.mode !== 'hscroll') { renderArrange(); renderInspector(); changed(); }
    roll.drag = null;
    if (d && d.mode === 'line') drawRoll();
  });
  cv.addEventListener('dblclick', (e) => {
    const G = rollGeom(); if (!G.c) return;
    const r = cv.getBoundingClientRect();
    const x = e.clientX - r.left, y = e.clientY - r.top;
    if (G.k) {  // in the lane: removes the point there, or adds one
      if (roll.tool !== 'select' || !inLane(G, y) || x < roll.keyW - 9) return;
      const at = pointHit(G, x, y); if (at) { roll.sel = at.n; deletePoint(at); return; }
      const under = G.c.notes.filter((m) => x >= G.xOf(m.s) && x <= G.xOf(m.s + m.d)), n = under.includes(roll.sel) ? roll.sel : under[0];
      if (!n) return;
      rememberLines();
      const b = drawnBeat(G, n, x), flat = LINES[G.k].flat(n), pts = ptsOf(n, G.k).length ? ptsOf(n, G.k) : [[0, flat], [n.d, flat]];  // no line yet: a level one
      setLine(n, G.k, drawInto(pts, null, b, drawnValue(G, n, y, true)));
      roll.sel = n; roll.pt = { n, k: G.k, i: n.x[G.k].findIndex((q) => q[0] === b) }; linesEdited(); return;
    }
    const n = hit(G, e.clientX - r.left, e.clientY - r.top);
    if (n) { G.c.notes = G.c.notes.filter((m) => m !== n); roll.sel = null; drawRoll(); renderArrange(); changed(); }
  });
  cv.addEventListener('wheel', (e) => {
    if (!clipOf()) return;
    e.preventDefault();
    const G = rollGeom(), d = Math.abs(e.deltaY) >= Math.abs(e.deltaX) ? e.deltaY : e.deltaX;
    const y = e.clientY - cv.getBoundingClientRect().top;
    if (G.k && inLane(G, y) && !e.ctrlKey && !e.metaKey && !e.altKey && !e.shiftKey && Math.abs(e.deltaY) >= Math.abs(e.deltaX)) {  // zoom in value, keeping the value under the pointer in place
      const K = LINES[G.k], v = clamp(G.laneV(y), G.lo, G.hi), f = clamp(Math.exp(d / 300) * (G.hi - G.lo), K.gap / 10, K.hard[1] - K.hard[0]) / (G.hi - G.lo);
      const lo = Math.max(K.hard[0], v - (v - G.lo) * f); roll.lane[G.k] = [lo, Math.min(K.hard[1], lo + (G.hi - G.lo) * f)];
      drawRoll(); return;
    }
    if (e.ctrlKey || e.metaKey) {  // zoom in time, keeping the beat under the pointer in place
      const x = e.clientX - cv.getBoundingClientRect().left, at = G.bOf(Math.max(x, roll.keyW));
      roll.view.span = clamp(G.span * Math.exp(d / 300), G.k ? MIN_SPAN : Math.min(G.beats, BPB), G.beats);
      rollScrollTo(at - (Math.max(x, roll.keyW) - roll.keyW) / ((G.W - roll.keyW) / roll.view.span), true);
    } else if (e.altKey || e.shiftKey || Math.abs(e.deltaX) > Math.abs(e.deltaY)) rollScrollTo(G.x0 + d / G.pxb, true);
    else { roll.scroll.top += e.deltaY / roll.rowH / 2; drawRoll(); }
  }, { passive: false });
  new ResizeObserver(() => { if (tab === 'roll') drawRoll(); }).observe(cv);
}

// ================================================================================================
// Audition (on-screen and computer keyboards)
// ================================================================================================
const held = new Map();
function audition(p, vel = 0.75, short = false) {
  const t = track(); if (!t || !engine.cat) return;
  ensureAudio(); ctx.resume(); applyMix();
  const info = engine.byId[t.inst];
  p = clamp(p, info.lowest, info.highest);
  const spec = { inst: t.inst, note: p, vel: Math.round(vel * 20) / 20, hold: short ? 0.3 : (info.sustained ? 2.5 : 1.5), params: t.params, lines: '', curve: [0, 0] };
  if (!info.sustained && !STOPS.includes(t.inst)) spec.hold = 0;
  const key = `${p}`;
  const start = performance.now();
  engine.request(spec, -1e9, (item) => {
    if (!item) return;
    const v = startVoice(item, t, ctx.currentTime + 0.005);
    const h = held.get(key);
    if (h && h.waiting) h.voice = v;
    else if (!short && (info.sustained || STOPS.includes(t.inst))) release(v, t.inst);  // key already up
    if (performance.now() - start > 30) status(`${engine.byId[t.inst].name} ${noteName(p)} computed in ${Math.round(performance.now() - start)} ms`);
  });
  held.set(key, { waiting: !short, voice: null });
}
function release(v, inst) {
  if (!v) return;
  const tau = inst === 'piano' ? 0.08 : inst === 'guitar' ? 0.06 : inst === 'hihat' ? 0.05 : inst === 'clarinet' || inst === 'violin' ? 0.04 : 10;
  if (tau < 5) { v.g.gain.setTargetAtTime(0, ctx.currentTime, tau); v.src.stop(ctx.currentTime + 8 * tau); }
}
function keyUp(p) {
  const h = held.get(`${p}`);
  if (!h) return;
  held.delete(`${p}`);
  if (h.voice) release(h.voice, track().inst);
  else h.waiting = false;
}

// ================================================================================================
// Instrument device panel
// ================================================================================================
let kbdBase = null;
function knobSvg(u, color) {
  const a0 = -135, a = a0 + 270 * u, rad = (d) => ((d - 90) * Math.PI) / 180;
  const arc = (from, to, r) => {
    const p = (d) => `${32 + r * Math.cos(rad(d))} ${32 + r * Math.sin(rad(d))}`;
    return `M${p(from)} A${r} ${r} 0 ${to - from > 180 ? 1 : 0} 1 ${p(to)}`;
  };
  return `<svg viewBox="0 0 64 64"><defs><radialGradient id="kg" cx="40%" cy="35%" r="70%"><stop offset="0" stop-color="#d9dde2"/><stop offset=".55" stop-color="#7e838b"/><stop offset="1" stop-color="#3b3e44"/></radialGradient></defs>
    <path d="${arc(a0, 135, 28)}" stroke="#0c0c0d" stroke-width="5" fill="none" stroke-linecap="round"/>
    ${u > 0.002 ? `<path d="${arc(a0, a, 28)}" stroke="${color}" stroke-width="4" fill="none" stroke-linecap="round"/>` : ''}
    <circle cx="32" cy="32" r="20" fill="#111" /><circle cx="32" cy="31" r="19" fill="url(#kg)" stroke="#222"/>
    <line x1="32" y1="31" x2="${32 + 16 * Math.cos(rad(a))}" y2="${31 + 16 * Math.sin(rad(a))}" stroke="#141414" stroke-width="3" stroke-linecap="round"/></svg>`;
}
function fmtParam(p, v) {
  if (p.choices) return p.choices.split('|')[Math.round(v)] || '';
  if (p.unit === 'm') return (1000 * v).toFixed(0) + ' mm';
  if (p.unit === 'mm') return v.toFixed(1) + ' mm';
  if (p.unit === 'eta') return v.toExponential(1);
  if (p.unit === 'x') return v.toFixed(2) + '×';
  if (p.unit === 'cents') return v.toFixed(1) + ' ct';
  if (p.unit.startsWith('of ')) return (100 * v).toFixed(0) + '%';
  if (p.unit === 'in') return v.toFixed(1) + ' in';
  if (p.unit === 'ms') return v.toFixed(0) + ' ms';
  if (p.unit === 'N') return v.toFixed(0) + ' N';
  if (p.unit === '1/s') return v.toFixed(0) + ' /s';
  if (p.unit === 'zeta') return v.toFixed(2);
  return (100 * (v - p.lo) / (p.hi - p.lo)).toFixed(0) + '%';
}
// The hi-hat is played on five pads, one for each thing the foot does
function hatPads(t) {
  const box = el('div', 'pads'), foot = Math.round(t.params[HAT_FOOT] || 0);
  for (const [key, name] of Object.entries(HAT_KEYS)) {
    const p = +key, b = el('button', 'pad', name);
    b.disabled = foot > 0 && p !== 44 && p !== (foot === 1 ? 42 : 46);
    if (b.disabled) b.title = 'The Foot switch holds the hi-hat ' + (foot === 1 ? 'closed' : 'open');
    b.onpointerdown = (e) => { e.preventDefault(); b.classList.add('down'); audition(p, 0.4 + 0.6 * clamp((e.offsetY || 40) / 80, 0, 1)); };
    const up = () => { b.classList.remove('down'); keyUp(p); };
    b.onpointerup = up; b.onpointerleave = up;
    box.append(b);
  }
  return box;
}
function renderDevice() {
  const t = track(), view = $('#view-device');
  view.innerHTML = '';
  if (!t) return;
  const info = engine.byId[t.inst];
  const dev = el('div', 'device');
  const rack = el('div', 'rack');
  const title = el('div', 'rack-title');
  title.append(instrumentSelect(t), el('small', null, `${t.name} · ${noteName(info.lowest)}-${noteName(info.highest)}`));
  const parts = el('button', 'sbtn', `${(info.uses || []).length} audPhysLib parts`); parts.title = 'Which parts of the library this instrument runs on';
  parts.onclick = () => rack.querySelector('.uses').scrollIntoView({ block: 'end' });
  const ex = el('button', 'sbtn', 'Export render…'); ex.title = 'Render every key of this instrument, as it is set now, into one file';
  ex.onclick = () => renderPanel(t);
  title.append(el('span', 'spacer'), parts, ex, ...saveButtons(t));
  rack.append(title);
  rack.append(controlsOf(t));
  if (t.inst === 'hihat') { rack.append(hatPads(t), libraryPanel(t)); dev.append(rack); view.append(dev); return; }
  // audition keyboard: two octaves inside the range
  const kb = el('div', 'kbd');
  const span = 25;
  if (kbdBase == null || kbdBase < info.lowest || kbdBase + span - 1 > info.highest) kbdBase = clamp(12 * Math.floor((info.lowest + info.highest - span) / 24), info.lowest, Math.max(info.lowest, info.highest - span + 1));
  const whites = []; for (let p = kbdBase; p < kbdBase + span && p <= info.highest; p++) if (!isBlack(p)) whites.push(p);
  const ww = 100 / whites.length;
  for (let p = kbdBase; p < kbdBase + span && p <= info.highest; p++) {
    const k = el('div', isBlack(p) ? 'b' : 'w');
    const wi = whites.indexOf(isBlack(p) ? p - 1 : p);
    k.style.left = isBlack(p) ? `calc(${(wi + 1) * ww}% - ${ww * 0.3}%)` : `${wi * ww}%`;
    k.style.width = isBlack(p) ? `${ww * 0.6}%` : `${ww}%`;
    if (!isBlack(p) && p % 12 === 0) k.append(el('small', null, noteName(p)));
    k.onpointerdown = (e) => { e.preventDefault(); k.classList.add('down'); audition(p, 0.4 + 0.6 * clamp((e.offsetY || 40) / 80, 0, 1)); };
    const up = () => { k.classList.remove('down'); keyUp(p); };
    k.onpointerup = up; k.onpointerleave = up;
    kb.append(k);
  }
  rack.append(kb);
  const nav = el('div', 'roll-tools');
  const lo = el('button', 'sbtn', '◀ Octave'), hi = el('button', 'sbtn', 'Octave ▶');
  lo.onclick = () => { kbdBase = Math.max(info.lowest, kbdBase - 12); renderDevice(); };
  hi.onclick = () => { kbdBase = Math.min(info.highest - span + 1, kbdBase + 12); renderDevice(); };
  nav.append(lo, hi, el('span', 'hint', 'The keyboard plays the selected track. Taller key press = louder.'));
  rack.append(nav, libraryPanel(t));
  dev.append(rack);
  view.append(dev);
}

// A drop-down that swaps the track's instrument (built-in or custom)
function instrumentSelect(t) {
  const sel = el('select', 'inst-select'); sel.setAttribute('aria-label', 'Instrument of this track');
  const cur = keyOfTrack(t);
  for (const c of engine.cat) { const o = el('option', null, c.name); o.value = c.id; if (c.id === cur) o.selected = true; sel.append(o); }
  if (customs.length) {
    const g = el('optgroup'); g.label = 'Custom';
    for (const cu of customs) { const o = el('option', null, cu.name); o.value = 'custom:' + cu.id; if (o.value === cur) o.selected = true; g.append(o); }
    sel.append(g);
  }
  sel.onchange = () => changeInstrument(t, sel.value);
  return sel;
}
// Keep the track's settings as a custom instrument: update the one it uses, or save a new one
function saveButtons(t) {
  const out = [];
  const cu = t.custom && customs.find((c) => c.id === t.custom);
  if (cu) {
    const up = el('button', 'sbtn', `Save to ${cu.name}`); up.title = `Store these settings in ${cu.name} (and the other tracks that use it)`;
    up.onclick = () => {
      cu.params = [...t.params]; cu.base = t.inst; saveCustoms();
      for (const x of song.tracks) if (x !== t && x.custom === cu.id) { x.inst = t.inst; x.params = [...t.params]; }
      prefetch(); renderInspector(); changed(false); status(`Saved ${cu.name}.`);
    };
    out.push(up);
  }
  const box = el('span', 'save-as');
  const as = el('button', 'sbtn', 'Save as custom…'); as.title = 'Keep these settings as a new instrument in the list';
  as.onclick = () => {
    box.innerHTML = '';
    const name = el('input', 'text-in'); name.value = (cu ? cu.name : engine.byId[t.inst].name) + ' 2'; name.setAttribute('aria-label', 'Name');
    const ok = el('button', 'sbtn', 'Save');
    ok.onclick = () => { createCustom(name.value, t.inst, t.params, t); status(`Saved ${name.value.trim()} to the list.`); };
    name.onkeydown = (e) => { if (e.key === 'Enter') ok.click(); if (e.key === 'Escape') renderDevice(); };
    box.append(name, ok);
    name.focus(); name.select();
  };
  box.append(as);
  out.push(box);
  return out;
}

// The instrument's controls in two groups: how it is built, and how it is played
// ---- Presets of an instrument: its controls, in catalogue order, and the key they were made for (the key is a
// drum's tuning). Choosing one also moves the track's notes to that key, together.
const PRESETS = {
  kick: [
    ['Clean boom', 32, [0.8, 0.1, 14, 1, 2, 24, 18, 1, 0]],
    ['Round thud', 34, [0.7, 0.1, 25, 0.4, 1, 22, 16, 1, 0]],
    ['Punchy drop', 31, [0.85, 0.1, 28, 1, 3, 22, 16, 1, 40]],
    ['Tight and dry', 35, [0.85, 0.1, 100, 0.9, 1, 22, 14, 1, 0]],
    ['Clicky modern', 33, [1, 0.05, 60, 1, 4, 22, 18, 1, 0]],
    ['Soft felt', 33, [0.2, 0.1, 30, 0.2, 1.5, 24, 14, 1, 0]],
    ['Open jazz', 40, [0.45, 0.25, 4, 0.35, 1, 18, 14, 1.3, 0]],
    ['Huge and long', 31, [0.5, 0.15, 5, 0.4, 3, 26, 18, 0.8, 0]],
  ],
};
// The key most of a track's notes are on (null: no notes)
function mainKey(t) {
  const n = new Map();
  for (const c of t.clips) for (const q of c.notes) n.set(q.p, (n.get(q.p) || 0) + 1);
  return n.size ? [...n].reduce((a, b) => (b[1] > a[1] ? b : a))[0] : null;
}
function usePreset(t, [name, key, values]) {
  const info = engine.byId[t.inst], from = mainKey(t);
  t.params = info.params.map((p, k) => values[k] ?? p.def);
  if (from != null && from !== key) for (const c of t.clips) for (const q of c.notes) q.p = clamp(q.p + key - from, info.lowest, info.highest);
  paramsChanged(t, true); refreshControls(t); renderArrange(); if (tab === 'roll') drawRoll();
  status(`${t.name}: ${name}${from != null && from !== key ? `; its notes moved to ${noteName(key)}, the preset's tuning` : `, made for ${noteName(key)}`}. Re-rendering`);
}
function presetSelect(t) {
  const row = el('div', 'preset-row'), sel = el('select', 'inst-select preset'); sel.setAttribute('aria-label', 'Preset');
  const at = PRESETS[t.inst].findIndex(([, , v]) => engine.byId[t.inst].params.every((p, k) => Math.abs((v[k] ?? p.def) - t.params[k]) < 1e-6 * (p.hi - p.lo)));
  const own = el('option', null, 'Your own settings'); own.value = -1; own.disabled = true; own.selected = at < 0; sel.append(own);
  PRESETS[t.inst].forEach(([name, key], k) => { const o = el('option', null, `${name} (${noteName(key)})`); o.value = k; o.selected = k === at; sel.append(o); });
  sel.onchange = () => usePreset(t, PRESETS[t.inst][+sel.value]);
  row.append(el('span', null, 'Preset'), sel);
  return row;
}
// Which parts of the library the instrument runs on, each linked to its header
const LIBRARY = 'https://github.com/MementolanAngwitch/audPhysLib/blob/master/include/audphys/';
function libraryPanel(t) {
  const info = engine.byId[t.inst], box = el('section', 'uses');
  const head = el('div', 'ctl-head'); head.append(el('span', null, 'Runs on audPhysLib'));
  const list = el('div', 'uses-list');
  for (const [header, name, what] of info.uses || []) {
    const item = el('div', 'use'), a = el('a', null, name);
    a.href = LIBRARY + header + '.hpp'; a.target = '_blank'; a.rel = 'noopener'; a.title = `audphys/${header}.hpp`;
    item.append(a, el('span', null, what)); list.append(item);
  }
  box.append(head, list);
  return box;
}
function controlsOf(t) {
  const info = engine.byId[t.inst];
  const box = el('div', 'controls');
  if (PRESETS[t.inst]) box.append(presetSelect(t));
  const group = (title, build) => {
    const idx = info.params.map((p, k) => k).filter((k) => !!info.params[k].build === build);
    if (!idx.length) return;
    const g = el('div', 'ctl-group' + (build ? ' build' : ''));
    const head = el('div', 'ctl-head');
    head.append(el('span', null, title));
    if (build) {
      const reset = el('button', 'sbtn mini', 'Standard'); reset.title = 'Back to the standard construction';
      reset.onclick = () => { for (const k of idx) t.params[k] = info.params[k].def; paramsChanged(t, true); refreshControls(t); };
      head.append(reset);
    }
    g.append(head);
    const row = el('div', 'knobs');
    for (const k of idx) row.append(info.params[k].choices ? choiceEl(t, k) : knobEl(t, k));
    g.append(row);
    if (build) g.append(el('p', 'ctl-note', BUILD_NOTE[t.inst] || 'Every note is retuned for the new construction.'));
    box.append(g);
  };
  group('Construction', true);
  group('Playing', false);
  return box;
}
const BUILD_NOTE = {
  timpani: 'Every note is retuned for the new construction. A changed drum is designed in your browser: a few seconds per note the first time.',
  cymbal: 'Each key is a cymbal of another size: 22 inches at the lowest, a semitone smaller at each key.',
  kick: 'The key is the tuning: the head is tightened until the drum sounds that note.',
  snare: 'The key is the tuning, with the wires off.',
  tom: 'The key is the tuning, and lower keys are bigger drums: 16 inches at D#2, 10 at E3.',
  hihat: 'The key is what the foot does: F#2 closed, G2 loose, G#2 pedal alone, A2 half open, A#2 open until the note ends.',
};
function refreshControls(t) {
  for (const id of ['#co-mods', '#view-device']) {
    const old = document.querySelector(id + ' .controls');
    if (old) old.replaceWith(controlsOf(t));
  }
  renderInspector();
}
function knobEl(t, i) {
  const info = engine.byId[t.inst], p = info.params[i];
  const k = el('div', 'knob');
  const holder = el('div'); const out = el('output');
  const draw = () => { const u = (t.params[i] - p.lo) / (p.hi - p.lo); holder.innerHTML = knobSvg(u, COLOR[t.inst]); out.textContent = fmtParam(p, t.params[i]); };
  draw();
  k.append(holder, el('label', null, p.name), out);
  holder.addEventListener('pointerdown', (e) => {
    holder.setPointerCapture(e.pointerId);
    const y0 = e.clientY, v0 = t.params[i];
    holder.onpointermove = (mv) => { t.params[i] = clamp(v0 + ((y0 - mv.clientY) / 160) * (p.hi - p.lo) * (mv.shiftKey ? 0.2 : 1), p.lo, p.hi); draw(); };
    holder.onpointerup = () => { holder.onpointermove = null; if (t.params[i] !== v0) paramsChanged(t, p.build); };
  });
  holder.ondblclick = () => { t.params[i] = p.def; draw(); paramsChanged(t, p.build); };
  holder.title = `${p.name}: drag up or down (Shift for fine), double-click for the standard value`;
  return k;
}
function choiceEl(t, i) {
  const p = engine.byId[t.inst].params[i];
  const k = el('div', 'choice');
  const seg = el('div', 'seg');
  p.choices.split('|').forEach((name, v) => {
    const b = el('button', 'segb' + (Math.round(t.params[i]) === v ? ' on' : ''), name);
    b.onclick = () => {
      if (Math.round(t.params[i]) === v) return;
      t.params[i] = v;
      for (const x of seg.children) x.classList.toggle('on', x === b);
      paramsChanged(t, !!p.build);
      if (tab === 'roll') drawRoll();
      if (t.inst === 'hihat' && tab === 'device') renderDevice();  // which pads can sound
    };
    seg.append(b);
  });
  k.append(seg, el('label', null, p.name));
  return k;
}
let paramTimer = null;
function paramsChanged(t, build) {
  if (PRESETS[t.inst]) for (const row of document.querySelectorAll('.preset-row')) row.replaceWith(presetSelect(t));  // still a preset, or no longer
  clearTimeout(paramTimer);
  paramTimer = setTimeout(() => { prefetch(); renderInspector(); }, 150);
  changed(false);
  status(build ? `${t.name}: new construction; ${['cymbal', 'hihat'].includes(t.inst) ? '' : 'retuning and '}re-rendering its notes${t.inst === 'timpani' ? ' (designing the drum: a few seconds per note)' : ''}`
    : `${t.name}: playing changed; re-rendering its notes`);
}

// ================================================================================================
// Mixer
// ================================================================================================
const faderPos = (db) => (db <= -60 ? 0 : Math.pow((db + 60) / 66, 2.2));  // 0..1, +6 dB at the top
const faderDb = (u) => (u <= 0 ? -60 : 66 * Math.pow(u, 1 / 2.2) - 60);
function stripEl(name, color, get, set, panGet, panSet, t) {
  const s = el('div', 'strip' + (t ? '' : ' master'));
  const n = el('div', 'sname', name); n.style.background = color; s.append(n);
  if (panGet) {
    const pan = el('div', 'pan');
    const draw = () => { pan.innerHTML = knobSvg((panGet() + 1) / 2, '#9fd3ff'); pan.title = `Pan ${panGet() === 0 ? 'centre' : (panGet() < 0 ? 'L' : 'R') + Math.round(Math.abs(panGet()) * 100)} (double-click: centre)`; };
    draw();
    pan.onpointerdown = (e) => {
      pan.setPointerCapture(e.pointerId); const x0 = e.clientX, y0 = e.clientY, v0 = panGet();
      pan.onpointermove = (m) => { panSet(clamp(v0 + ((m.clientX - x0) - (m.clientY - y0)) / 100, -1, 1)); draw(); };
      pan.onpointerup = () => { pan.onpointermove = null; changed(false); renderInspector(); };
    };
    pan.ondblclick = () => { panSet(0); draw(); };
    s.append(pan);
  } else s.append(el('div', 'pan', ''));
  const row = el('div', 'fader-row');
  const f = el('div', 'fader'); const slot = el('div', 'slot'); const cap = el('div', 'cap');
  f.append(slot, cap);
  const out = el('output');
  const place = () => { const h = f.clientHeight - 12; cap.style.top = 6 + (1 - faderPos(get())) * h + 'px'; out.textContent = get() <= -60 ? '-∞' : (get() > 0 ? '+' : '') + get().toFixed(1); };
  requestAnimationFrame(place);
  f.onpointerdown = (e) => {
    f.setPointerCapture(e.pointerId);
    const r = f.getBoundingClientRect();
    const mv = (m) => { set(Math.round(faderDb(clamp(1 - (m.clientY - r.top - 6) / (r.height - 12), 0, 1)) * 10) / 10); place(); applyMix(); };
    mv(e); f.onpointermove = mv;
    f.onpointerup = () => { f.onpointermove = null; changed(false); renderInspector(); };
  };
  f.ondblclick = () => { set(0); place(); applyMix(); };
  const meter = el('canvas'); meter.width = 10; meter.height = 140; meter.dataset.track = t ? t.id : 'master';
  row.append(f, meter);
  s.append(row, out);
  if (t) {
    const ms = el('div', 'msrow');
    const m = el('button', 'ms m' + (t.mute ? ' on' : ''), 'M'), so = el('button', 'ms s' + (t.solo ? ' on' : ''), 'S');
    m.onclick = () => { t.mute = !t.mute; applyMix(); renderMixer(); renderArrange(); };
    so.onclick = () => { t.solo = !t.solo; applyMix(); renderMixer(); renderArrange(); };
    ms.append(m, so); s.append(ms);
  }
  return s;
}
function renderMixer() {
  const m = $('#mixer'); m.innerHTML = '';
  for (const t of song.tracks)
    m.append(stripEl(t.name, COLOR[t.inst], () => t.vol, (v) => { t.vol = v; }, () => t.pan, (v) => { t.pan = v; applyMix(); }, t));
  m.append(stripEl('Master', '#d9dce1', () => song.masterVol ?? 0, (v) => { song.masterVol = v; }, null, null, null));
}

// ================================================================================================
// Meters, analyzer and the display loop
// ================================================================================================
const peaks = new Map();
const tbuf = new Float32Array(1024);
function levelOf(an, id) {
  an.getFloatTimeDomainData(tbuf);
  let pk = 0; for (const v of tbuf) pk = Math.max(pk, Math.abs(v));
  const db = 20 * Math.log10(pk + 1e-9);
  const prev = peaks.get(id) ?? -90;
  const v = db > prev ? db : prev - 1.2;  // fall back ~70 dB/s
  peaks.set(id, v);
  return v;
}
function drawMeter(cv, db) {
  const g = cv.getContext('2d'), W = cv.width, H = cv.height;
  g.fillStyle = '#0d0d0e'; g.fillRect(0, 0, W, H);
  const u = clamp((db + 60) / 60, 0, 1), seg = 3;
  for (let y = H - seg; y >= H - u * H; y -= seg) {
    const lv = (H - y) / H;
    g.fillStyle = lv > 0.9 ? '#ff4d3d' : lv > 0.75 ? '#ffd24a' : '#3ddc6a';
    g.fillRect(0, y, W, seg - 1);
  }
}
let fbuf = null, peakHold = null;
function drawSpectrum() {
  const cv = $('#spectrum'), dpr = window.devicePixelRatio || 1, r = cv.getBoundingClientRect();
  if (!r.width || !r.height) return;
  if (cv.width !== Math.round(r.width * dpr)) { cv.width = Math.round(r.width * dpr); cv.height = Math.round(r.height * dpr); }
  const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0);
  const W = r.width, H = r.height, ml = 34, mb = 18, mt = 6;
  g.fillStyle = '#0e0f11'; g.fillRect(0, 0, W, H);
  const f0 = 20, f1 = 20000, x = (f) => ml + (W - ml - 6) * Math.log(f / f0) / Math.log(f1 / f0), y = (db) => mt + (H - mt - mb) * clamp(-db / 100, 0, 1);
  g.font = '10px Tahoma, sans-serif';
  for (const f of [50, 100, 200, 500, 1000, 2000, 5000, 10000]) { g.fillStyle = '#23262b'; g.fillRect(Math.round(x(f)), mt, 1, H - mt - mb); g.fillStyle = '#7c818a'; g.fillText(f >= 1000 ? f / 1000 + 'k' : f, x(f) - 8, H - 5); }
  for (const db of [0, -20, -40, -60, -80]) { g.fillStyle = '#23262b'; g.fillRect(ml, Math.round(y(db)), W, 1); g.fillStyle = '#7c818a'; g.fillText(db, 6, y(db) + 4); }
  if (!masterAn) return;
  if (!fbuf) { fbuf = new Float32Array(masterAn.frequencyBinCount); peakHold = new Float32Array(masterAn.frequencyBinCount).fill(-200); }
  masterAn.getFloatFrequencyData(fbuf);
  const df = ctx.sampleRate / masterAn.fftSize;
  const grad = g.createLinearGradient(0, mt, 0, H - mb);
  grad.addColorStop(0, '#8ef5a6cc'); grad.addColorStop(1, '#1d5c33aa');
  g.beginPath(); g.moveTo(x(f0), y(-100));
  let best = -200, bestF = 0;
  for (let px = ml; px < W - 6; px++) {
    const f = f0 * Math.pow(f1 / f0, (px - ml) / (W - ml - 6));
    const k0 = Math.floor(f / df), k1 = Math.max(k0 + 1, Math.floor(f * 1.006 / df));
    let v = -200; for (let k = k0; k < k1 && k < fbuf.length; k++) { v = Math.max(v, fbuf[k]); peakHold[k] = Math.max(peakHold[k] - 0.15, fbuf[k]); }
    if (v > best) { best = v; bestF = f; }
    g.lineTo(px, y(v));
  }
  g.lineTo(W - 6, y(-100)); g.closePath(); g.fillStyle = grad; g.fill();
  g.strokeStyle = '#ffd24a88'; g.lineWidth = 1; g.beginPath();
  for (let px = ml; px < W - 6; px += 2) {
    const f = f0 * Math.pow(f1 / f0, (px - ml) / (W - ml - 6)), k = Math.floor(f / df);
    if (k < peakHold.length) (px === ml ? g.moveTo(px, y(peakHold[k])) : g.lineTo(px, y(peakHold[k])));
  }
  g.stroke();
  $('#an-peak').textContent = best > -90 ? `· loudest near ${bestF < 1000 ? bestF.toFixed(0) + ' Hz' : (bestF / 1000).toFixed(2) + ' kHz'}` : '';
}
let lastInspector = 0;
// Following playback: the arrange view turns a page when the playhead nears its right edge (or jumps back
// at the loop), unless the user scrolled it in the last few seconds; the piano roll moves on to the
// selected track's next clip when the playhead leaves the one it shows
const follow = { auto: false, userAt: -1e9, inClip: false };
function followPlayback(b) {
  if (mainView === 'arrange') {
    const sc = $('#lanes-scroll'), x = (b / BPB) * barW, w = sc.clientWidth;
    if (w > 0 && performance.now() - follow.userAt > 3000 && (x > sc.scrollLeft + w - 48 || x < sc.scrollLeft)) {
      follow.auto = true;
      sc.scrollLeft = Math.max(0, x - 48);
    }
  }
  const c = clipOf(), inside = !!c && b >= c.bar * BPB && b < (c.bar + c.len) * BPB;
  if (inside && roll.view && roll.view.clip === c.id && performance.now() - roll.userAt > 3000) {
    const pb = b - c.bar * BPB, V = roll.view;
    if (pb > V.x0 + V.span - V.span * 0.03 || pb < V.x0) { V.x0 = Math.max(0, pb - V.span * 0.03); if (tab !== 'roll') drawRoll(); }
  }
  if (follow.inClip && !inside && !roll.drag) {
    const t = song.tracks[selTrack], next = t && t.clips.find((k) => b >= k.bar * BPB && b < (k.bar + k.len) * BPB);
    if (next && next !== c) { selClip = next.id; renderDock(); renderArrange(); follow.inClip = true; return; }
  }
  follow.inClip = inside;
}
function frame(now) {
  const b = drawPlayhead();
  if (playing) followPlayback(b);
  if (playing && tab === 'roll') { const c = clipOf(); if (c && b >= c.bar * BPB && b <= (c.bar + c.len) * BPB) drawRoll(); }
  if (ctx) {
    if (mainView === 'stage') for (const t of song.tracks) if (buses.get(t.id) && !document.querySelector(`canvas[data-track="${t.id}"]`)) levelOf(buses.get(t.id).an, t.id);
    for (const cv of document.querySelectorAll('canvas[data-track]')) {
      const id = cv.dataset.track;
      if (id === 'master') { drawMeter(cv, levelOf(masterMeterAn, 'm')); continue; }
      const t = song.tracks.find((x) => String(x.id) === id);
      if (t && buses.get(t.id)) drawMeter(cv, levelOf(buses.get(t.id).an, t.id));
    }
    drawMeter($('#master-meter'), levelOf(masterMeterAn, 'm'));
    if (mainView === 'stage') {
      for (const t of song.tracks) {
        const ring = document.querySelector(`[data-ring="${t.id}"]`);
        if (!ring) continue;
        const u = clamp(((peaks.get(t.id) ?? -90) + 54) / 54, 0, 1);
        ring.setAttribute('r', +ring.dataset.r + 1 + 14 * u); ring.setAttribute('opacity', (0.85 * u).toFixed(2));
      }
      const cm = document.querySelector('#co-meter b');
      if (cm && stageSel && stageSel.type === 'track') cm.style.width = (100 * clamp(((peaks.get(stageSel.id) ?? -90) + 54) / 54, 0, 1)) + '%';
    }
    if (tab === 'analyzer') drawSpectrum();
  }
  const out = engine.outstanding();
  $('#lcd-status').textContent = !engine.cat ? 'loading physics engine' : out ? `rendering · ${out} to go` : `ready · ${engine.rendered} notes`;
  if (now - lastInspector > 500) { lastInspector = now; renderInspector(); }
  requestAnimationFrame(frame);
}


// ================================================================================================
// Stage: a floor plan of the room. Where each player stands, and where the microphone stands and
// points, decide what is heard: each track's sound reaches the microphone through the room's impulse
// response (direct sound, wall reflections, reverberation), computed by audPhysLib's room module.
// ================================================================================================
let mainView = 'stage', stageSel = null;
const SRC_Z = 1.1, MIC_Z = 1.6;  // heights above the floor [m]
const irTimers = new Map();
let roomT60 = null;

function stageIR(t, immediate) {
  if (!ctx || !engine.cat || !song.stage || !t.pos) return;
  const go = () => {
    const S = song.stage, r = S.room, m = S.mic;
    engine.room({ lx: r.w, ly: r.d, lz: r.h, walls: wallsOf(r), sx: t.pos.x, sy: t.pos.y, sz: SRC_Z, mx: m.x, my: m.y, mz: MIC_Z, facing: m.facing, kind: m.kind, seed: t.id, inst: engine.byId[t.inst].index, yaw: t.facing ?? 0 }, (d) => {
      const b = buses.get(t.id);
      if (!b || !d.L || ctx.sampleRate !== 48000) return;
      const buf = ctx.createBuffer(2, d.L.length, 48000);
      buf.copyToChannel(d.L, 0); buf.copyToChannel(d.R, 1);
      const k = b.active === 0 ? 1 : 0, now = ctx.currentTime;
      b.conv[k].buffer = buf;
      b.wet[k].gain.cancelScheduledValues(now); b.wet[k].gain.setTargetAtTime(1, now, 0.03);
      if (b.active >= 0) { b.wet[b.active].gain.cancelScheduledValues(now); b.wet[b.active].gain.setTargetAtTime(0, now, 0.03); }
      const first = b.active < 0, newT60 = roomT60 == null || Math.abs(roomT60 - d.t60) > 0.005;
      b.active = k; roomT60 = d.t60;
      if (first) applyMix();
      if (newT60 && !frozenGeom) renderStage();
      if (stageSel && stageSel.type === 'mic') renderCallout();
      if (stageSel && stageSel.type === 'room') updateRoomRead();
    }, 'stage|' + t.id);
  };
  clearTimeout(irTimers.get(t.id));
  if (immediate) go(); else irTimers.set(t.id, setTimeout(go, 90));
}
function stageAll(immediate) { for (const t of song.tracks) stageIR(t, immediate); }

function micFacingVec() { const f = song.stage.mic.facing; return [Math.cos(f), Math.sin(f)]; }
function geometryOf(t) {
  const m = song.stage.mic, dx = t.pos.x - m.x, dy = t.pos.y - m.y, dz = SRC_Z - MIC_Z;
  const R = Math.hypot(dx, dy, dz);
  const [fx, fy] = micFacingVec();
  // angle from the microphone's axis; positive = to its left (y-down floor plan: left = (fy, -fx))
  const ang = Math.atan2(dx * fy - dy * fx, dx * fx + dy * fy) * 180 / Math.PI;
  return { R, ang, delay: R / 343 * 1000, level: 20 * Math.log10(1 / Math.max(R, 0.05)) };
}

// While a wall is dragged the plan keeps its scale (frozenGeom), so the wall stays under the pointer;
// it is fitted to the new size when the drag ends
let frozenGeom = null;
function makeGeom(g, ox, oy) { return { ...g, ox, oy, X: (x) => ox + x * g.s, Y: (y) => oy + y * g.s, x: (px) => (px - ox) / g.s, y: (py) => (py - oy) / g.s }; }
function stageGeom() {
  if (frozenGeom) return frozenGeom;
  const svg = $('#stage-svg'), r = svg.getBoundingClientRect(), S = song.stage.room;
  const wide = r.width >= 720;
  const panelW = stageSel && wide ? Math.min(430, Math.max(330, r.width * 0.4)) : 0;
  const panelH = stageSel && !wide ? Math.min(r.height * 0.58, 320) : 0;
  const padL = 26, padT = 22, padR = 18 + (panelW ? panelW + 40 : 0), padB = 34 + panelH;
  const s = Math.max(4, Math.min((r.width - padL - padR) / S.w, (r.height - padT - padB) / S.d));
  const ox = padL + Math.max(0, (r.width - padL - padR - s * S.w) / 2), oy = padT + Math.max(0, (r.height - padT - padB - s * S.d) / 2);
  return { W: r.width, H: r.height, s, ox, oy, wide, panelW, panelH, X: (x) => ox + x * s, Y: (y) => oy + y * s, x: (px) => (px - ox) / s, y: (py) => (py - oy) / s };
}
const GLYPH = { piano: 'Pn', guitar: 'Gt', marimba: 'Mb', glock: 'Gl', timpani: 'Tp', clarinet: 'Cl', violin: 'Vn', viola: 'Va', cello: 'Vc', cymbal: 'Cy', kick: 'BD', snare: 'SD', tom: 'TT', hihat: 'HH' };
const esc = (s) => String(s).replace(/[&<>"']/g, (ch) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[ch]));

function lobePath(cx, cy, axis, a, R) {
  let d = '';
  for (let k = 0; k <= 72; k++) {
    const th = (k / 72) * 2 * Math.PI, g = Math.abs((1 - a) + a * Math.cos(th));
    const x = cx + R * g * Math.cos(axis + th), y = cy + R * g * Math.sin(axis + th);
    d += (k ? 'L' : 'M') + x.toFixed(1) + ' ' + y.toFixed(1);
  }
  return d + 'Z';
}

// Radiation patterns, fetched from the engine per instrument and elevation (1 degree steps)
const patterns = new Map();
function elevationOf(t) { const m = song.stage.mic; return Math.round(Math.atan2(MIC_Z - SRC_Z, Math.max(0.1, Math.hypot(m.x - t.pos.x, m.y - t.pos.y))) * 180 / Math.PI); }
function patternOf(t) {
  const key = `${t.inst}|${elevationOf(t)}`;
  const p = patterns.get(key);
  if (p) return p.data ? p : null;
  patterns.set(key, {});
  engine.pattern(t.inst, elevationOf(t) * Math.PI / 180, (d) => { patterns.set(key, d); renderStage(); if (stageSel && stageSel.type === 'track') refreshReadout(); });
  return null;
}
// gain toward the microphone in band b (1 = what an omni source of the same power gives)
function gainToMic(t, b) {
  const p = patternOf(t); if (!p) return null;
  const m = song.stage.mic;
  let az = Math.atan2(m.y - t.pos.y, m.x - t.pos.x) - (t.facing ?? 0);
  az = ((az % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI);
  const k = az / (2 * Math.PI) * 72, i0 = Math.floor(k) % 72, i1 = (i0 + 1) % 72, w = k - Math.floor(k);
  return p.data[b * 72 + i0] * (1 - w) + p.data[b * 72 + i1] * w;
}
function lobeOf(t, b, cx, cy, r0) {
  const p = patternOf(t); if (!p) return '';
  let d = '';
  for (let i = 0; i <= 72; i++) {
    const g = p.data[b * 72 + (i % 72)], a = (t.facing ?? 0) + (i / 72) * 2 * Math.PI, r = Math.min(r0 * 2.6, r0 * g);
    d += (i ? 'L' : 'M') + (cx + r * Math.cos(a)).toFixed(1) + ' ' + (cy + r * Math.sin(a)).toFixed(1);
  }
  return d + 'Z';
}

function renderStage() {
  if (mainView !== 'stage' || !engine.cat) return;
  const svg = $('#stage-svg'), G = stageGeom(), S = song.stage, R = S.room, m = S.mic;
  if (!G.W) return;
  let o = '';
  // floor, boards, metre grid, walls
  o += `<rect class="st-floor" x="${G.X(0)}" y="${G.Y(0)}" width="${R.w * G.s}" height="${R.d * G.s}"/>`;
  for (let y = 0.25; y < R.d; y += 0.25) o += `<line class="st-board" x1="${G.X(0)}" x2="${G.X(R.w)}" y1="${G.Y(y)}" y2="${G.Y(y)}"/>`;
  for (let x = 1; x < R.w; x++) o += `<line class="st-grid" x1="${G.X(x)}" x2="${G.X(x)}" y1="${G.Y(0)}" y2="${G.Y(R.d)}"/>`;
  for (let y = 1; y < R.d; y++) o += `<line class="st-grid" x1="${G.X(0)}" x2="${G.X(R.w)}" y1="${G.Y(y)}" y2="${G.Y(y)}"/>`;
  // the floor's material as a tint; each wall drawn in its material's colour, with a wide invisible
  // strip to grab (drag to move the wall; a click opens the room), and handles at the corners
  if (typeof R.surfaces.floor !== 'number') o += `<rect pointer-events="none" x="${G.X(0)}" y="${G.Y(0)}" width="${R.w * G.s}" height="${R.d * G.s}" fill="${surfaceColor(R.surfaces.floor)}" opacity=".13"/>`;
  const roomSel = stageSel && stageSel.type === 'room';
  const sides = { left: [0, 0, 0, R.d], right: [R.w, 0, R.w, R.d], top: [0, 0, R.w, 0], bottom: [0, R.d, R.w, R.d] };
  for (const [side, [x1, y1, x2, y2]] of Object.entries(sides)) {
    const on = roomSel && stageSel.surface === side, v = R.surfaces[side], label = SURFACES.find(([k]) => k === side)[1];
    if (on) o += `<line pointer-events="none" x1="${G.X(x1)}" y1="${G.Y(y1)}" x2="${G.X(x2)}" y2="${G.Y(y2)}" stroke="#ffd24a" stroke-width="10" stroke-linecap="square" opacity=".75"/>`;
    o += `<line class="st-side" pointer-events="none" x1="${G.X(x1)}" y1="${G.Y(y1)}" x2="${G.X(x2)}" y2="${G.Y(y2)}" stroke="${surfaceColor(v)}"/>`;
    o += `<line class="st-grab ${side === 'left' || side === 'right' ? 'ew' : 'ns'}" data-kind="wall" data-side="${side}" x1="${G.X(x1)}" y1="${G.Y(y1)}" x2="${G.X(x2)}" y2="${G.Y(y2)}"><title>${label}: ${esc(surfaceName(v))}. Drag to move it; click for the room.</title></line>`;
  }
  for (const [cx, cy, sx, sy] of [[0, 0, 'left', 'top'], [R.w, 0, 'right', 'top'], [0, R.d, 'left', 'bottom'], [R.w, R.d, 'right', 'bottom']])
    o += `<rect class="st-corner ${(sx === 'left') === (sy === 'top') ? 'nwse' : 'nesw'}" data-kind="corner" data-sides="${sx},${sy}" x="${G.X(cx) - 5}" y="${G.Y(cy) - 5}" width="10" height="10"><title>Drag to resize the room</title></rect>`;
  const preset = ROOM_PRESETS[R.preset] ? ROOM_PRESETS[R.preset].name + ', ' : '';
  o += `<text class="st-dim" data-kind="room" x="${G.X(0)}" y="${G.Y(R.d) + 18}">${esc(preset)}${+R.w.toFixed(1)} × ${+R.d.toFixed(1)} m, ${+R.h.toFixed(1)} m high${roomT60 ? ` · reverberation ${roomT60.toFixed(2)} s` : ''}${S.on ? '' : ' · room off (direct mix)'} <tspan class="st-link">Room…</tspan></text>`;
  // selected track: dashed ray from the microphone
  const sel = stageSel && stageSel.type === 'track' ? song.tracks.find((t) => t.id === stageSel.id) : null;
  if (sel) {
    const g = geometryOf(sel);
    o += `<line class="st-ray" pointer-events="none" x1="${G.X(m.x)}" y1="${G.Y(m.y)}" x2="${G.X(sel.pos.x)}" y2="${G.Y(sel.pos.y)}"/>`;
    o += `<text class="st-raylbl" pointer-events="none" x="${(G.X(m.x) + G.X(sel.pos.x)) / 2 + 6}" y="${(G.Y(m.y) + G.Y(sel.pos.y)) / 2}">${g.R.toFixed(2)} m</text>`;
  }
  // microphone: pickup pattern, body, rotation handle
  const mx = G.X(m.x), my = G.Y(m.y), lobeR = clamp(G.s * 1.1, 26, 46), mr = clamp(G.s * 0.55, 14, 22);
  const [fx, fy] = micFacingVec();
  if (m.kind === 1) {
    for (const s of [1, -1]) o += `<circle class="st-lobe" pointer-events="none" cx="${mx + s * 10 * fy}" cy="${my - s * 10 * fx}" r="${lobeR * 0.75}"/>`;
  } else {
    const a = m.kind === 2 ? 1 : 0.5;
    for (const s of [1, -1]) o += `<path class="st-lobe" pointer-events="none" d="${lobePath(mx, my, m.facing - s * Math.PI / 4, a, lobeR)}"/>`;
  }
  const hx = mx + (lobeR + 18) * fx, hy = my + (lobeR + 18) * fy;
  o += `<g class="st-mic" data-kind="mic"><line x1="${mx}" y1="${my}" x2="${hx}" y2="${hy}" stroke="#d9dce1" stroke-width="2"/>
    <circle data-kind="mic-rot" cx="${hx}" cy="${hy}" r="8" fill="#ffd24a" stroke="#000" style="cursor:crosshair"/>
    <circle data-kind="mic" cx="${mx}" cy="${my}" r="${mr}" fill="#2d3036" stroke="${stageSel && stageSel.type === 'mic' ? '#ffd24a' : '#d9dce1'}" stroke-width="2.5"/>
    <g transform="translate(${mx} ${my})" pointer-events="none" fill="none" stroke="#e6e9ee" stroke-width="2">
      <g transform="scale(${(mr / 22).toFixed(2)})"><path d="M-6 -2 V-11 a6 6 0 0 1 12 0 V-2 Z" fill="#9aa0a8"/><path d="M-5 -2 h10 v4 h-10 Z"/><path d="M0 2 v6 M-6 9 h12"/></g></g></g>`;
  // instruments
  const rd = clamp(G.s * 0.42, 10, 17), r0 = clamp(G.s * 0.75, 16, 30);
  // radiation: 4 kHz band solid, 250 Hz band dashed, scaled so that an omni source draws a circle of r0
  song.tracks.forEach((t) => {
    const x = G.X(t.pos.x), y = G.Y(t.pos.y), on = sel === t;
    const hi = lobeOf(t, 2, x, y, r0), lo = lobeOf(t, 0, x, y, r0);
    if (hi) o += `<path pointer-events="none" d="${hi}" fill="${COLOR[t.inst]}${on ? '30' : '14'}" stroke="${COLOR[t.inst]}" stroke-opacity="${on ? 0.9 : 0.35}" stroke-width="1.2"/>`;
    if (lo && on) o += `<path pointer-events="none" d="${lo}" fill="none" stroke="${COLOR[t.inst]}" stroke-opacity=".8" stroke-dasharray="3 3" stroke-width="1.2"/>`;
  });
  song.tracks.forEach((t, i) => {
    // the label goes on the side the player turns away from, clear of the facing handle
    const x = G.X(t.pos.x), y = G.Y(t.pos.y), ly = Math.sin(t.facing ?? 0) > 0 ? y - rd - 7 : y + rd + 15;
    const cls = 'st-inst' + (sel === t ? ' sel' : '') + (t.mute ? ' muted' : '');
    o += `<g class="${cls}" data-kind="inst" data-id="${t.id}">
      <circle class="ring" data-ring="${t.id}" data-r="${rd}" cx="${x}" cy="${y}" r="${rd + 1}" fill="none" stroke="${COLOR[t.inst]}" stroke-width="2" opacity="0"/>
      <circle class="body" cx="${x}" cy="${y}" r="${rd}" fill="${COLOR[t.inst]}" stroke="#000" stroke-width="1.5"/>
      <text x="${x}" y="${y + 4}">${rd >= 13 ? GLYPH[t.inst] || '' : ''}</text>
      <text class="lbl" x="${x}" y="${ly}">${esc(t.name)}</text>
      <line x1="${x + rd * Math.cos(t.facing ?? 0)}" y1="${y + rd * Math.sin(t.facing ?? 0)}" x2="${x + (rd + 11) * Math.cos(t.facing ?? 0)}" y2="${y + (rd + 11) * Math.sin(t.facing ?? 0)}" stroke="#e6e9ee" stroke-width="2"/>
      <circle data-kind="inst-rot" data-id="${t.id}" cx="${x + (rd + 13) * Math.cos(t.facing ?? 0)}" cy="${y + (rd + 13) * Math.sin(t.facing ?? 0)}" r="${sel === t ? 6 : 4.5}" fill="#e6e9ee" stroke="#000" style="cursor:crosshair"><title>Turn ${esc(t.name)}</title></circle></g>`;
  });
  // callout: the wedge from the selected thing to the panel, as two lines to the panel's near corners
  const co = $('#callout');
  if (stageSel) {
    let px, py;
    if (stageSel.type === 'mic') { px = mx; py = my; }
    else if (stageSel.type === 'room') {
      const mid = { left: [0, R.d / 2], right: [R.w, R.d / 2], top: [R.w / 2, 0], bottom: [R.w / 2, R.d] }[stageSel.surface] || [R.w / 2, R.d / 2];
      px = G.X(mid[0]); py = G.Y(mid[1]);
    } else { px = G.X(sel.pos.x); py = G.Y(sel.pos.y); }
    let L, T, Wd, Ht, c1, c2;
    if (G.wide) { Wd = G.panelW; L = G.W - Wd - 12; T = 12; Ht = G.H - 24; c1 = [L, T]; c2 = [L, T + Ht]; }
    else { L = 10; Wd = G.W - 20; Ht = G.panelH; T = G.H - Ht - 8; c1 = [L, T]; c2 = [L + Wd, T]; }
    o += `<path class="st-wedge" pointer-events="none" d="M${px} ${py} L${c1[0]} ${c1[1]} L${c2[0]} ${c2[1]} Z"/>`;
    Object.assign(co.style, { left: L + 'px', top: T + 'px', width: Wd + 'px', height: Ht + 'px' });
    co.hidden = false;
  } else co.hidden = true;
  svg.innerHTML = o;
  $('#stage-hint').hidden = !!stageSel && !G.wide;
}

function selectOnStage(sel) {
  stageSel = sel;
  if (sel && sel.type === 'track') {
    const ti = song.tracks.findIndex((t) => t.id === sel.id);
    if (ti >= 0 && ti !== selTrack) { selectTrack(ti); }
  }
  renderStage(); renderCallout();
}

function sliderRow(label, min, max, step, value, fmt, oninput, onchange) {
  const row = el('div', 'co-row');
  const lab = el('label', null, label);
  const inp = el('input'); inp.type = 'range'; inp.min = min; inp.max = max; inp.step = step; inp.value = value;
  const out = el('output', null, fmt(+value));
  inp.oninput = () => { out.textContent = fmt(+inp.value); oninput(+inp.value); };
  if (onchange) inp.onchange = () => onchange(+inp.value);
  lab.htmlFor = inp.id = 'co-' + label.toLowerCase().replace(/[^a-z]+/g, '-');
  row.append(lab, inp, out);
  return row;
}

function renderCallout() {
  const top = $('#co-tooling'), bottom = $('#co-mods');
  top.innerHTML = ''; bottom.innerHTML = '';
  $('#callout').classList.toggle('room', !!stageSel && stageSel.type === 'room');
  if (!stageSel || !engine.cat) return;
  $('#co-top-title').textContent = stageSel.type === 'room' ? 'Room' : stageSel.type === 'mic' ? 'Recording' : 'DAW tooling';
  if (stageSel.type === 'mic') return renderMicCallout(top, bottom);
  if (stageSel.type === 'room') return renderRoomCallout(top, bottom);
  const t = song.tracks.find((x) => x.id === stageSel.id);
  if (!t) { stageSel = null; renderStage(); return; }
  const info = engine.byId[t.inst];
  $('#co-mod-title').textContent = `Instrument modifications · ${info.name}`;
  // ---- DAW tooling
  const head = el('div', 'co-head');
  const chip = el('i'); chip.style.background = COLOR[t.inst];
  const name = el('input'); name.value = t.name; name.setAttribute('aria-label', 'Track name');
  name.onchange = () => { t.name = name.value.trim() || info.name; renderStage(); renderArrange(); renderMixer(); changed(false); };
  const mb = el('button', 'ms m' + (t.mute ? ' on' : ''), 'M'), sb = el('button', 'ms s' + (t.solo ? ' on' : ''), 'S');
  mb.title = 'Mute'; sb.title = 'Solo';
  mb.onclick = () => { t.mute = !t.mute; applyMix(); renderCallout(); renderStage(); renderArrange(); changed(false); };
  sb.onclick = () => { t.solo = !t.solo; applyMix(); renderCallout(); renderArrange(); changed(false); };
  head.append(chip, name, mb, sb);
  top.append(head);
  const irow = el('div', 'co-row'); const il = el('label', null, 'Instrument'); const isel = instrumentSelect(t);
  isel.id = 'co-instrument'; il.htmlFor = 'co-instrument'; irow.append(il, isel); top.append(irow);
  top.append(sliderRow('Volume', -40, 6, 0.5, t.vol, (v) => (v > 0 ? '+' : '') + v.toFixed(1) + ' dB', (v) => { t.vol = v; applyMix(); }, () => { renderMixer(); changed(false); }));
  const mrow = el('div', 'co-row'); mrow.append(el('label', null, 'Level'));
  const meter = el('div', 'co-meter'); meter.append(el('b')); meter.id = 'co-meter'; mrow.append(meter); top.append(mrow);
  const read = el('div', 'co-read'); read.id = 'co-geo'; top.append(read);
  const deg = (r) => Math.round(((r * 180 / Math.PI) % 360 + 540) % 360 - 180);
  const frow = sliderRow('Faces', -180, 180, 1, deg(t.facing ?? 0), (v) => v + '°', (v) => { t.facing = v * Math.PI / 180; renderStage(); stageIR(t); refreshReadout(); }, () => changed(false));
  const face = el('button', 'sbtn', 'Face the mic');
  face.onclick = () => { t.facing = faceMic(song.stage, t.pos); stageIR(t, true); renderStage(); renderCallout(); changed(false); };
  frow.append(face);
  top.append(frow);
  const clips = el('div', 'co-clips');
  for (const cl of t.clips) {
    const r = el('div', 'co-clip');
    const n = cl.notes.filter((x) => x.s < cl.len * BPB).length;
    r.append(el('span', null, `${cl.name} · bars ${cl.bar + 1}-${cl.bar + cl.len} · ${n} notes`));
    const ed = el('button', 'sbtn', 'Edit');
    ed.onclick = () => { selClip = cl.id; tab = 'roll'; renderDock(); renderArrange(); };
    r.append(ed); clips.append(r);
  }
  const actions = el('div', 'co-row');
  const add = el('button', 'sbtn', '+ Clip'); add.onclick = () => { addClip(song.tracks.indexOf(t), Math.floor(posBeat / BPB)); renderCallout(); };
  const aud = el('button', 'sbtn', 'Audition'); aud.title = 'Play one note of this track through the room';
  aud.onclick = () => { const c0 = t.clips[0]; const p = c0 && c0.notes.length ? c0.notes[0].p : Math.round((info.lowest + info.highest) / 2); audition(p, 0.75, true); };
  const del = el('button', 'sbtn', 'Remove'); del.title = 'Remove this track (Ctrl+Z puts it back)';
  del.onclick = () => removeTrack(t);
  actions.append(add, aud, del);
  top.append(clips, actions);
  // ---- Instrument modifications
  bottom.append(controlsOf(t));
  refreshReadout();
}

function renderMicCallout(top, bottom) {
  const S = song.stage, m = S.mic, R = S.room;
  $('#co-mod-title').textContent = 'Room modifications';
  const head = el('div', 'co-head');
  const chip = el('i'); chip.style.background = '#d9dce1';
  head.append(chip, el('b', null, 'Microphone'));
  top.append(head);
  const row = el('div', 'co-row');
  const lab = el('label', null, 'Pair'); const sel = el('select'); sel.id = 'co-pair'; lab.htmlFor = 'co-pair';
  [['XY cardioids, 90°', 0], ['Spaced omnis, 40 cm', 1], ['Blumlein figure-8s', 2]].forEach(([n, v]) => { const op = el('option', null, n); op.value = v; if (v === m.kind) op.selected = true; sel.append(op); });
  sel.onchange = () => { m.kind = +sel.value; renderStage(); stageAll(true); changed(false); };
  row.append(lab, sel); top.append(row);
  const deg = (r) => Math.round(((r * 180 / Math.PI) % 360 + 540) % 360 - 180);
  top.append(sliderRow('Facing', -180, 180, 1, deg(m.facing), (v) => v + '°', (v) => { m.facing = v * Math.PI / 180; renderStage(); stageAll(); }, () => changed(false)));
  top.append(sliderRow('Mic gain', 0, 24, 0.5, m.gain, (v) => '+' + v.toFixed(1) + ' dB', (v) => { m.gain = v; applyMix(); }, () => changed(false)));
  const sw = el('div', 'co-row'); const cb = el('input'); cb.type = 'checkbox'; cb.checked = S.on; cb.id = 'co-room-on';
  const cl = el('label', null, 'Hear the room (off: dry tracks, panned)'); cl.htmlFor = 'co-room-on'; cl.style.minWidth = '0';
  cb.onchange = () => { setRoomOn(cb.checked); };
  sw.append(cb, cl); top.append(sw);
  // the room: a summary here, everything in its own panel
  $('#co-mod-title').textContent = 'Room';
  const read = el('div', 'co-read'); read.id = 'co-room-read'; bottom.append(read);
  const go = el('button', 'sbtn', 'Room size and surfaces…'); go.onclick = () => selectOnStage({ type: 'room' });
  bottom.append(go);
  updateRoomRead();
}

// Pushes everything on the floor back inside the room after it shrank
function keepInRoom() {
  const R = song.stage.room, m = song.stage.mic;
  for (const t of song.tracks) { t.pos.x = clamp(t.pos.x, 0.4, R.w - 0.4); t.pos.y = clamp(t.pos.y, 0.4, R.d - 0.4); }
  m.x = clamp(m.x, 0.4, R.w - 0.4); m.y = clamp(m.y, 0.4, R.d - 0.4);
}
function roomEdited() { song.stage.room.preset = 'custom'; const p = $('#co-preset'); if (p) p.value = 'custom'; }
function applyPreset(key) {
  const S = song.stage, R = S.room, n = presetRoom(key);
  // the microphone keeps its place relative to the room; the players keep their places around it (the
  // ensemble does not stretch with a bigger room), pushed inside if the room is smaller
  const mx = S.mic.x * n.w / R.w, my = S.mic.y * n.d / R.d, dx = mx - S.mic.x, dy = my - S.mic.y;
  for (const t of song.tracks) { t.pos.x += dx; t.pos.y += dy; }
  S.mic.x = mx; S.mic.y = my;
  S.room = n;
  keepInRoom();
  renderStage(); renderCallout(); stageAll(); changed(false);
  status(`Room: ${ROOM_PRESETS[key].name}, ${n.w} × ${n.d} × ${n.h} m.`);
}

function renderRoomCallout(top, bottom) {
  const R = song.stage.room;
  $('#co-mod-title').textContent = 'Surfaces';
  // presets
  const row = el('div', 'co-row');
  const lab = el('label', null, 'Preset'); const sel = el('select'); sel.id = 'co-preset'; lab.htmlFor = 'co-preset';
  for (const [k, p] of Object.entries(ROOM_PRESETS)) { const op = el('option', null, p.name); op.value = k; sel.append(op); }
  const cu = el('option', null, 'Custom'); cu.value = 'custom'; cu.disabled = true; sel.append(cu);
  sel.value = R.preset;
  sel.onchange = () => applyPreset(sel.value);
  row.append(lab, sel); top.append(row);
  // size
  const resize = () => { keepInRoom(); roomEdited(); renderStage(); stageAll(); updateRoomRead(); };
  for (const [key, label] of [['w', 'Width'], ['d', 'Depth'], ['h', 'Height']])
    top.append(sliderRow(label, ROOM_MIN[key], ROOM_MAX[key], key === 'h' ? 0.1 : 0.5, R[key], (v) => v.toFixed(1) + ' m', (v) => { R[key] = v; resize(); }, () => changed(false)));
  const read = el('div', 'co-read'); read.id = 'co-room-read'; top.append(read);
  const chart = el('div', 'rt-chart'); chart.id = 'co-rt-chart'; top.append(chart);
  // surfaces
  for (const [key, label] of SURFACES) {
    const r = el('div', 'co-row surf' + (stageSel.surface === key ? ' hot' : ''));
    const l = el('label', null, label), sw = el('i', 'swatch'), sl = el('select');
    sl.id = 'co-surf-' + key; l.htmlFor = sl.id;
    sw.style.background = surfaceColor(R.surfaces[key]);
    if (typeof R.surfaces[key] === 'number') { const op = el('option', null, surfaceName(R.surfaces[key])); op.value = 'flat'; sl.append(op); }
    for (const [mk, m] of Object.entries(MATERIALS)) { const op = el('option', null, m.name); op.value = mk; sl.append(op); }
    sl.value = typeof R.surfaces[key] === 'number' ? 'flat' : R.surfaces[key];
    sl.onchange = () => {
      R.surfaces[key] = sl.value; roomEdited();
      sw.style.background = surfaceColor(sl.value);
      stageSel = { type: 'room', surface: key };
      for (const x of bottom.querySelectorAll('.surf')) x.classList.toggle('hot', x === r);
      renderStage(); stageAll(); updateRoomRead(); changed(false);
    };
    sl.onfocus = () => { if (stageSel.surface !== key) { stageSel = { type: 'room', surface: key }; for (const x of bottom.querySelectorAll('.surf')) x.classList.toggle('hot', x === r); renderStage(); } };
    const ab = el('span', 'surf-a'); ab.id = 'co-surf-a-' + key;
    r.append(l, sw, sl, ab); bottom.append(r);
  }
  bottom.append(el('p', 'co-hint', 'Drag the walls or corners on the plan to resize the room; click a wall to pick its material. The percentages: energy absorbed at 125 Hz and at 2 kHz.'));
  updateRoomRead();
  if (stageSel.surface) { const f = $('#co-surf-' + stageSel.surface); if (f) f.scrollIntoView({ block: 'nearest' }); }
}
// The room's numbers: volume and reverberation time by octave (Eyring), as text and a small bar chart
function updateRoomRead() {
  const R = song.stage.room, t = octaveT60(R), V = R.w * R.d * R.h;
  const mean = (a, b) => (t[a] + t[b]) / 2, f = (x) => (x >= 10 ? x.toFixed(0) : x >= 1 ? x.toFixed(1) : x.toFixed(2));
  const r = $('#co-room-read');
  if (r) { r.textContent = `${V.toFixed(0)} m³ · reverberation ${f(mean(2, 3))} s`; r.title = `Bass (125-250 Hz) ${f(mean(0, 1))} s, middle (500 Hz-1 kHz) ${f(mean(2, 3))} s, treble (2-4 kHz) ${f(mean(4, 5))} s`; }
  const c = $('#co-rt-chart');
  if (c) {
    const top = Math.max(...t, 0.5);
    c.innerHTML = '<em>Reverberation<br>by pitch</em>' + t.map((x, k) => `<div class="rt-bar" title="${OCTAVES[k]} Hz: ${x.toFixed(2)} s"><i>${f(x)}</i><b style="height:${(72 * x / top).toFixed(0)}%"></b><span>${OCTAVES[k] >= 1000 ? OCTAVES[k] / 1000 + 'k' : OCTAVES[k]}</span></div>`).join('');
  }
  // the size sliders follow a wall being dragged
  for (const [key, id] of [['w', 'co-width'], ['d', 'co-depth'], ['h', 'co-height']]) {
    const inp = document.getElementById(id);
    if (inp && document.activeElement !== inp && +inp.value !== R[key]) { inp.value = R[key]; inp.nextSibling.textContent = R[key].toFixed(1) + ' m'; }
  }
  for (const [key] of SURFACES) {
    const a = $('#co-surf-a-' + key);
    if (a) { const v = absorptionOf(R.surfaces[key]); a.textContent = `${Math.round(100 * v[0])}–${Math.round(100 * v[4])}%`; a.title = 'Energy absorbed at ' + OCTAVES.map((o, k) => `${o} Hz ${Math.round(100 * v[k])}%`).join(', '); }
  }
}

function setRoomOn(on) {
  song.stage.on = on;
  $('#room-on').checked = on;
  applyMix(); renderStage(); if (stageSel && stageSel.type === 'mic') renderCallout();
  changed(false);
  status(on ? 'Hearing the room: placement, the microphone and the walls shape the sound.' : 'Room off: dry tracks, panned in the mixer.');
}

function setMainView(v) {
  mainView = v;
  $('#app').classList.toggle('stage-mode', v === 'stage');
  requestAnimationFrame(() => { if (tab === 'roll') drawRoll(); });
  for (const b of document.querySelectorAll('.segb[data-main]')) b.classList.toggle('on', b.dataset.main === v);
  $('#stage').hidden = v !== 'stage';
  document.querySelector('.arr-body').hidden = v !== 'arrange';
  $('#zoom-box').hidden = v !== 'arrange';
  for (const id of ['#btn-add-clip', '#btn-dup-clip', '#btn-del-clip']) $(id).hidden = v !== 'arrange';
  $('#btn-room').hidden = v !== 'stage';
  if (v === 'stage') renderStage(); else renderArrange();
}
for (const b of document.querySelectorAll('.segb[data-main]')) b.onclick = () => setMainView(b.dataset.main);
$('#room-on').onchange = (e) => setRoomOn(e.target.checked);
$('#btn-room').onclick = () => { if (mainView !== 'stage') setMainView('stage'); selectOnStage(stageSel && stageSel.type === 'room' ? null : { type: 'room' }); };

// dragging on the floor plan
{
  const svg = $('#stage-svg');
  let drag = null;
  svg.addEventListener('pointerdown', (e) => {
    if (!engine.cat) return;
    const k = e.target.closest('[data-kind]');
    const G = stageGeom(), r = svg.getBoundingClientRect();
    const px = e.clientX - r.left, py = e.clientY - r.top;
    if (!k) { selectOnStage(null); return; }
    svg.setPointerCapture(e.pointerId);
    const kind = e.target.dataset.kind || k.dataset.kind;
    if (kind === 'inst-rot') {
      const t = song.tracks.find((x) => String(x.id) === e.target.dataset.id);
      drag = { kind, t, moved: false };
      if (!stageSel || stageSel.id !== t.id) selectOnStage({ type: 'track', id: t.id });
    } else if (kind === 'inst') {
      const t = song.tracks.find((x) => String(x.id) === k.dataset.id);
      drag = { kind, t, dx: G.x(px) - t.pos.x, dy: G.y(py) - t.pos.y, moved: false };
      ensureAudio(); ctx.resume();
      if (!stageSel || stageSel.id !== t.id) selectOnStage({ type: 'track', id: t.id });
    } else if (kind === 'mic-rot') {
      drag = { kind, moved: false };
    } else if (kind === 'wall' || kind === 'corner') {
      // move one wall (or two, from a corner); everything else stays where it is on the plan
      const sides = kind === 'wall' ? [e.target.dataset.side] : e.target.dataset.sides.split(',');
      const R = song.stage.room, m = song.stage.mic;
      drag = { kind: 'walls', sides, x0: G.x(px), y0: G.y(py), w0: R.w, d0: R.d, G0: G, moved: false,
        pos: song.tracks.map((t) => ({ t, x: t.pos.x, y: t.pos.y })), mic: { x: m.x, y: m.y } };
      if (kind === 'wall' && !(stageSel && stageSel.type === 'room' && stageSel.surface === sides[0])) selectOnStage({ type: 'room', surface: sides[0] });
      else if (kind === 'corner' && !(stageSel && stageSel.type === 'room')) selectOnStage({ type: 'room' });
    } else if (kind === 'room') {
      svg.releasePointerCapture(e.pointerId);
      selectOnStage({ type: 'room' });
    } else {
      const m = song.stage.mic;
      drag = { kind: 'mic', dx: G.x(px) - m.x, dy: G.y(py) - m.y, moved: false };
      if (!stageSel || stageSel.type !== 'mic') selectOnStage({ type: 'mic' });
    }
  });
  svg.addEventListener('pointermove', (e) => {
    if (!drag) return;
    const G = stageGeom(), r = svg.getBoundingClientRect(), R = song.stage.room, m = song.stage.mic;
    const x = G.x(e.clientX - r.left), y = G.y(e.clientY - r.top);
    drag.moved = true;
    if (drag.kind === 'inst-rot') {
      drag.t.facing = Math.atan2(y - drag.t.pos.y, x - drag.t.pos.x);
      stageIR(drag.t);
    } else if (drag.kind === 'inst') {
      drag.t.pos.x = clamp(x - drag.dx, 0.4, R.w - 0.4); drag.t.pos.y = clamp(y - drag.dy, 0.4, R.d - 0.4);
      stageIR(drag.t);
    } else if (drag.kind === 'mic') {
      m.x = clamp(x - drag.dx, 0.4, R.w - 0.4); m.y = clamp(y - drag.dy, 0.4, R.d - 0.4);
      stageAll();
    } else if (drag.kind === 'walls') {
      // positions measured from the drag's start, in the start's (held) scale; half-metre steps
      const G0 = drag.G0, wx = G0.x(e.clientX - r.left), wy = G0.y(e.clientY - r.top);
      const snap = (v) => Math.round(v * 2) / 2;
      let shiftX = 0, shiftY = 0, w = drag.w0, d = drag.d0;
      for (const side of drag.sides) {
        if (side === 'right') w = clamp(snap(drag.w0 + wx - drag.x0), ROOM_MIN.w, ROOM_MAX.w);
        if (side === 'bottom') d = clamp(snap(drag.d0 + wy - drag.y0), ROOM_MIN.d, ROOM_MAX.d);
        if (side === 'left') { w = clamp(snap(drag.w0 - (wx - drag.x0)), ROOM_MIN.w, ROOM_MAX.w); shiftX = drag.w0 - w; }
        if (side === 'top') { d = clamp(snap(drag.d0 - (wy - drag.y0)), ROOM_MIN.d, ROOM_MAX.d); shiftY = drag.d0 - d; }
      }
      // moving the left or top wall moves the room's origin: coordinates shift, the plan does not
      R.w = w; R.d = d;
      for (const p of drag.pos) { p.t.pos.x = p.x - shiftX; p.t.pos.y = p.y - shiftY; }
      m.x = drag.mic.x - shiftX; m.y = drag.mic.y - shiftY;
      keepInRoom();
      frozenGeom = makeGeom(G0, G0.ox + shiftX * G0.s, G0.oy + shiftY * G0.s);
      roomEdited();
      stageAll();
    } else {
      m.facing = Math.atan2(y - m.y, x - m.x);
      stageAll();
    }
    renderStage();
    if (stageSel) refreshReadout();
  });
  const end = () => {
    const walls = drag && drag.kind === 'walls';
    frozenGeom = null;
    if (drag && drag.moved) { changed(false); renderCallout(); if (walls) { renderStage(); status(`Room resized to ${song.stage.room.w} × ${song.stage.room.d} m.`); } }
    drag = null;
  };
  svg.addEventListener('pointerup', end);
  svg.addEventListener('pointercancel', end);
  new ResizeObserver(() => renderStage()).observe(svg);
  // an instrument dragged from the list: onto a player, it swaps; onto the floor, it joins the stage there
  const instOf = (e) => (e.dataTransfer && [...e.dataTransfer.types].includes('text/x-audphys-inst'));
  svg.addEventListener('dragover', (e) => {
    if (!instOf(e)) return;
    e.preventDefault(); e.dataTransfer.dropEffect = 'copy';
    const k = e.target.closest('[data-kind="inst"]');
    for (const g of svg.querySelectorAll('.st-inst')) g.classList.toggle('drop', g === k);
  });
  svg.addEventListener('dragleave', () => { for (const g of svg.querySelectorAll('.st-inst.drop')) g.classList.remove('drop'); });
  svg.addEventListener('drop', (e) => {
    const inst = e.dataTransfer.getData('text/x-audphys-inst');
    if (!inst || !(engine.byId[inst] || customOf(inst))) return;
    e.preventDefault();
    const k = e.target.closest('[data-kind="inst"]');
    if (k) { const t = song.tracks.find((x) => String(x.id) === k.dataset.id); if (t) { selectOnStage({ type: 'track', id: t.id }); changeInstrument(t, inst); } return; }
    const G = stageGeom(), r = svg.getBoundingClientRect();
    addTrack(inst, { x: G.x(e.clientX - r.left), y: G.y(e.clientY - r.top) });
  });
}
function refreshReadout() {
  if (!stageSel) return;
  if (stageSel.type === 'room') { updateRoomRead(); return; }
  if (stageSel.type === 'mic') {
    const f = document.getElementById('co-facing');
    if (f) { const v = Math.round(((song.stage.mic.facing * 180 / Math.PI) % 360 + 540) % 360 - 180); f.value = v; f.nextSibling.textContent = v + '°'; }
    return;
  }
  const t = song.tracks.find((x) => x.id === stageSel.id), r = document.getElementById('co-geo');
  if (!t || !r) return;
  const g = geometryOf(t);
  const side = Math.abs(g.ang) < 3 ? 'straight ahead' : `${Math.abs(g.ang).toFixed(0)}° ${g.ang > 0 ? 'left' : 'right'}${Math.abs(g.ang) > 90 ? ' (behind)' : ''}`;
  const m = song.stage.mic;
  let off = (Math.atan2(m.y - t.pos.y, m.x - t.pos.x) - (t.facing ?? 0)) * 180 / Math.PI;
  off = Math.round(((off % 360) + 540) % 360 - 180);
  const db = (b) => { const v = gainToMic(t, b); return v == null ? '…' : (v < 1e-4 ? '< -80' : (20 * Math.log10(v) >= 0 ? '+' : '') + (20 * Math.log10(v)).toFixed(1)); };
  r.textContent = `${g.R.toFixed(1)} m · ${side} · ${Math.abs(off) <= 2 ? 'faces the mic' : `turned ${Math.abs(off)}° away`} · ${db(2)} dB at 4 kHz`;
  const rp = document.getElementById('co-radiation'), pat = patternOf(t);
  if (rp && pat && pat.summary && rp.textContent.includes('…')) rp.textContent = 'Radiation: ' + pat.summary + ' Solid outline on the floor: 4 kHz; dashed: 250 Hz; a circle is an omni source.';
  const f = document.getElementById('co-faces');
  if (f && document.activeElement !== f) { const v = Math.round((((t.facing ?? 0) * 180 / Math.PI) % 360 + 540) % 360 - 180); f.value = v; f.nextSibling.textContent = v + '°'; }
}
function renderAll() { renderBrowser(); renderArrange(); renderDock(); renderMixer(); renderStage(); renderCallout(); }

// ================================================================================================
// Controls, keyboard, boot
// ================================================================================================
$('#btn-play').onclick = play;
$('#btn-stop').onclick = stop;
$('#btn-home').onclick = () => { const was = playing; if (was) pause(); posBeat = 0; drawPlayhead(); if (was) play(); };
$('#btn-loop').onclick = () => { loopOn = !loopOn; $('#btn-loop').classList.toggle('on', loopOn); renderArrange(); if (playing) { pause(); play(); } };
$('#btn-click').onclick = () => { clickOn = !clickOn; $('#btn-click').classList.toggle('on', clickOn); };
$('#tempo').onchange = (e) => {
  const was = playing; if (was) pause();
  song.tempo = clamp(+e.target.value || 92, 40, 220); e.target.value = song.tempo;
  changed(); if (was) play();
};
$('#zoom').oninput = (e) => { barW = +e.target.value; renderArrange(); };
$('#btn-add-track').onclick = () => addTrack(selInst);
$('#btn-add-clip').onclick = () => addClip(selTrack, Math.floor(posBeat / BPB));
$('#btn-dup-clip').onclick = duplicateClip;
$('#btn-del-clip').onclick = deleteClip;
$('#snap').onchange = drawRoll;

const KEYS = 'awsedftgyhujkolp;';
let octave = 60;
const down = new Set();
window.addEventListener('keydown', (e) => {
  if (e.target.tagName === 'INPUT' || e.target.tagName === 'SELECT') return;
  if (e.code === 'Space') { e.preventDefault(); play(); return; }
  if (e.key === 'Home') { $('#btn-home').click(); return; }
  if (e.key === 'l' && !e.ctrlKey && !e.metaKey && down.size === 0 && !KEYS.includes('l')) { $('#btn-loop').click(); return; }
  if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'z') { e.preventDefault(); if (!undoLines()) restoreTrack(); return; }
  if (lineKeys(e)) { e.preventDefault(); return; }
  if ((e.key === 'Delete' || e.key === 'Backspace') && mainView === 'stage' && stageSel && stageSel.type === 'track' && !(tab === 'roll' && roll.sel)) {
    const t = song.tracks.find((x) => x.id === stageSel.id);
    if (t) { e.preventDefault(); removeTrack(t); return; }
  }
  if ((e.key === 'Delete' || e.key === 'Backspace')) {
    const c = clipOf();
    if (roll.sel && c && tab === 'roll') { c.notes = c.notes.filter((n) => n !== roll.sel); roll.sel = null; drawRoll(); renderArrange(); changed(); }
    else deleteClip();
    e.preventDefault(); return;
  }
  if ((e.ctrlKey || e.metaKey) && e.key === 'd') { e.preventDefault(); duplicateClip(); return; }
  if (e.key === 'z') { octave = Math.max(24, octave - 12); status(`Keyboard octave starts at ${noteName(octave)}`); return; }
  if (e.key === 'x') { octave = Math.min(96, octave + 12); status(`Keyboard octave starts at ${noteName(octave)}`); return; }
  const i = KEYS.indexOf(e.key.toLowerCase());
  if (i >= 0 && !e.repeat && !e.ctrlKey && !e.metaKey) { const p = keyPitch(i); if (p == null) return; down.add(i); audition(p, 0.75); }
});
// The note a computer key plays: on the hi-hat A S D F G are its five keys, closed to open
function keyPitch(i) {
  const info = track() && engine.byId && engine.byId[track().inst]; if (!info) return null;
  if (info.id === 'hihat') { const k = ['a', 's', 'd', 'f', 'g'].indexOf(KEYS[i]); return k < 0 ? null : 42 + k; }
  return clamp(octave + i, info.lowest, info.highest);
}
window.addEventListener('keyup', (e) => {
  const i = KEYS.indexOf(e.key.toLowerCase());
  if (i >= 0) { down.delete(i); const p = keyPitch(i); if (p != null) keyUp(p); }
});
window.addEventListener('resize', () => { if (tab === 'roll') drawRoll(); });


// ================================================================================================
// Projects and files: named project files (.audphys), recent projects, export of the mix, stems
// (WAV) and the notes (MIDI). The desktop program gives the page native file dialogs and disk access
// (window.audphysFileDialog / FileWrite / FileRead); a browser uses its file pickers where it has them
// (Chrome, Edge), and otherwise downloads and an upload button.
// ================================================================================================
const PROJECT_KEY = 'audphys-studio-project', RECENT_KEY = 'audphys-studio-recent';
const desk = typeof window.audphysFileDialog === 'function';
let project = { name: 'Untitled', path: null, handle: null, dirty: false };
function showProject() {
  $('#proj-name').textContent = project.name + (project.dirty ? ' •' : '');
  $('#proj-name').title = project.path || (project.dirty ? 'Unsaved changes' : 'Saved');
  document.title = `${project.dirty ? '• ' : ''}${project.name} - audPhys Studio`;
  if (desk && window.audphysSetTitle) window.audphysSetTitle(document.title).catch(() => {});
}
function markDirty() { if (!project.dirty) { project.dirty = true; showProject(); } }
function rememberProject() { store.set(PROJECT_KEY, JSON.stringify({ name: project.name, path: project.path, dirty: project.dirty })); }
const safeName = (s) => String(s).replace(/[\\/:*?"<>|]+/g, '-').trim() || 'Untitled';

// A song for an empty project: one piano track with an empty clip
function emptySong() {
  const s = { tempo: 100, bars: 18, loop: [0, 16], stage: defaultStage(), tracks: [] };
  const pos = { x: s.stage.mic.x, y: s.stage.mic.y - 2.6 };
  s.tracks.push({ id: uid++, name: 'Piano', inst: 'piano', vol: -6, pan: 0, mute: false, solo: false, params: null, pos, facing: faceMic(s.stage, pos),
    clips: [{ id: uid++, bar: 0, len: 4, name: 'Clip', notes: [] }] });
  return s;
}
// Replace the song: the old tracks' audio is disconnected, the new one checked, drawn and rendered
function loadSong(next) {
  if (playing) pause();
  for (const b of buses.values()) { try { b.an.disconnect(); } catch (e) { /* gone */ } }
  buses.clear();
  engine.forget();
  song = modernLines(next);
  if (!song.stage) song.stage = defaultStage();
  fixStage(song.stage);
  if (!song.tracks || !song.tracks.length) song.tracks = emptySong().tracks;
  uid = 1 + Math.max(uid, ...song.tracks.flatMap((t) => [t.id, ...t.clips.map((c) => c.id)]));
  for (const t of song.tracks) {
    if (!engine.byId[t.inst]) t.inst = 'piano';
    const d = defaults(t.inst);
    t.params = Array.isArray(t.params) ? d.map((v, k) => (k < t.params.length ? t.params[k] : v)) : d;
    if (t.custom && !customs.some((c) => c.id === t.custom)) delete t.custom;
  }
  song.tracks.forEach((t, i) => { if (!t.pos) t.pos = arcPosition(song.stage, i, song.tracks.length); if (t.facing == null) t.facing = faceMic(song.stage, t.pos); });
  posBeat = 0; selTrack = 0; stageSel = null; roll.scroll = null; roll.sel = null;
  selClip = song.tracks[0].clips[0] ? song.tracks[0].clips[0].id : null; selInst = keyOfTrack(song.tracks[0]);
  $('#tempo').value = song.tempo; $('#room-on').checked = song.stage.on;
  if (ctx) { for (const t of song.tracks) bus(t); applyMix(); }
  renderAll(); drawPlayhead(); prefetch();
  store.set(SONG_KEY, JSON.stringify(song));
}
const unsavedOk = (what) => { if (!project.dirty) return true; try { return window.confirm(`${project.name} has unsaved changes. ${what} anyway?`); } catch (e) { return true; } };

// ---- The project file: the song and the custom instruments it uses
function projectText() {
  const used = new Set(song.tracks.map((t) => t.custom).filter(Boolean));
  return JSON.stringify({ format: 'audphys-project', version: 1, name: project.name, saved: new Date().toISOString(), song,
    instruments: customs.filter((c) => used.has(c.id)) });
}
function openText(text, name, where) {
  let p;
  try { p = JSON.parse(text); } catch (e) { throw new Error('this is not an audPhys project (not JSON)'); }
  if (!p || p.format !== 'audphys-project' || !p.song || !Array.isArray(p.song.tracks)) throw new Error('this is not an audPhys project');
  let added = 0;
  for (const cu of p.instruments || []) if (cu && cu.id && !customs.some((c) => c.id === cu.id) && engine.byId[cu.base]) { customs.push(cu); added++; }
  if (added) { saveCustoms(); renderBrowser(); }
  loadSong(p.song);
  project = { name: p.name || name, path: where.path || null, handle: where.handle || null, dirty: false };
  showProject(); rememberProject(); addRecent(text);
  status(`Opened ${project.name}${added ? `; ${added} custom instrument${added > 1 ? 's' : ''} added to the list` : ''}.`);
}

// ---- Bytes to a file and back
const b64 = (bytes) => { let s = ''; for (let i = 0; i < bytes.length; i += 0x8000) s += String.fromCharCode.apply(null, bytes.subarray(i, i + 0x8000)); return btoa(s); };
const utf8 = (text) => new TextEncoder().encode(text);
async function writeDesk(path, bytes) {
  const CH = 3 << 20;
  for (let i = 0; i < bytes.length || i === 0; i += CH) {
    await window.audphysFileWrite(path, b64(bytes.subarray(i, i + CH)), i > 0);
    if (bytes.length === 0) break;
  }
}
function download(name, bytes, type) {
  const url = URL.createObjectURL(new Blob([bytes], { type }));
  const a = el('a'); a.href = url; a.download = name; document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 60000);
}
const pickerTypes = { project: { description: 'audPhys project', accept: { 'application/json': ['.audphys'] } },
  wav: { description: 'WAV audio', accept: { 'audio/wav': ['.wav'] } }, midi: { description: 'MIDI file', accept: { 'audio/midi': ['.mid'] } },
  render: { description: 'audPhys instrument render', accept: { 'application/octet-stream': ['.audrender'] } } };
// Ask where to save a new file; returns {path} (desktop), {handle} (browser picker), {download} or null (cancelled)
async function askSave(kind, name) {
  const ext = { project: 'audphys', wav: 'wav', midi: 'mid', render: 'audrender' }[kind];
  if (desk) {
    const path = await window.audphysFileDialog('save', name + '.' + ext, pickerTypes[kind].description, ext);
    return path ? { path } : null;
  }
  if (window.showSaveFilePicker) {
    try { return { handle: await window.showSaveFilePicker({ suggestedName: name + '.' + ext, types: [pickerTypes[kind]] }) }; }
    catch (e) { if (e && e.name === 'AbortError') return null; /* not allowed here: fall back to a download */ }
  }
  return { download: name + '.' + ext };
}
async function writeTo(where, bytes, type) {
  if (where.path) await writeDesk(where.path, bytes);
  else if (where.handle) { const w = await where.handle.createWritable(); await w.write(bytes); await w.close(); }
  else download(where.download, bytes, type);
}
const fileName = (where) => (where.path ? where.path.split(/[\\/]/).pop() : where.handle ? where.handle.name : where.download);

// ---- New, open, save
function newProject() {
  if (!unsavedOk('Start a new project')) return;
  loadSong(emptySong());
  project = { name: 'Untitled', path: null, handle: null, dirty: false };
  showProject(); rememberProject();
  status('New project: one piano track. Add instruments from the list.');
}
function openDrums() {
  if (!unsavedOk('Open the demo')) return;
  loadSong(drumSong());
  project = { name: DRUMS_NAME, path: null, handle: null, dirty: false };
  showProject(); rememberProject();
  status('Opened the drum set demo: seven tracks, one per piece of the kit. Click a piece on the stage to change it.');
}
function openDemo() {
  if (!unsavedOk('Open the demo')) return;
  loadSong(demoSong());
  project = { name: DEMO_NAME, path: null, handle: null, dirty: false };
  showProject(); rememberProject();
  status('Opened the demo: the opening of Schubert\'s String Quartet No. 14, "Death and the Maiden".');
}
async function saveProject(as) {
  try {
    let where = !as && (project.path ? { path: project.path } : project.handle ? { handle: project.handle } : null);
    if (!where) {
      where = await askSave('project', safeName(project.name === 'Untitled' ? 'My song' : project.name));
      if (!where) return false;
      project.name = fileName(where).replace(/\.audphys$/i, '');
    }
    const text = projectText();
    await writeTo(where, utf8(text), 'application/json');
    project.path = where.path || null; project.handle = where.handle || null; project.dirty = false;
    showProject(); rememberProject(); addRecent(text);
    status(where.download ? `Downloaded ${where.download}. (If nothing was saved, this page cannot save files here: use the desktop program or the GitHub Pages copy.)` : `Saved ${fileName(where)}.`);
    return true;
  } catch (err) { status('Could not save: ' + (err && err.message || err)); return false; }
}
async function openProject() {
  if (!unsavedOk('Open another project')) return;
  try {
    if (desk) {
      const path = await window.audphysFileDialog('open', '', pickerTypes.project.description, 'audphys');
      if (!path) return;
      openText(await window.audphysFileRead(path), path.split(/[\\/]/).pop().replace(/\.audphys$/i, ''), { path });
    } else if (window.showOpenFilePicker) {
      let handle;
      try { [handle] = await window.showOpenFilePicker({ types: [pickerTypes.project] }); }
      catch (e) { if (e && e.name === 'AbortError') return; handle = null; }
      if (handle) { const f = await handle.getFile(); openText(await f.text(), f.name.replace(/\.audphys$/i, ''), { handle }); return; }
      $('#open-file').click();
    } else $('#open-file').click();
  } catch (err) { status('Could not open: ' + (err && err.message || err)); }
}
$('#open-file').onchange = async (e) => {
  const f = e.target.files && e.target.files[0]; e.target.value = '';
  if (!f) return;
  try { openText(await f.text(), f.name.replace(/\.audphys$/i, ''), {}); } catch (err) { status('Could not open: ' + err.message); }
};

// ---- Recent projects: paths in the desktop program; in a browser, a copy of each (it cannot reopen a path)
let recent = [];
function loadRecent() { try { recent = JSON.parse(store.get(RECENT_KEY) || '[]'); } catch (e) { recent = []; } }
function addRecent(text) {
  const entry = { name: project.name, path: project.path, at: Date.now() };
  if (!desk) entry.text = text;
  recent = [entry, ...recent.filter((r) => (desk ? r.path !== entry.path : r.name !== entry.name))].slice(0, desk ? 10 : 6);
  store.set(RECENT_KEY, JSON.stringify(recent));
}
async function openRecent(r) {
  if (!unsavedOk('Open another project')) return;
  try {
    if (r.path && desk) openText(await window.audphysFileRead(r.path), r.name, { path: r.path });
    else if (r.text) openText(r.text, r.name, {});
  } catch (err) {
    status(`Could not open ${r.name}: ${err && err.message || err}`);
    recent = recent.filter((x) => x !== r); store.set(RECENT_KEY, JSON.stringify(recent));
  }
}

// ---- Rendering the song offline: the same graph as playback, faster than real time
async function renderedNotes(tracks) {
  const specs = [];
  for (const t of tracks) for (const c of t.clips) for (const n of c.notes) if (n.s < c.len * BPB) specs.push({ t, c, n, spec: specFor(t, n) });
  const items = await Promise.all(specs.map((x) => new Promise((done) => engine.request(x.spec, -2e9, (item) => done(item)))));
  return specs.map((x, i) => ({ ...x, item: items[i] }));
}
const roomIR = (t) => new Promise((done) => {
  const S = song.stage, r = S.room, m = S.mic;
  engine.room({ lx: r.w, ly: r.d, lz: r.h, walls: wallsOf(r), sx: t.pos.x, sy: t.pos.y, sz: SRC_Z, mx: m.x, my: m.y, mz: MIC_Z, facing: m.facing,
    kind: m.kind, seed: t.id, inst: engine.byId[t.inst].index, yaw: t.facing ?? 0 }, (d) => done(d));
});
// tracks: which to include (mute and solo as in playback, or one track for a stem); master: with the compressor
async function renderOffline(tracks, withCompressor) {
  const rate = 48000, spbs = 60 / song.tempo;
  const notes = await renderedNotes(tracks);
  const irs = new Map();
  if (song.stage.on) for (const t of tracks) irs.set(t.id, await roomIR(t));
  let end = 0;
  for (const x of notes) if (x.item) end = Math.max(end, (x.c.bar * BPB + x.n.s) * spbs + x.item.L.length / rate);
  const tail = song.stage.on ? Math.max(0, ...[...irs.values()].map((d) => (d && d.L ? d.L.length / rate : 0))) : 0;
  const length = Math.max(1, Math.ceil((end + tail + 0.25) * rate));
  const oc = new OfflineAudioContext({ numberOfChannels: 2, length, sampleRate: rate });
  const masterG = oc.createGain(); masterG.gain.value = dbToGain(song.masterVol ?? 0);
  if (withCompressor) {
    const comp = oc.createDynamicsCompressor();
    comp.threshold.value = -8; comp.knee.value = 6; comp.ratio.value = 10; comp.attack.value = 0.003; comp.release.value = 0.25;
    masterG.connect(comp); comp.connect(oc.destination);
  } else masterG.connect(oc.destination);
  const buf = (L, R) => { const b = new AudioBuffer({ numberOfChannels: 2, length: L.length, sampleRate: rate }); b.copyToChannel(L, 0); b.copyToChannel(R, 1); return b; };
  const inputs = new Map();
  for (const t of tracks) {
    const g = oc.createGain(); g.gain.value = dbToGain(t.vol);
    const ir = irs.get(t.id);
    if (song.stage.on && ir && ir.L) {
      const mono = oc.createGain(); mono.channelCount = 1; mono.channelCountMode = 'explicit'; mono.channelInterpretation = 'speakers';
      const conv = oc.createConvolver(); conv.normalize = false; conv.buffer = buf(ir.L, ir.R);
      const stage = oc.createGain(); stage.gain.value = dbToGain(song.stage.mic.gain);
      g.connect(mono); mono.connect(conv); conv.connect(stage); stage.connect(masterG);
    } else {
      const pan = oc.createStereoPanner(); pan.pan.value = t.pan;
      g.connect(pan); pan.connect(masterG);
    }
    inputs.set(t.id, g);
  }
  let missing = 0;
  for (const x of notes) {
    if (!x.item) { missing++; continue; }
    const src = oc.createBufferSource(); src.buffer = buf(x.item.L, x.item.R);
    src.connect(inputs.get(x.t.id)); src.start((x.c.bar * BPB + x.n.s) * spbs);
  }
  const out = await oc.startRendering();
  return { out, missing };
}
// 24-bit PCM WAV
function wavBytes(buffer) {
  const n = buffer.length, ch = buffer.numberOfChannels, rate = buffer.sampleRate, bytes = 44 + n * ch * 3;
  const b = new Uint8Array(bytes), v = new DataView(b.buffer);
  const str = (o, s) => { for (let i = 0; i < s.length; i++) b[o + i] = s.charCodeAt(i); };
  str(0, 'RIFF'); v.setUint32(4, bytes - 8, true); str(8, 'WAVE'); str(12, 'fmt ');
  v.setUint32(16, 16, true); v.setUint16(20, 1, true); v.setUint16(22, ch, true); v.setUint32(24, rate, true);
  v.setUint32(28, rate * ch * 3, true); v.setUint16(32, ch * 3, true); v.setUint16(34, 24, true);
  str(36, 'data'); v.setUint32(40, n * ch * 3, true);
  const data = [...Array(ch)].map((_, c) => buffer.getChannelData(c));
  let o = 44, peak = 0;
  for (let i = 0; i < n; i++)
    for (let c = 0; c < ch; c++) {
      const x = data[c][i]; peak = Math.max(peak, Math.abs(x));
      const q = Math.round(Math.max(-1, Math.min(1, x)) * 8388607);
      b[o++] = q & 0xFF; b[o++] = (q >> 8) & 0xFF; b[o++] = (q >> 16) & 0xFF;
    }
  return { bytes: b, peak };
}
const audibleTracks = () => { const solo = song.tracks.some((t) => t.solo); return song.tracks.filter((t) => !t.mute && (!solo || t.solo)); };
const dbfs = (peak) => (peak > 0 ? (20 * Math.log10(peak)).toFixed(1) : '-inf');
let exporting = false;
async function exportMix(where) {
  if (exporting) return; exporting = true;
  try {
    where = where || await askSave('wav', safeName(project.name));
    if (!where) return;
    status('Exporting the mix: rendering any missing notes, then the room…');
    const { out, missing } = await renderOffline(audibleTracks(), true);
    const { bytes, peak } = wavBytes(out);
    await writeTo(where, bytes, 'audio/wav');
    status(`Exported ${fileName(where)}: ${(out.length / out.sampleRate).toFixed(1)} s, 48 kHz 24-bit, peak ${dbfs(peak)} dBFS${missing ? `; ${missing} notes could not be rendered` : ''}.`);
    return { seconds: out.length / out.sampleRate, peak };
  } catch (err) { status('Export failed: ' + (err && err.message || err)); } finally { exporting = false; }
}
// One WAV per track (each alone, through the room, before the master compressor): they add up to the mix
async function exportStems(base) {
  if (exporting) return; exporting = true;
  try {
    let dir = null, names = null;
    if (!base) {
      if (desk) {
        const path = await window.audphysFileDialog('save', safeName(project.name) + ' stems.wav', 'WAV audio (one per track)', 'wav');
        if (!path) return;
        base = path.replace(/( stems)?\.wav$/i, '');
      } else if (window.showDirectoryPicker) {
        try { dir = await window.showDirectoryPicker({ mode: 'readwrite' }); } catch (e) { if (e && e.name === 'AbortError') return; dir = null; }
      }
    }
    const tracks = song.tracks.filter((t) => !t.mute);
    names = []; let k = 0;
    // render them all, then write them at one length, so that they line up from the start in any editor
    const outs = [];
    for (const t of tracks) { status(`Exporting stems: ${t.name} (${++k}/${tracks.length})…`); outs.push((await renderOffline([t], false)).out); }
    const length = Math.max(...outs.map((o) => o.length));
    for (const [i, t] of tracks.entries()) {
      const o = outs[i], out = new AudioBuffer({ numberOfChannels: 2, length, sampleRate: o.sampleRate });
      for (let c = 0; c < 2; c++) out.copyToChannel(o.getChannelData(c), c);
      const { bytes } = wavBytes(out);
      const name = `${safeName(project.name)} - ${safeName(t.name)}.wav`;
      if (base) await writeDesk(`${base} - ${safeName(t.name)}.wav`, bytes);
      else if (dir) { const h = await dir.getFileHandle(name, { create: true }); const w = await h.createWritable(); await w.write(bytes); await w.close(); }
      else download(name, bytes, 'audio/wav');
      names.push(name);
    }
    status(`Exported ${names.length} stems${base ? ` beside ${base.split(/[\\/]/).pop()}` : ''}: one WAV per track, through the room, before the master compressor.`);
    return names;
  } catch (err) { status('Export failed: ' + (err && err.message || err)); } finally { exporting = false; }
}

// ---- MIDI: one track per song track, with the pitch lines as pitch bend (range +-12 semitones) and the
// dynamics lines as expression (CC 11). General MIDI programs stand in for the physical instruments.
const GM = { piano: 0, guitar: 24, marimba: 12, glock: 9, timpani: 47, clarinet: 71, violin: 40, viola: 41, cello: 42 };
const GM_DRUM = {
  cymbal: (p) => (p < 52 ? 51 : p < 60 ? 49 : 55),  // ride, crash, splash, by size
  kick: () => 36, snare: () => 38,
  tom: (p) => (p < 40 ? 41 : p < 43 ? 43 : p < 46 ? 45 : p < 48 ? 47 : p < 51 ? 48 : 50),
  hihat: (p) => [42, 42, 44, 46, 46][clamp(p, 42, 46) - 42],
};
function midiBytes() {
  const PPQ = 480, out = [];
  const vlq = (n) => { const b = [n & 0x7F]; while ((n >>= 7)) b.unshift((n & 0x7F) | 0x80); return b; };
  const chunk = (id, body) => [...id].map((c) => c.charCodeAt(0)).concat([body.length >>> 24, (body.length >> 16) & 255, (body.length >> 8) & 255, body.length & 255], body);
  const text = (s) => [...new TextEncoder().encode(s)];
  const track = (events) => {  // events: {tick, order, bytes}
    events.sort((a, b) => a.tick - b.tick || a.order - b.order);
    const body = []; let last = 0;
    for (const e of events) { body.push(...vlq(e.tick - last), ...e.bytes); last = e.tick; }
    body.push(0, 0xFF, 0x2F, 0);
    return chunk('MTrk', body);
  };
  const usPerQ = Math.round(60e6 / song.tempo);
  const conductor = track([
    { tick: 0, order: 0, bytes: [0xFF, 0x03, ...vlq(text(project.name).length), ...text(project.name)] },
    { tick: 0, order: 1, bytes: [0xFF, 0x51, 3, (usPerQ >> 16) & 255, (usPerQ >> 8) & 255, usPerQ & 255] },
    { tick: 0, order: 2, bytes: [0xFF, 0x58, 4, 4, 2, 24, 8] }]);
  const tracks = [];
  song.tracks.forEach((t, i) => {
    const drum = GM_DRUM[t.inst];  // the drum set lives on the percussion channel, where the key names the piece
    const ch = drum ? 9 : [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15][i % 15];
    const ev = [], at = (beat) => Math.max(0, Math.round(beat * PPQ));
    const name = text(t.name);
    ev.push({ tick: 0, order: 0, bytes: [0xFF, 0x03, ...vlq(name.length), ...name] });
    if (!drum) ev.push({ tick: 0, order: 1, bytes: [0xC0 | ch, GM[t.inst] ?? 0] });
    // pitch-bend range: RPN 0 = 12 semitones
    for (const [cc, v] of [[101, 0], [100, 0], [6, 12], [38, 0], [101, 127], [100, 127]]) ev.push({ tick: 0, order: 2, bytes: [0xB0 | ch, cc, v] });
    const bend = (cents) => { const v = Math.max(0, Math.min(16383, Math.round(8192 + (cents / 1200) * 8191))); return [0xE0 | ch, v & 0x7F, v >> 7]; };
    const expressive = engine.byId[t.inst] && engine.byId[t.inst].expressive;
    for (const c of t.clips) for (const n of c.notes) {
      if (n.s >= c.len * BPB) continue;
      const b0 = c.bar * BPB + n.s, d = Math.min(n.d, c.len * BPB - n.s), p = drum ? drum(n.p) : Math.max(0, Math.min(127, n.p));
      const vel = Math.max(1, Math.min(127, Math.round(n.v * 127)));
      const x = expressive && n.x;
      // MIDI has no sloping lines: a step every 1/64 beat (about 8 ms) where the value has changed
      const steps = (value, bytes) => { let last = ''; for (let k = 0; k <= d * 64 + 1e-9; k++) { const m = bytes(value(k / 64)), now = m.join(); if (now !== last) ev.push({ tick: at(b0 + k / 64), order: 3, bytes: m }); last = now; } };
      if (x && (x.v || (x.p && x.p.length))) {
        steps((b) => (lineValue(x, 'p', b, n.d) ?? 0) + (x.v ? vibratoAt(x.v, b * 60 / song.tempo) : 0), bend);
        ev.push({ tick: at(b0 + d), order: 5, bytes: bend(0) });
      }
      if (x && x.d && x.d.length) {
        steps((b) => lineValue(x, 'd', b, n.d), (v) => [0xB0 | ch, 11, Math.max(0, Math.min(127, Math.round(v * 127)))]);
        ev.push({ tick: at(b0 + d), order: 5, bytes: [0xB0 | ch, 11, 127] });
      }
      ev.push({ tick: at(b0), order: 4, bytes: [0x90 | ch, p, vel] });
      ev.push({ tick: at(b0 + d), order: 2, bytes: [0x80 | ch, p, 0] });  // a note ends before the next one at the same tick starts
    }
    tracks.push(track(ev));
  });
  const n = tracks.length + 1;
  const header = chunk('MThd', [0, 1, n >> 8, n & 255, PPQ >> 8, PPQ & 255]);
  return new Uint8Array([...header, ...conductor, ...tracks.flat()]);
}
async function exportMidi(where) {
  try {
    where = where || await askSave('midi', safeName(project.name));
    if (!where) return;
    const bytes = midiBytes();
    await writeTo(where, bytes, 'audio/midi');
    status(`Exported ${fileName(where)}: ${song.tracks.length} tracks; pitch lines as pitch bend (range ±12 semitones), dynamics lines as expression (CC 11).`);
    return bytes.length;
  } catch (err) { status('Export failed: ' + (err && err.message || err)); }
}

// ================================================================================================
// Instrument renders (.audrender): a whole instrument, every key at every loudness the studio uses, rendered
// with its present settings into one file, and read back from it. A file may be larger than the memory, so
// it is written as the notes come and read one note at a time.
//   'audPhysR' | samples: per note, left then right (32-bit floats, exactly as rendered) | index (JSON) |
//   index length (64-bit float) | 'audPhysR'
// The index: {version, engine, inst, name, params, notes: [[note, vel, hold, curve or 0, offset, frames, sum]]}.
// Nothing is approximated: a note plays from a file only when the engine's build, the instrument's settings and
// the note's key, loudness, length and lines are all the same. Every other note is rendered as usual.
// ================================================================================================
const RMARK = utf8('audPhysR'), IMPORTS_KEY = 'audphys-studio-imports';
const LEVELS = 20;  // specFor rounds a note's loudness to twentieths
let imports = [], rendering = null;
const paramText = (inst, params) => inst + '|' + JSON.stringify(engine.byId[inst].params.map((p, k) => params[k] ?? p.def));
const noteText = (note, vel, hold, curve) => JSON.stringify([note, vel, hold, !curve || curve.every((v) => v === 0) ? 0 : curve]);
const usesHold = (inst) => engine.byId[inst].sustained || STOPS.includes(inst);
const holdOf = (beats) => Math.max(0.0625, Math.round(beats * 60 / song.tempo * 16) / 16);  // as specFor rounds it
const sizeText = (b) => (b < 1e9 ? `${Math.max(1, Math.round(b / 1e6))} MB` : `${(b / 1e9).toFixed(1)} GB`);
const timeText = (s) => (s < 90 ? `${Math.max(1, Math.round(s))} s` : `${Math.round(s / 60)} min`);
function sumOf(...arrays) {
  let h = 2166136261;
  for (const a of arrays) { const u = new Uint32Array(a.buffer, a.byteOffset, a.length); for (let i = 0; i < u.length; i++) h = Math.imul(h ^ u[i], 16777619); }
  return h >>> 0;
}

// The notes of a full render: every key x loudness x length, and (own) those the song plays on it, lines included
function renderSpecs(t, { levels, beats, own }) {
  const info = engine.byId[t.inst], out = new Map(), params = [...t.params];
  const put = (s) => { const k = noteText(s.note, s.vel, s.hold, s.curve); if (!out.has(k)) out.set(k, s); };
  const holds = usesHold(t.inst) ? [...new Set(beats.map(holdOf))] : [0];
  for (const hold of holds)
    for (let note = info.lowest; note <= info.highest; note++)
      for (let v = LEVELS / levels; v <= LEVELS; v += LEVELS / levels) put({ inst: t.inst, note, vel: v / LEVELS, hold, params, curve: [0, 0] });
  if (own) for (const x of song.tracks) if (x.inst === t.inst && paramText(x.inst, x.params) === paramText(t.inst, params))
    for (const c of x.clips) for (const n of c.notes) if (n.s < c.len * BPB) { const s = specFor(x, n); put({ inst: s.inst, note: s.note, vel: s.vel, hold: s.hold, params, curve: s.curve }); }
  return [...out.values()];
}

// A file written in pieces
async function openWriter(where) {
  if (where.path) {
    let begun = false;
    const put = async (bytes) => { for (let i = 0; i < bytes.length; i += 3 << 20) { await window.audphysFileWrite(where.path, b64(bytes.subarray(i, i + (3 << 20))), begun); begun = true; } };
    return { write: put, close: async () => {}, abort: async () => { if (begun) await window.audphysFileWrite(where.path, '', false); } };  // leaves it empty
  }
  if (where.handle) { const w = await where.handle.createWritable(); return { write: (b) => w.write(b), close: () => w.close(), abort: () => w.abort() }; }
  const parts = [];
  return { write: async (b) => { parts.push(new Blob([b])); }, abort: async () => {}, close: async () => {
    const url = URL.createObjectURL(new Blob(parts, { type: 'application/octet-stream' })), a = el('a');
    a.href = url; a.download = where.download; document.body.append(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 600000);
  } };
}

// Render the specs into a file, a few notes in flight at a time. progress(done, total, bytes)
async function writeRender(t, name, specs, where, progress) {
  if (!engine.id) throw new Error('this page cannot tell which engine it runs: open it over https or localhost');
  if (rendering) throw new Error('another instrument is being rendered');
  const job = rendering = { cancelled: false };
  let w = null;
  try {
    const inst = t.inst, params = [...specs[0].params], notes = [];
    w = await openWriter(where);
    let at = RMARK.length, next = 0, done = 0, failed = 0;
    await w.write(RMARK);
    let chain = Promise.resolve();
    const lane = async () => {
      while (next < specs.length && !job.cancelled) {
        const s = specs[next++], d = await new Promise((res) => engine.renderOnce(s, res));
        if (job.cancelled) return;
        if (!d) { failed++; done++; continue; }
        chain = chain.then(async () => {
          if (job.cancelled) return;
          const u8 = new Uint8Array(d.L.byteLength + d.R.byteLength);
          u8.set(new Uint8Array(d.L.buffer, d.L.byteOffset, d.L.byteLength)); u8.set(new Uint8Array(d.R.buffer, d.R.byteOffset, d.R.byteLength), d.L.byteLength);
          await w.write(u8);
          notes.push([s.note, s.vel, s.hold, s.curve.every((v) => v === 0) ? 0 : s.curve, at, d.L.length, sumOf(d.L, d.R)]);
          at += u8.length; done++;
          if (progress) progress(done, specs.length, at);
        });
        await chain;
      }
    };
    await Promise.all(Array.from({ length: engine.workers.length + 1 }, lane));
    if (job.cancelled) { await w.abort(); return null; }
    const index = utf8(JSON.stringify({ version: 1, engine: engine.id, inst, name, params, notes }));
    await w.write(index);
    await w.write(new Uint8Array(new Float64Array([index.length]).buffer));
    await w.write(RMARK);
    await w.close();
    return { notes: notes.length, bytes: at + index.length + 16, failed };
  } catch (err) {
    job.cancelled = true;
    if (w) { try { await w.abort(); } catch (e) { /* gone */ } }
    throw err;
  } finally { rendering = null; }
}

// The panel: what to render, what it will cost, progress
function renderPanel(t) {
  if (!t || !engine.cat) return;
  if (rendering) { status('An instrument is already being rendered.'); return; }
  const old = $('#render-panel'); if (old) old.remove();
  const info = engine.byId[t.inst], cu = customs.find((c) => c.id === t.custom), name = cu ? cu.name : info.name;
  const frozen = { inst: t.inst, params: [...t.params] };
  const p = el('div', 'rend panel'); p.id = 'render-panel'; p.setAttribute('role', 'dialog'); p.setAttribute('aria-label', `Export ${name}`);
  p.onkeydown = (e) => { e.stopPropagation(); if (e.key === 'Escape' && !rendering) p.remove(); };
  p.append(el('div', 'insp-name', `Export ${name}`), el('div', 'hint', `Every key, ${noteName(info.lowest)} to ${noteName(info.highest)}, with its present settings.`));
  const row = (label, body) => { const r = el('div', 'rend-row'); r.append(el('span', null, label), body); p.append(r); };
  const levels = el('select', 'text-in'); levels.setAttribute('aria-label', 'Loudness steps');
  for (const [n, text] of [[20, 'all 20'], [10, '10'], [5, '5'], [4, '4']]) { const o = el('option', null, text); o.value = n; levels.append(o); }
  row('Loudness steps', levels);
  const boxes = [];
  const check = (text, on) => { const l = el('label', 'rend-check'), c = el('input'); c.type = 'checkbox'; c.checked = on; l.append(c, document.createTextNode(' ' + text)); return [l, c]; };
  if (usesHold(t.inst)) {
    const g = el('span', 'rend-checks');
    for (const [b, text, on] of [[0.25, '¼', 0], [0.5, '½', 1], [1, '1', 1], [2, '2', 1], [4, '4', 0]]) { const [l, c] = check(text, !!on); boxes.push([b, c]); g.append(l); }
    row(`Note lengths, beats at ${song.tempo}`, g);
  }
  const [ownLabel, own] = check('also the notes this song plays on it', true);
  p.append(ownLabel);
  const cost = el('div', 'hint', 'Measuring…'), bar = el('progress'); bar.hidden = true;
  const acts = el('div', 'pick-acts'), ok = el('button', 'sbtn', 'Render and save…'), no = el('button', 'sbtn', 'Close');
  acts.append(ok, no); p.append(cost, bar, acts); document.body.append(p);
  const specs = () => renderSpecs(frozen, { levels: +levels.value, beats: boxes.filter(([, c]) => c.checked).map(([b]) => b), own: own.checked });
  // the cost, from three keys at each length actually rendered here
  const seen = new Map(), keys = [0.1, 0.5, 0.9].map((q) => Math.round(info.lowest + q * (info.highest - info.lowest)));
  const refresh = () => {
    if (rendering || !p.isConnected) return;
    const list = specs(); ok.disabled = !list.length || !engine.id;
    if (!list.length) { cost.textContent = 'Choose at least one length.'; return; }
    let ms = 0, bytes = 0, known = 0, n = 0;
    for (const x of seen.values()) if (x) { ms += x.ms; bytes += x.bytes; n++; }
    const holds = usesHold(t.inst) ? boxes.filter(([, c]) => c.checked).map(([b]) => holdOf(b)) : [0];
    for (const h of holds) for (const k of keys) {
      const id = `${k}|${h}`;
      if (seen.has(id)) { if (seen.get(id)) known++; continue; }
      seen.set(id, null);
      engine.renderOnce({ inst: frozen.inst, note: k, vel: 0.5, hold: h, params: frozen.params, curve: [0, 0] }, (d) => { seen.set(id, d ? { ms: d.ms || 0, bytes: 8 * d.L.length } : { ms: 0, bytes: 0 }); refresh(); });
    }
    const all = holds.length * keys.length;
    if (all && known === all) {  // only the lengths ticked count
      ms = 0; bytes = 0; n = all;
      for (const h of holds) for (const k of keys) { const x = seen.get(`${k}|${h}`); ms += x.ms; bytes += x.bytes; }
    }
    cost.textContent = !engine.id ? 'Needs https or localhost: this page cannot tell which engine it runs.'
      : n && known === all ? `${list.length} notes: about ${sizeText(bytes / n * list.length)} and ${timeText(ms / n * list.length / 1000 / engine.workers.length)}.` : `${list.length} notes. Measuring…`;
  };
  levels.onchange = refresh; own.onchange = refresh; for (const [, c] of boxes) c.onchange = refresh;
  no.onclick = () => { if (rendering && p.dataset.busy) { rendering.cancelled = true; no.disabled = true; cost.textContent = 'Cancelling…'; } else p.remove(); };
  ok.onclick = async () => {
    const list = specs();
    try {
      const where = await askSave('render', safeName(name));
      if (!where) return;
      p.dataset.busy = '1'; ok.disabled = true; no.textContent = 'Cancel'; bar.hidden = false; bar.max = list.length; bar.value = 0;
      for (const c of p.querySelectorAll('input,select')) c.disabled = true;
      const t0 = performance.now();
      const r = await writeRender(frozen, name, list, where, (done, total, bytes) => {
        bar.value = done;
        cost.textContent = `${done} of ${total} notes, ${sizeText(bytes)}; about ${timeText((performance.now() - t0) / done * (total - done) / 1000)} left`;
      });
      status(r ? `Exported ${name}: ${r.notes} notes, ${sizeText(r.bytes)}, in ${fileName(where)}${r.failed ? `; ${r.failed} could not be rendered` : ''}.` : `Export of ${name} cancelled.`);
    } catch (err) { status('Export failed: ' + (err && err.message || err)); }
    p.remove();
  };
  refresh();
}

// ---- Import: any number of files at once. src: {file} in a browser, {path} in the desktop program
async function readBytes(src, offset, length) {
  if (src.file) return new Uint8Array(await src.file.slice(offset, offset + length).arrayBuffer());
  const s = atob(await window.audphysFileReadPart(src.path, offset, length)), u = new Uint8Array(s.length);
  for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i);
  return u;
}
async function readRender(src, file) {
  const size = src.file ? src.file.size : await window.audphysFileSize(src.path);
  const same = (b) => b.length === 8 && b.every((v, i) => v === RMARK[i]);
  if (size < 24 || !same(await readBytes(src, 0, 8))) throw new Error('not an instrument render');
  const end = await readBytes(src, size - 16, 16), length = new Float64Array(end.slice(0, 8).buffer)[0];
  if (!same(end.subarray(8)) || !(length > 0 && length <= size - 24)) throw new Error('incomplete: its export did not finish');
  let x;
  try { x = JSON.parse(new TextDecoder().decode(await readBytes(src, size - 16 - length, length))); } catch (e) { throw new Error('damaged index'); }
  if (!x || x.version !== 1 || !Array.isArray(x.notes) || !Array.isArray(x.params)) throw new Error('made by a newer studio');
  if (!engine.id) throw new Error('this page cannot tell which engine it runs: open it over https or localhost');
  if (x.engine !== engine.id) {
    const kind = String(x.engine).split('-')[0], here = engine.id.split('-')[0];
    throw new Error(kind !== here ? `made in the ${kind === 'web' ? 'browser' : 'desktop'} version, whose engine rounds differently` : 'made by another build of the engine: export it again');
  }
  if (!engine.byId[x.inst]) throw new Error('an instrument this studio does not have');
  const index = new Map();
  for (const [note, vel, hold, curve, at, frames, sum] of x.notes) if (at >= 8 && frames > 0 && at + 8 * frames <= size - 16 - length) index.set(noteText(note, vel, hold, curve), [at, frames, sum]);
  return { src, file, inst: x.inst, name: String(x.name || engine.byId[x.inst].name), params: x.params, set: paramText(x.inst, x.params), index, count: index.size };
}
function importedNote(inst, m) {
  if (!imports.length) return null;
  const set = paramText(inst, m.params); let key = null;
  for (const im of imports) if (im.set === set) { key = key || noteText(m.note, m.vel, m.hold, m.curve); const at = im.index.get(key); if (at) return { im, at }; }
  return null;
}
async function readImported({ im, at: [at, frames, sum] }) {
  const b = await readBytes(im.src, at, 8 * frames);
  if (b.length !== 8 * frames) throw new Error('short read');
  const f = new Float32Array(b.buffer, b.byteOffset, 2 * frames), L = f.slice(0, frames), R = f.slice(frames);
  if (sumOf(L, R) !== sum) throw new Error('damaged note');
  return { L, R, buf: null };
}
// The list entry an import plays: the built-in instrument, or a custom one with the file's settings
function keyOfImport(im) {
  if (paramText(im.inst, defaults(im.inst)) === im.set) return im.inst;
  const cu = customs.find((c) => c.base === im.inst && paramText(c.base, c.params) === im.set);
  return cu ? 'custom:' + cu.id : im.inst;
}
function rememberImports() { if (desk) store.set(IMPORTS_KEY, JSON.stringify(imports.map((im) => im.src.path))); }
function dropImport(im) { imports = imports.filter((x) => x !== im); rememberImports(); renderBrowser(); status(`${im.file} is no longer used; its notes are rendered when needed.`); }
async function addImports(list) {  // [{src, file}]
  const bad = []; let n = 0; const good = [];
  for (const { src, file } of list) {
    try {
      const im = await readRender(src, file);
      imports = imports.filter((x) => !(x.file === file && x.set === im.set)); imports.push(im); good.push(im); n += im.count;
      if (keyOfImport(im) === im.inst && paramText(im.inst, defaults(im.inst)) !== im.set) {
        customs.push({ id: Date.now().toString(36) + Math.floor(Math.random() * 1e6).toString(36), name: im.name, base: im.inst, params: [...im.params] }); saveCustoms();
      }
    } catch (err) { bad.push(`${file}: ${err && err.message || err}`); }
  }
  rememberImports();
  // notes of the song still waiting to be rendered that a file now holds
  engine.queue = engine.queue.filter((j) => {
    const from = j.msg.type === 'render' && !j.msg.once && importedNote(engine.cat[j.msg.inst].id, j.msg);
    if (from) engine.loads.push({ ...j, from });
    return !from;
  });
  engine.pumpLoads();
  if (good.length) renderBrowser();
  return { good, bad, n };
}
async function importRenders() {
  try {
    let list = null;
    if (desk) {
      const paths = (await window.audphysFileDialog('open-many', '', pickerTypes.render.description, 'audrender')).split('\n').filter(Boolean);
      list = paths.map((path) => ({ src: { path }, file: path.split(/[\\/]/).pop() }));
    } else if (window.showOpenFilePicker) {
      try { list = await Promise.all((await window.showOpenFilePicker({ multiple: true, types: [pickerTypes.render] })).map(async (h) => { const file = await h.getFile(); return { src: { file }, file: file.name }; })); }
      catch (e) { if (e && e.name === 'AbortError') return; list = null; }
    }
    if (!list) { $('#open-renders').click(); return; }
    await importList(list);
  } catch (err) { status('Could not import: ' + (err && err.message || err)); }
}
async function importList(list) {
  if (!list.length) return;
  const { good, bad, n } = await addImports(list);
  status([good.length ? `Imported ${good.map((im) => im.name).join(', ')}: ${n} notes, played from the file${good.length > 1 ? 's' : ''}.` : '', bad.length ? `Not imported: ${bad.join('; ')}.` : ''].filter(Boolean).join(' '));
}
$('#open-renders').onchange = async (e) => { const l = [...e.target.files].map((file) => ({ src: { file }, file: file.name })); e.target.value = ''; await importList(l); };
// The desktop program reopens last time's files by their paths, before the song asks for its notes
async function reopenImports() {
  if (!desk) return '';
  let paths = [];
  try { paths = JSON.parse(store.get(IMPORTS_KEY) || '[]'); } catch (e) { /* none */ }
  if (!paths.length) return '';
  const { bad } = await addImports(paths.map((path) => ({ src: { path }, file: path.split(/[\\/]/).pop() })));
  return bad.length ? ` Renders no longer used: ${bad.join('; ')}.` : '';
}

// ---- The File menu
function fileMenu() {
  const m = $('#file-menu');
  m.innerHTML = '';
  const item = (label, keys, fn, disabled) => {
    const b = el('button', 'fm-item', label);
    if (keys) b.append(el('kbd', null, keys));
    b.disabled = !!disabled;
    b.onclick = () => { closeMenu(); fn(); };
    m.append(b);
  };
  const sep = (label) => m.append(el('div', 'fm-sep', label || ''));
  item('New project', 'Ctrl+N', newProject);
  item('Open…', 'Ctrl+O', openProject);
  item('Demo: string quartet', '', openDemo);
  item('Demo: drum set', '', openDrums);
  sep();
  item('Save', 'Ctrl+S', () => saveProject(false));
  item('Save as…', 'Ctrl+Shift+S', () => saveProject(true));
  sep('Export');
  item('Mix (WAV)…', 'Ctrl+E', () => exportMix());
  item('Stems, one WAV per track…', '', () => exportStems());
  item('Notes (MIDI)…', '', () => exportMidi());
  sep('Instrument renders');
  item(`Export ${track() ? track().name : 'instrument'}: every key…`, '', () => renderPanel(track()), !track() || !!rendering);
  item('Import renders…', '', importRenders);
  sep('Recent');
  if (!recent.length) m.append(el('div', 'fm-none', 'No recent projects'));
  for (const r of recent) item(r.name, r.path ? r.path.replace(/^.*[\\/]([^\\/]+[\\/][^\\/]+)$/, '…/$1') : new Date(r.at).toLocaleDateString(), () => openRecent(r));
}
function closeMenu() { $('#file-menu').hidden = true; $('#btn-file').classList.remove('on'); }
$('#btn-file').onclick = (e) => {
  e.stopPropagation();
  const m = $('#file-menu');
  if (!m.hidden) return closeMenu();
  fileMenu(); m.hidden = false; $('#btn-file').classList.add('on');
};
document.addEventListener('pointerdown', (e) => { if (!e.target.closest('#file-menu') && !e.target.closest('#btn-file')) closeMenu(); });
window.addEventListener('keydown', (e) => {
  if (!(e.ctrlKey || e.metaKey)) return;
  const k = e.key.toLowerCase();
  if (k === 's') { e.preventDefault(); saveProject(e.shiftKey); }
  else if (k === 'o') { e.preventDefault(); openProject(); }
  else if (k === 'n') { e.preventDefault(); newProject(); }
  else if (k === 'e') { e.preventDefault(); exportMix(); }
}, true);
window.addEventListener('beforeunload', (e) => { if (project.dirty && !desk) { e.preventDefault(); e.returnValue = ''; } });

async function boot() {
  await store.load();
  loadCustoms();
  loadLinePresets();
  loadRecent();
  let oldDemo = false;  // the earlier demo, untouched: it gives way to the new one (an edited copy is kept)
  try {
    const p = JSON.parse(store.get(PROJECT_KEY) || 'null');
    oldDemo = !!p && p.name === 'String quartet demo' && !p.dirty && !p.path;
    if (p && p.name && !oldDemo) project = { name: p.name, path: p.path || null, handle: null, dirty: !!p.dirty }; else project.name = DEMO_NAME;
  } catch (e) { /* none */ }
  showProject();
  song = demoSong();
  try {
    const saved = JSON.parse(store.get(SONG_KEY) || 'null');
    if (saved && saved.tracks && saved.tracks.length && !oldDemo) { song = modernLines(saved); uid = 1 + Math.max(...song.tracks.flatMap((t) => [t.id, ...t.clips.map((c) => c.id)])); }
  } catch (e) { /* no storage */ }
  $('#tempo').value = song.tempo;
  barW = +$('#zoom').value;
  requestAnimationFrame(frame);
  try {
    await engine.start();
  } catch (err) {
    status('The physics engine could not start in this browser: ' + err.message);
    $('#lcd-status').textContent = 'engine error';
    return;
  }
  for (const t of song.tracks) {
    const d = defaults(t.inst);
    t.params = Array.isArray(t.params) ? d.map((v, k) => (k < t.params.length ? t.params[k] : v)) : d;
  }
  if (!song.stage) song.stage = defaultStage();
  fixStage(song.stage);
  song.tracks.forEach((t, i) => { if (!t.pos) t.pos = arcPosition(song.stage, i, song.tracks.length); if (t.facing == null) t.facing = faceMic(song.stage, t.pos); });
  $('#room-on').checked = song.stage.on;
  selTrack = 0; selClip = song.tracks[0].clips[0] ? song.tracks[0].clips[0].id : null; selInst = song.tracks[0].inst;
  const lost = await reopenImports();
  renderBrowser(); renderArrange(); renderDock(); renderMixer();
  setMainView('stage');
  status(`${engine.cat.length} physical instruments loaded on ${engine.workers.length} ${engine.native ? 'native ' : ''}engine thread${engine.workers.length > 1 ? 's' : ''}. Rendering the song; press Play any time.${lost}`);
  prefetch();
}
boot();
window.audphysStudio = { engine, get song() { return song; }, get rooms() { return [...buses.values()].map((b) => b.active); }, get missed() { return missed; }, get position() { return drawPlayhead(); },
  get project() { return { ...project, handle: undefined }; }, get recent() { return recent; }, get rollView() { return roll.view && { ...roll.view }; },
  // for the desktop program's self-test: the file operations with a path instead of a dialog
  files: {
    saveTo: async (path) => { project.path = path; project.name = path.split(/[\\/]/).pop().replace(/\.audphys$/i, ''); return saveProject(false); },
    openFrom: async (path) => openText(await window.audphysFileRead(path), 'test', { path }),
    mixTo: (path) => exportMix({ path }), stemsTo: (base) => exportStems(base), midiTo: (path) => exportMidi({ path }),
    // renderTo(track number, {levels, beats, own}, path or handle); importFrom([paths or File objects])
    renderTo: (i, what, where) => { const t = song.tracks[i]; return writeRender(t, engine.byId[t.inst].name, renderSpecs(t, what), typeof where === 'string' ? { path: where } : { handle: where }); },
    importFrom: async (list) => { const r = await addImports(list.map((x) => (typeof x === 'string' ? { src: { path: x }, file: x.split(/[\\/]/).pop() } : { src: { file: x }, file: x.name }))); return { good: r.good.map((im) => im.name), bad: r.bad, notes: r.n }; },
    midiBytes: () => midiBytes(), wav: (tracks) => renderOffline(tracks || audibleTracks(), true),
  } };
}
