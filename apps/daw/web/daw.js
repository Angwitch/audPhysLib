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
const COLOR = { piano: '#5b8de0', guitar: '#d39a45', marimba: '#c9654a', glock: '#e3cf55', timpani: '#9a6ed6', clarinet: '#45b8a0', violin: '#d75c8f', viola: '#f08fbf', cello: '#9b4a7a' };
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
// Expression presets, stored in beats from the note's start (spb: seconds per beat)
function vibratoLine(d, spb, depth = 16, rate = 5.4) {
  const dur = d * spb, start = Math.min(0.35, 0.3 * dur), ramp = 0.35;
  if (dur < 0.5) return [];
  const step = Math.max(1 / 40, dur / 220), pts = [[0, 0], [start / spb, 0]];
  for (let t = start + step; t <= dur + 1e-9; t += step) {
    const a = depth * Math.min(1, (t - start) / ramp);
    pts.push([t / spb, Math.round(10 * a * Math.sin(2 * Math.PI * rate * (t - start))) / 10]);
  }
  return pts;
}
const swellLine = (d, lo = 0.35, hi = 0.85) => [[0, lo], [d * 0.55, hi], [d, lo + 0.1]];
const slideLine = (spb, cents = -100, time = 0.14) => [[0, cents], [time / spb, 0]];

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
      const vib = vibratoLine(d, spb, mix[i][2]);
      if (vib.length) x.p = vib;
      if (line) x.d = line;
      if (x.p || x.d) n.x = x;
      c.notes.push(n);
    }
    return { id: uid++, name: P.name, inst: P.inst, vol: mix[i][0], pan: mix[i][1], mute: false, solo: false, params: null, pos: seats[i], clips };
  });
  tracks.forEach((t) => { t.facing = faceMic(stage, t.pos); });
  return { tempo: S.tempo, bars: S.bars + 1, loop: [0, S.bars], stage, tracks };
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
  native: typeof window.audphysRender === 'function',
  async start() {
    if (this.native) return this.startNative();
    const n = clamp((navigator.hardwareConcurrency || 4) - 1, 2, 4);
    const boot = (w) => new Promise((res, rej) => {
      w.onmessage = (e) => (e.data.type === 'ready' ? res(e.data.catalogue) : rej(new Error(e.data.message)));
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
    const threads = Math.max(2, +(await window.audphysThreads()) || 2);
    const f32 = (b64) => { const s = atob(b64), u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); return new Float32Array(u.buffer); };
    for (let k = 0; k < threads; k++) {
      const slot = {
        postMessage: async (m) => {
          try {
            if (m.type === 'render') {
              const r = await window.audphysRender(m.inst, m.note, m.vel, m.hold, m.params, m.curve);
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
          if (m.type === 'render') {
            new Float64Array(mem.buffer, ex.daw_params(), 8).set([...m.params, 0, 0, 0, 0, 0, 0, 0, 0].slice(0, 8));
            new Float64Array(mem.buffer, ex.daw_curve(), m.curve.length).set(m.curve);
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
    const waiting = this.pending.get(job.key) || [];
    this.pending.delete(job.key);
    const call = (f, arg) => { try { f(arg); } catch (err) { status('Engine: ' + err.message); } };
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
  key(spec) { return `${spec.inst}|${spec.note}|${spec.vel}|${spec.hold}|${spec.params.join(',')}|${spec.curve.join(',')}`; },
  // Ask for a note; cb(item) when ready (now, if cached). pri: lower runs first.
  request(spec, pri, cb) {
    const k = this.key(spec);
    const hit = this.cache.get(k);
    if (hit) { cb && cb(hit); return k; }
    if (this.pending.has(k)) {
      if (cb) this.pending.get(k).push(cb);
      const q = this.queue.find((j) => j.key === k);
      if (q) q.pri = Math.min(q.pri, pri);
      return k;
    }
    this.pending.set(k, cb ? [cb] : []);
    this.queue.push({ key: k, pri, msg: { type: 'render', inst: this.byId[spec.inst].index, note: spec.note, vel: spec.vel, hold: spec.hold, params: spec.params, curve: spec.curve } });
    this.pump();
    return k;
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
  outstanding() { return this.queue.filter((j) => j.msg.type === 'render').length + [...this.jobs.values()].filter((j) => j.msg.type === 'render').length; },
};

// A pitch moved by octaves into an instrument's range (for notes written for another instrument)
function fold(p, info) {
  while (p < info.lowest) p += 12;
  while (p > info.highest) p -= 12;
  return clamp(p, info.lowest, info.highest);
}
// A note's pitch and dynamics lines as the engine takes them: [n, t, cents, ..., m, t, level, ...] in
// seconds from the note's start (only for instruments that follow them)
function curveOf(note, info, spb) {
  const x = info.expressive && note.x;
  const pts = (list, k) => (list || []).slice(0, 256).flatMap(([b, v]) => [Math.round(b * spb * 1e4) / 1e4, Math.round(v * k) / k]);
  const p = x ? pts(x.p, 10) : [], d = x ? pts(x.d, 1000) : [];
  return [p.length / 2, ...p, d.length / 2, ...d];
}
// Note -> render spec: velocity and hold are quantized so that repeated notes share one rendering
function specFor(track, note) {
  const info = engine.byId[track.inst];
  const spb = 60 / song.tempo;
  const p = fold(note.p, info);
  const vel = Math.round(clamp(note.v, 0.05, 1) * 20) / 20;
  let hold = 0;
  if (info.sustained || track.inst === 'piano' || track.inst === 'guitar') hold = Math.max(0.0625, Math.round(note.d * spb * 16) / 16);
  return { inst: track.inst, note: p, vel, hold, params: track.params, curve: curveOf(note, info, spb) };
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
  const add = el('button', 'inst-add', '+ Custom instrument');
  add.onclick = () => { customForm = true; renderInspector(); };
  list.append(add);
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
  const d = { ...c, id: uid++, bar: c.bar + c.len, notes: c.notes.map((n) => ({ ...n })) };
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
  if (tab === 'roll') drawRoll();
  if (tab === 'device') renderDevice();
  if (tab === 'mixer') renderMixer();
}

// ================================================================================================
// Piano roll
// ================================================================================================
// view: the window of time shown (x0 = first beat in view, span = beats across), per clip; userAt: when the
// user last scrolled it sideways (following playback waits a moment after that)
const roll = { cv: $('#roll'), keyW: 54, rowH: 13, velH: 64, barH: 10, scroll: null, sel: null, drag: null, mode: 'notes', view: null, userAt: -1e9 };
const ROLL_SPAN = 8 * BPB;  // a new clip shows at most 8 bars at a time
const HINTS = {
  notes: 'Click to add, drag to move, drag the right edge to lengthen, double-click to delete. Bars below: velocity.',
  pitch: 'Draw over a note to bend its pitch (one row = a semitone). Double-click a note to clear its line.',
  dyn: 'Draw in the lane below a note to shape its loudness as it plays. Double-click there to clear.',
};
function rollMode() {
  const t = track(), expressive = t && engine.byId[t.inst].expressive;
  if (!expressive) roll.mode = 'notes';
  $('#roll-mode').hidden = !expressive;
  $('#line-tools').hidden = !expressive;
  for (const b of document.querySelectorAll('#roll-mode .segb')) b.classList.toggle('on', b.dataset.mode === roll.mode);
  $('#roll-hint').textContent = HINTS[roll.mode];
  return roll.mode;
}
for (const b of document.querySelectorAll('#roll-mode .segb')) b.onclick = () => { roll.mode = b.dataset.mode; drawRoll(); };
// The lines' presets: on the selected note, or on every note of the clip when none is selected
for (const b of document.querySelectorAll('#line-tools .sbtn')) b.onclick = () => {
  const c = clipOf(); if (!c) return;
  const spb = 60 / song.tempo, which = roll.sel && c.notes.includes(roll.sel) ? [roll.sel] : c.notes;
  for (const n of which) {
    const x = n.x || {};
    if (b.dataset.preset === 'vibrato') x.p = vibratoLine(n.d, spb, 16);
    if (b.dataset.preset === 'slide') x.p = [...slideLine(spb), ...((x.p || []).filter(([q]) => q > 0.2 / spb))];
    if (b.dataset.preset === 'swell') x.d = swellLine(n.d);
    if (b.dataset.preset === 'fade') x.d = [[0, Math.max(0.5, n.v)], [n.d, 0.12]];
    if (b.dataset.preset === 'clear') { delete x.p; delete x.d; }
    if (x.p && !x.p.length) delete x.p;
    if (x.p || x.d) n.x = x; else delete n.x;
  }
  drawRoll(); renderArrange(); changed();
  status(`${b.textContent} on ${which.length === 1 ? 'the selected note' : `all ${which.length} notes of the clip`}.`);
};
// A line's value at beat b of a note (flat past both ends)
function lineAt(pts, b) {
  if (!pts || !pts.length) return null;
  if (b <= pts[0][0]) return pts[0][1];
  for (let k = 1; k < pts.length; k++) if (b <= pts[k][0]) { const [a0, v0] = pts[k - 1], [a1, v1] = pts[k]; return a1 > a0 ? v0 + (v1 - v0) * (b - a0) / (a1 - a0) : v1; }
  return pts[pts.length - 1][1];
}
// Freehand: replace the stretch of the line between the last point drawn and this one
function drawInto(pts, from, b, v) {
  const lo = Math.min(from ?? b, b), hi = Math.max(from ?? b, b);
  const keep = pts.filter(([q]) => q < lo - 1e-9 || q > hi + 1e-9);
  if (from != null && from !== b) keep.push([from, lineAt(pts, from) ?? v]);
  keep.push([b, v]);
  keep.sort((x, y) => x[0] - y[0]);
  return keep.slice(0, 256);
}
function rollGeom() {
  const cv = roll.cv, r = cv.getBoundingClientRect();
  const t = track(), c = clipOf();
  const info = engine.byId[t.inst];
  const beats = c ? c.len * BPB : 16;
  if (!roll.view || roll.view.clip !== (c && c.id)) roll.view = { clip: c && c.id, x0: 0, span: Math.min(beats, ROLL_SPAN) };
  const V = roll.view;
  V.span = clamp(V.span, Math.min(beats, BPB), beats);
  V.x0 = clamp(V.x0, 0, Math.max(0, beats - V.span));
  const barH = V.span < beats - 1e-9 ? roll.barH : 0;  // the scrollbar along the bottom, when the clip is wider than the view
  roll.velH = Math.round(clamp(r.height * 0.22, 40, 64));
  const gridH = r.height - roll.velH - barH;
  const rows = info.highest - info.lowest + 1;
  if (roll.scroll == null || roll.scroll.inst !== t.inst) {
    // centre the notes in view
    const ns = c && c.notes.length ? c.notes.map((n) => n.p) : [Math.round((info.lowest + info.highest) / 2)];
    const mid = (Math.min(...ns) + Math.max(...ns)) / 2;
    roll.scroll = { inst: t.inst, top: clamp(info.highest - mid - gridH / roll.rowH / 2, 0, Math.max(0, rows - gridH / roll.rowH)) };
  }
  roll.scroll.top = clamp(roll.scroll.top, 0, Math.max(0, rows - gridH / roll.rowH));
  const pxb = (r.width - roll.keyW) / V.span, x0 = V.x0;
  return { W: r.width, H: r.height, gridH, barH, barY: r.height - barH, info, c, t, beats, pxb, x0, span: V.span, top: roll.scroll.top,
    yOf: (p) => (info.highest - p - roll.scroll.top) * roll.rowH, pOf: (y) => Math.floor(info.highest - roll.scroll.top - y / roll.rowH + 1),
    xOf: (b) => roll.keyW + (b - x0) * pxb, bOf: (x) => (x - roll.keyW) / pxb + x0 };
}
function drawRoll() {
  if (!engine.cat || !track()) return;
  rollMode();
  const cv = roll.cv, dpr = window.devicePixelRatio || 1, r = cv.getBoundingClientRect();
  if (!r.width) return;
  cv.width = Math.round(r.width * dpr); cv.height = Math.round(r.height * dpr);
  const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0);
  const G = rollGeom();
  g.fillStyle = '#17181b'; g.fillRect(0, 0, G.W, G.H);
  if (!G.c) {
    g.fillStyle = '#9aa0a8'; g.font = '14px Tahoma, Verdana, sans-serif';
    g.fillText('Select a clip in the arrangement (or double-click an empty lane to make one).', roll.keyW + 20, 40);
    return;
  }
  const col = COLOR[G.t.inst];
  const timeArea = (y0, h) => { g.save(); g.beginPath(); g.rect(roll.keyW, y0, G.W - roll.keyW, h); g.clip(); };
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
    if (w > 26 && roll.rowH >= 12) { g.fillStyle = '#0b0b0cdd'; g.font = '10px Tahoma, sans-serif'; g.fillText(noteName(n.p), x + 3, y + roll.rowH - 3); }
  }
  // pitch lines over the notes
  const mode = rollMode();
  if (G.info.expressive) for (const n of G.c.notes) {
    const pts = n.x && n.x.p; if (!pts || !pts.length) continue;
    const yc = G.yOf(n.p) + roll.rowH / 2, steps = Math.max(8, Math.ceil(n.d * G.pxb / 2));
    g.beginPath();
    for (let k = 0; k <= steps; k++) {
      const b = n.d * k / steps, y = yc - (lineAt(pts, b) / 100) * roll.rowH;
      k ? g.lineTo(G.xOf(n.s + b), y) : g.moveTo(G.xOf(n.s + b), y);
    }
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
  }
  g.fillStyle = '#000'; g.fillRect(roll.keyW - 2, 0, 2, G.gridH);
  // velocity lane
  const vy = G.gridH;
  g.fillStyle = '#111214'; g.fillRect(0, vy, G.W, roll.velH);
  g.fillStyle = '#3a3d43'; g.fillRect(0, vy, G.W, 1);
  g.fillStyle = '#8b9099'; g.font = '11px Tahoma, sans-serif'; g.fillText(mode === 'dyn' ? 'Dynamics' : 'Velocity', 6, vy + 16);
  timeArea(vy, roll.velH);
  const laneY = (v) => vy + roll.velH - 4 - (roll.velH - 10) * v;
  if (mode === 'dyn') for (const n of G.c.notes) {
    const pts = n.x && n.x.d, x0 = G.xOf(n.s), x1 = G.xOf(n.s + n.d);
    g.fillStyle = '#ffffff0d'; g.fillRect(x0, vy + 4, x1 - x0 - 1, roll.velH - 8);
    g.beginPath();
    if (pts && pts.length) { const steps = Math.max(4, Math.ceil((x1 - x0) / 3)); for (let k = 0; k <= steps; k++) { const b = n.d * k / steps; const y = laneY(lineAt(pts, b)); k ? g.lineTo(G.xOf(n.s + b), y) : g.moveTo(G.xOf(n.s + b), y); } g.setLineDash([]); }
    else { g.moveTo(x0, laneY(n.v)); g.lineTo(x1 - 1, laneY(n.v)); g.setLineDash([3, 3]); }
    g.strokeStyle = n === roll.sel ? '#ffd24a' : col; g.lineWidth = 2; g.stroke(); g.setLineDash([]);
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
    if (onPlayhead(G, x)) { roll.drag = { mode: 'seek' }; seekStart(); return; }
    const spanAt = (x0) => G.c.notes.filter((n) => x0 >= G.xOf(n.s) && x0 <= G.xOf(n.s + n.d));
    if (roll.mode === 'pitch' && y < G.gridH && x >= roll.keyW) {
      // the note under the pointer's time whose row is nearest
      const cands = spanAt(x); if (!cands.length) return;
      const n = cands.reduce((a, m) => (Math.abs(G.yOf(m.p) - y) < Math.abs(G.yOf(a.p) - y) ? m : a));
      roll.sel = n; roll.drag = { mode: 'pitchline', n, last: null };
      pitchPoint(G, x, y); return;
    }
    if (roll.mode === 'dyn' && y >= G.gridH) {
      const cands = spanAt(x); if (!cands.length) return;
      roll.sel = cands[0]; roll.drag = { mode: 'dynline', n: cands[0], last: null };
      dynPoint(G, x, y); return;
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
  function pitchPoint(G, x, y) {
    const d = roll.drag, n = d.n;
    const b = Math.round(clamp(G.bOf(x) - n.s, 0, n.d) * 256) / 256;
    const c = Math.round(clamp((G.yOf(n.p) + roll.rowH / 2 - y) / roll.rowH * 100, -1200, 1200));
    n.x = n.x || {};
    n.x.p = drawInto(n.x.p || [], d.last, b, c);
    d.last = b; drawRoll();
  }
  function dynPoint(G, x, y) {
    const d = roll.drag, n = d.n;
    const b = Math.round(clamp(G.bOf(x) - n.s, 0, n.d) * 256) / 256;
    const v = Math.round(clamp((G.gridH + roll.velH - 4 - y) / (roll.velH - 10), 0, 1) * 100) / 100;
    n.x = n.x || {};
    n.x.d = drawInto(n.x.d || [], d.last, b, v);
    d.last = b; drawRoll();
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
      cv.style.cursor = G.barH && y >= G.barY ? 'default' : onPlayhead(G, x) ? 'ew-resize' : roll.mode !== 'notes' ? 'crosshair' : y >= G.gridH ? 'ns-resize' : (x < roll.keyW ? 'pointer' : (n ? (G.xOf(n.s) + n.d * G.pxb - x < 7 ? 'ew-resize' : 'move') : 'crosshair'));
      return;
    }
    const d = roll.drag, snap = +$('#snap').value;
    if (d.mode === 'hscroll') { rollScrollTo(d.v0 + (x - d.x0) * G.beats / (G.W - roll.keyW), true); return; }
    if (d.mode === 'seek') {
      if (x > G.W - 24) rollScrollTo(G.x0 + 0.25, true); else if (x < roll.keyW + 24) rollScrollTo(G.x0 - 0.25, true);  // dragged to an edge
      seekTo(G.c.bar * BPB + clamp(G.bOf(x), 0, G.beats)); return;
    }
    if (d.mode === 'pitchline') { pitchPoint(G, x, y); return; }
    if (d.mode === 'dynline') { dynPoint(G, x, y); return; }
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
    if (roll.drag && roll.drag.mode === 'seek') seekEnd();
    else if (roll.drag && roll.drag.mode !== 'key' && roll.drag.mode !== 'hscroll') { renderArrange(); renderInspector(); changed(); }
    roll.drag = null;
  });
  cv.addEventListener('dblclick', (e) => {
    const G = rollGeom(); if (!G.c) return;
    const r = cv.getBoundingClientRect();
    if (roll.mode !== 'notes') {
      const x = e.clientX - r.left, which = G.c.notes.filter((n) => x >= G.xOf(n.s) && x <= G.xOf(n.s + n.d));
      for (const n of which) if (n.x) { if (roll.mode === 'pitch') delete n.x.p; else delete n.x.d; if (!n.x.p && !n.x.d) delete n.x; }
      drawRoll(); renderArrange(); changed(); return;
    }
    const n = hit(G, e.clientX - r.left, e.clientY - r.top);
    if (n) { G.c.notes = G.c.notes.filter((m) => m !== n); roll.sel = null; drawRoll(); renderArrange(); changed(); }
  });
  cv.addEventListener('wheel', (e) => {
    if (!clipOf()) return;
    e.preventDefault();
    const G = rollGeom(), d = Math.abs(e.deltaY) >= Math.abs(e.deltaX) ? e.deltaY : e.deltaX;
    if (e.ctrlKey || e.metaKey) {  // zoom in time, keeping the beat under the pointer in place
      const x = e.clientX - cv.getBoundingClientRect().left, at = G.bOf(Math.max(x, roll.keyW));
      roll.view.span = clamp(G.span * Math.exp(d / 300), Math.min(G.beats, BPB), G.beats);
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
  const spec = { inst: t.inst, note: p, vel: Math.round(vel * 20) / 20, hold: short ? 0.3 : (info.sustained ? 2.5 : 1.5), params: t.params, curve: [0, 0] };
  if (!info.sustained && !['piano', 'guitar'].includes(t.inst)) spec.hold = 0;
  const key = `${p}`;
  const start = performance.now();
  engine.request(spec, -1e9, (item) => {
    if (!item) return;
    const v = startVoice(item, t, ctx.currentTime + 0.005);
    const h = held.get(key);
    if (h && h.waiting) h.voice = v;
    else if (!short && (info.sustained || ['piano', 'guitar'].includes(t.inst))) release(v, t.inst);  // key already up
    if (performance.now() - start > 30) status(`${engine.byId[t.inst].name} ${noteName(p)} computed in ${Math.round(performance.now() - start)} ms`);
  });
  held.set(key, { waiting: !short, voice: null });
}
function release(v, inst) {
  if (!v) return;
  const tau = inst === 'piano' ? 0.08 : inst === 'guitar' ? 0.06 : inst === 'clarinet' || inst === 'violin' ? 0.04 : 10;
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
  if (p.unit === 'of length' || p.unit === 'of radius') return (100 * v).toFixed(0) + '%';
  if (p.unit === 'zeta') return v.toFixed(2);
  return (100 * (v - p.lo) / (p.hi - p.lo)).toFixed(0) + '%';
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
  title.append(el('span', 'spacer'), ...saveButtons(t));
  rack.append(title);
  rack.append(controlsOf(t));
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
  rack.append(nav);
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
function controlsOf(t) {
  const info = engine.byId[t.inst];
  const box = el('div', 'controls');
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
    if (build) g.append(el('p', 'ctl-note', 'Every note is retuned for the new construction.' + (t.inst === 'timpani' ? ' A changed drum is designed in your browser: a few seconds per note the first time.' : '')));
    box.append(g);
  };
  group('Construction', true);
  group('Playing', false);
  return box;
}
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
      paramsChanged(t, true);
    };
    seg.append(b);
  });
  k.append(seg, el('label', null, p.name));
  return k;
}
let paramTimer = null;
function paramsChanged(t, build) {
  clearTimeout(paramTimer);
  paramTimer = setTimeout(() => { prefetch(); renderInspector(); }, 150);
  changed(false);
  status(build ? `${t.name}: new construction; retuning and re-rendering its notes${t.inst === 'timpani' ? ' (designing the drum: a few seconds per note)' : ''}`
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
const GLYPH = { piano: 'Pn', guitar: 'Gt', marimba: 'Mb', glock: 'Gl', timpani: 'Tp', clarinet: 'Cl', violin: 'Vn', viola: 'Va', cello: 'Vc' };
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
  if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'z') { e.preventDefault(); restoreTrack(); return; }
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
  if (i >= 0 && !e.repeat && !e.ctrlKey && !e.metaKey) { down.add(i); audition(octave + i, 0.75); }
});
window.addEventListener('keyup', (e) => {
  const i = KEYS.indexOf(e.key.toLowerCase());
  if (i >= 0) { down.delete(i); keyUp(octave + i); }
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
  song = next;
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
  wav: { description: 'WAV audio', accept: { 'audio/wav': ['.wav'] } }, midi: { description: 'MIDI file', accept: { 'audio/midi': ['.mid'] } } };
// Ask where to save a new file; returns {path} (desktop), {handle} (browser picker), {download} or null (cancelled)
async function askSave(kind, name) {
  const ext = { project: 'audphys', wav: 'wav', midi: 'mid' }[kind];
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
    const ch = [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15][i % 15];
    const ev = [], at = (beat) => Math.max(0, Math.round(beat * PPQ));
    const name = text(t.name);
    ev.push({ tick: 0, order: 0, bytes: [0xFF, 0x03, ...vlq(name.length), ...name] });
    ev.push({ tick: 0, order: 1, bytes: [0xC0 | ch, GM[t.inst] ?? 0] });
    // pitch-bend range: RPN 0 = 12 semitones
    for (const [cc, v] of [[101, 0], [100, 0], [6, 12], [38, 0], [101, 127], [100, 127]]) ev.push({ tick: 0, order: 2, bytes: [0xB0 | ch, cc, v] });
    const bend = (cents) => { const v = Math.max(0, Math.min(16383, Math.round(8192 + (cents / 1200) * 8191))); return [0xE0 | ch, v & 0x7F, v >> 7]; };
    const expressive = engine.byId[t.inst] && engine.byId[t.inst].expressive;
    for (const c of t.clips) for (const n of c.notes) {
      if (n.s >= c.len * BPB) continue;
      const b0 = c.bar * BPB + n.s, d = Math.min(n.d, c.len * BPB - n.s), p = Math.max(0, Math.min(127, n.p));
      const vel = Math.max(1, Math.min(127, Math.round(n.v * 127)));
      const x = expressive && n.x;
      if (x && x.p && x.p.length) {
        for (const [b, cents] of x.p) if (b <= d) ev.push({ tick: at(b0 + b), order: 3, bytes: bend(cents) });
        ev.push({ tick: at(b0 + d), order: 5, bytes: bend(0) });
      }
      if (x && x.d && x.d.length) {
        for (const [b, v] of x.d) if (b <= d) ev.push({ tick: at(b0 + b), order: 3, bytes: [0xB0 | ch, 11, Math.max(0, Math.min(127, Math.round(v * 127)))] });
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
  item('Open the demo', '', openDemo);
  sep();
  item('Save', 'Ctrl+S', () => saveProject(false));
  item('Save as…', 'Ctrl+Shift+S', () => saveProject(true));
  sep('Recent');
  if (!recent.length) m.append(el('div', 'fm-none', 'No recent projects'));
  for (const r of recent) item(r.name, r.path ? r.path.replace(/^.*[\\/]([^\\/]+[\\/][^\\/]+)$/, '…/$1') : new Date(r.at).toLocaleDateString(), () => openRecent(r));
  sep('Export');
  item('Mix (WAV)…', 'Ctrl+E', () => exportMix());
  item('Stems, one WAV per track…', '', () => exportStems());
  item('Notes (MIDI)…', '', () => exportMidi());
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
    if (saved && saved.tracks && saved.tracks.length && !oldDemo) { song = saved; uid = 1 + Math.max(...song.tracks.flatMap((t) => [t.id, ...t.clips.map((c) => c.id)])); }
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
  renderBrowser(); renderArrange(); renderDock(); renderMixer();
  setMainView('stage');
  status(`${engine.cat.length} physical instruments loaded on ${engine.workers.length} ${engine.native ? 'native ' : ''}engine thread${engine.workers.length > 1 ? 's' : ''}. Rendering the song; press Play any time.`);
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
    midiBytes: () => midiBytes(), wav: (tracks) => renderOffline(tracks || audibleTracks(), true),
  } };
}
