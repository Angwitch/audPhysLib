// Runs audPhysLib (compiled to WebAssembly) off the main thread: one note per request.
let ex = null, mem = null, catalogue = null;

function wasiImports() {
  return new Proxy({}, {
    get: (_, name) => (...a) => {
      if (name === 'proc_exit') throw new Error('exit');
      if (name === 'fd_write') {  // count the bytes as written; nothing is printed
        const v = new DataView(mem.buffer); let n = 0;
        for (let i = 0; i < a[2]; i++) n += v.getUint32(a[1] + 8 * i + 4, true);
        v.setUint32(a[3], n, true);
      }
      return 0;
    }
  });
}

// ---- Saved notes: each rendered note is kept in the browser's IndexedDB, sample for sample, so it is
// computed once and read back after a reload. A note is found by a SHA-256 of the engine (the .wasm file
// itself) and of everything daw_render is given; a rebuilt engine therefore never plays an older one's
// notes, which are deleted. Anything that goes wrong here only means that the note is rendered.
const SAVED_MAX = 1e9;  // bytes; past this the notes unused for longest go first
const saved = {
  db: null, engine: '', written: 0,
  async sha(data) { return [...new Uint8Array(await crypto.subtle.digest('SHA-256', data))].map((b) => b.toString(16).padStart(2, '0')).join(''); },
  wait: (r) => new Promise((res, rej) => { r.onsuccess = () => res(r.result); r.onerror = () => rej(r.error); }),
  async open(wasm) {
    try {
      this.engine = 'web-' + await this.sha(wasm);
      const r = indexedDB.open('audphys-studio-notes', 1);
      r.onupgradeneeded = () => { r.result.createObjectStore('audio'); r.result.createObjectStore('info'); };
      this.db = await Promise.race([this.wait(r), new Promise((_, rej) => setTimeout(() => rej(new Error('slow')), 3000))]);
      await this.trim();
    } catch (e) { this.db = null; }  // private mode, or a page not served over https or localhost
  },
  async key(m) {
    if (!this.db) return null;
    try { return this.engine + ':' + await this.sha(new TextEncoder().encode(JSON.stringify([m.inst, m.note, m.vel, m.hold, m.params, m.curve]))); } catch (e) { return null; }
  },
  async read(key) {
    if (!key) return null;
    try {
      const a = await this.wait(this.db.transaction('audio').objectStore('audio').get(key));
      if (!a) return null;
      this.db.transaction('info', 'readwrite').objectStore('info').put({ bytes: a.L.byteLength + a.R.byteLength, used: Date.now() }, key);
      return a;
    } catch (e) { return null; }
  },
  // put() copies the samples before it returns, so the caller may then hand them to the page
  write(key, L, R) {
    if (!key) return;
    try {
      const t = this.db.transaction(['audio', 'info'], 'readwrite');
      t.objectStore('audio').put({ L, R }, key);
      t.objectStore('info').put({ bytes: L.byteLength + R.byteLength, used: Date.now() }, key);
      t.onabort = () => { this.trim(0.5).catch(() => {}); };  // the disk or the browser's quota is full
      if (++this.written % 32 === 0) this.trim().catch(() => {});
    } catch (e) { /* not saved */ }
  },
  // Deletes other engines' notes, then the ones unused for longest until the rest fit (keep: a share of them)
  async trim(keep = 1) {
    const s = this.db.transaction('info').objectStore('info');
    const [keys, infos] = await Promise.all([this.wait(s.getAllKeys()), this.wait(s.getAll())]);
    const mine = [], drop = [];
    keys.forEach((k, i) => (k.startsWith(this.engine + ':') ? mine.push([k, infos[i]]) : drop.push(k)));
    mine.sort((a, b) => a[1].used - b[1].used);
    let total = mine.reduce((sum, [, x]) => sum + x.bytes, 0);
    const limit = keep < 1 ? keep * total : SAVED_MAX, target = keep < 1 ? limit : 0.9 * SAVED_MAX;
    if (total > limit) for (const [k, x] of mine) { if (total <= target) break; drop.push(k); total -= x.bytes; }
    if (!drop.length) return;
    const t = this.db.transaction(['audio', 'info'], 'readwrite');
    for (const k of drop) { t.objectStore('audio').delete(k); t.objectStore('info').delete(k); }
  },
};

let bytes = null;
async function load() {
  if (!bytes) bytes = await (await fetch('audphys_daw.wasm')).arrayBuffer();
  const { instance } = await WebAssembly.instantiate(bytes, { wasi_snapshot_preview1: wasiImports() });
  ex = instance.exports; mem = ex.memory; ex._initialize();
  const p = ex.daw_catalogue(), b = new Uint8Array(mem.buffer);
  let e = p; while (b[e]) e++;
  catalogue = JSON.parse(new TextDecoder().decode(b.subarray(p, e)));
}

// Messages are handled one at a time, in order: after a failed call the instance is replaced before
// the next message touches it (a trapped instance keeps a broken stack and heap)
let chain = Promise.resolve();
onmessage = (ev) => { chain = chain.then(() => handle(ev.data)); };

async function handle(m) {
  try {
    if (m.type === 'init') { await load(); await saved.open(bytes); postMessage({ type: 'ready', catalogue, engine: saved.engine }); return; }
    if (m.type === 'render') {
      const t0 = performance.now();
      const key = await saved.key(m), kept = await saved.read(key);
      if (kept) { postMessage({ type: 'done', id: m.id, L: kept.L, R: kept.R, ms: performance.now() - t0, saved: true }, [kept.L.buffer, kept.R.buffer]); return; }
      new Float64Array(mem.buffer, ex.daw_params(), 12).set(Array.from({ length: 12 }, (_, k) => m.params[k] ?? 0));
      const at = ex.daw_curve(m.curve.length);  // first: it may move the memory
      new Float64Array(mem.buffer, at, m.curve.length).set(m.curve);
      const frames = ex.daw_render(m.inst, m.note, m.vel, m.hold);
      const L = new Float32Array(mem.buffer, ex.daw_left(), frames).slice();
      const R = new Float32Array(mem.buffer, ex.daw_right(), frames).slice();
      if (!m.once) saved.write(key, L, R);  // once: for an instrument's export, which has a file of its own
      postMessage({ type: 'done', id: m.id, L, R, ms: performance.now() - t0 }, [L.buffer, R.buffer]);
    } else if (m.type === 'keep') {  // a note from an imported render: saved like one rendered here
      saved.write(await saved.key(m), m.L, m.R);
      postMessage({ type: 'kept', id: m.id });
    } else if (m.type === 'room') {
      const r = m.room;
      new Float64Array(mem.buffer, ex.daw_walls(), 36).set(r.walls);
      const frames = ex.daw_room(r.lx, r.ly, r.lz, r.sx, r.sy, r.sz, r.mx, r.my, r.mz, r.facing, r.kind, r.seed, r.inst, r.yaw);
      const L = new Float32Array(mem.buffer, ex.daw_room_left(), frames).slice();
      const R = new Float32Array(mem.buffer, ex.daw_room_right(), frames).slice();
      postMessage({ type: 'room', id: m.id, L, R, t60: ex.daw_room_t60() }, [L.buffer, R.buffer]);
    } else if (m.type === 'pattern') {
      const n = 72, d = new Float64Array(4 * n);
      for (let b = 0; b < 4; b++) d.set(new Float64Array(mem.buffer, ex.daw_pattern(m.inst, b, m.elev, n), n), b * n);
      const p = ex.daw_radiation(m.inst), bytes = new Uint8Array(mem.buffer);
      let e = p; while (bytes[e]) e++;
      postMessage({ type: 'pattern', id: m.id, data: d, summary: new TextDecoder().decode(bytes.subarray(p, e)) }, [d.buffer]);
    }
  } catch (err) {
    // a C++ exception stops the WebAssembly call: start a fresh instance so later notes still work
    try { await load(); } catch (e) { /* reported on the next call */ }
    postMessage({ type: 'error', id: m.id, message: String(err && err.message || err) });
  }
}
