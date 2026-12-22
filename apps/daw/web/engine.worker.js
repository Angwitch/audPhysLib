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
    if (m.type === 'init') { await load(); postMessage({ type: 'ready', catalogue }); return; }
    if (m.type === 'render') {
      const t0 = performance.now();
      new Float64Array(mem.buffer, ex.daw_params(), 12).set(Array.from({ length: 12 }, (_, k) => m.params[k] ?? 0));
      const at = ex.daw_curve(m.curve.length);  // first: it may move the memory
      new Float64Array(mem.buffer, at, m.curve.length).set(m.curve);
      const frames = ex.daw_render(m.inst, m.note, m.vel, m.hold);
      const L = new Float32Array(mem.buffer, ex.daw_left(), frames).slice();
      const R = new Float32Array(mem.buffer, ex.daw_right(), frames).slice();
      postMessage({ type: 'done', id: m.id, L, R, ms: performance.now() - t0 }, [L.buffer, R.buffer]);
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
