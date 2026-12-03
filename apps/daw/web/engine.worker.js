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

onmessage = async (ev) => {
  const m = ev.data;
  try {
    if (m.type === 'init') { await load(); postMessage({ type: 'ready', catalogue }); return; }
    const p = [...m.params, 0, 0, 0, 0].slice(0, 4);
    if (m.type === 'render') {
      const t0 = performance.now();
      const frames = ex.daw_render(m.inst, m.note, m.vel, m.hold, p[0], p[1], p[2], p[3]);
      const L = new Float32Array(mem.buffer, ex.daw_left(), frames).slice();
      const R = new Float32Array(mem.buffer, ex.daw_right(), frames).slice();
      postMessage({ type: 'done', id: m.id, L, R, ms: performance.now() - t0 }, [L.buffer, R.buffer]);
    } else if (m.type === 'room') {
      const r = m.room;
      const frames = ex.daw_room(r.lx, r.ly, r.lz, r.alpha, r.sx, r.sy, r.sz, r.mx, r.my, r.mz, r.facing, r.kind, r.seed, r.inst, r.yaw);
      const L = new Float32Array(mem.buffer, ex.daw_room_left(), frames).slice();
      const R = new Float32Array(mem.buffer, ex.daw_room_right(), frames).slice();
      postMessage({ type: 'room', id: m.id, L, R, t60: ex.daw_room_t60() }, [L.buffer, R.buffer]);
    } else if (m.type === 'pattern') {
      const n = 72, d = new Float64Array(4 * n);
      for (let b = 0; b < 4; b++) d.set(new Float64Array(mem.buffer, ex.daw_pattern(m.inst, b, m.elev, n), n), b * n);
      const p = ex.daw_radiation(m.inst), bytes = new Uint8Array(mem.buffer);
      let e = p; while (bytes[e]) e++;
      postMessage({ type: 'pattern', id: m.id, data: d, summary: new TextDecoder().decode(bytes.subarray(p, e)) }, [d.buffer]);
    } else if (m.type === 'modes') {
      const n = ex.daw_modes(m.inst, m.note, p[0], p[1], p[2], p[3]);
      const d = new Float64Array(mem.buffer, ex.daw_modes_data(), 4 * n).slice();
      postMessage({ type: 'modes', id: m.id, data: d }, [d.buffer]);
    }
  } catch (err) {
    // a C++ exception stops the WebAssembly call: start a fresh instance so later notes still work
    postMessage({ type: 'error', id: m.id, message: String(err && err.message || err) });
    try { await load(); } catch (e) { /* reported on the next call */ }
  }
};
