// ============================================================================================
// Worker message handlers. The same code runs in a Web Worker or, if workers are unavailable,
// in the page itself (one "inline worker").
// ============================================================================================
const HANDLERS = {
  particles(a, progress) { return { result: buildParticles(a.sp, progress) }; },
  patches(a, progress) {
    const out = {}, transfer = [];
    a.list.forEach((it, n) => {
      const pk = buildPatch(a.P[it.i], it.i, a.pp, it.res, a.seed);
      out[it.i] = pk; transfer.push(pk.H.buffer, pk.ED.buffer, pk.CM.buffer); if (pk.B) transfer.push(pk.B.buffer);
      progress((n + 1) / a.list.length);
    });
    return { result: out, transfer };
  },
  world(a) { setupWorld(a.spec, a.settings); return { result: true }; },
  collP(a, progress) {
    const out = {}, transfer = [];
    a.list.forEach((it, n) => { const d = collMapParticle(it.i, it.nth, it.nph, it.K, a.seed); out[it.i] = { nth: it.nth, nph: it.nph, data: d }; transfer.push(d.buffer); progress((n + 1) / a.list.length); });
    return { result: out, transfer };
  },
  collW(a) { const d = collMapWaferRows(a.cw, a.j0, a.j1, a.K, a.seed); return { result: d, transfer: [d.buffer] }; },
  setColl(a) {
    W.collS = new Array(W.np).fill(null);
    for (const k in a.collS) W.collS[+k] = a.collS[k];
    W.collW = a.collW; return { result: true };
  },
  bulk(a) { return { result: bulkCalib(a.settings, a.m, a.E0, a.N, a.seed) }; },
  rows(a) { const d = imageRows(a); return { result: d, transfer: [d.buffer] }; },
  truth(a) { const r = truthRows(a); return { result: r, transfer: [r.cls.buffer, r.hgt.buffer, r.idx.buffer] }; },
};
if (typeof self !== "undefined" && typeof window === "undefined" && typeof importScripts === "function") {
  self.onmessage = (e) => {
    const { id, cmd, a } = e.data;
    try {
      let last = 0;
      const r = HANDLERS[cmd](a, (p) => { const t = Date.now(); if (t - last > 150 || p >= 1) { last = t; self.postMessage({ id, progress: p }); } });
      self.postMessage({ id, result: r.result }, r.transfer || []);
    } catch (err) { self.postMessage({ id, error: String((err && err.stack) || err) }); }
  };
}
// preview world (quick ground-truth render on the Specimen tab), kept separate from the simulation world
let PW = null;
HANDLERS.pworld = function (a) { const saved = W; setupWorld(a.spec, a.settings); PW = W; W = saved; return { result: true }; };
HANDLERS.ptruth = function (a) { if (!PW) throw new Error("no preview world"); const saved = W; W = PW; try { return HANDLERS.truth(a); } finally { W = saved; } };
// demo patch for the cross-section / plan-view tab: one sphere with its patch axis pointing straight up
HANDLERS.demoPatch = function (a) {
  const R = a.D / 2, p = makeParticle(null, R, true, a.cov, a.Tc, [0, 0, 1]);
  const pk = buildPatch(p, 0, a.pp, { NT: a.NT || 256, NPH: a.NPH || 1024 }, a.seed);
  const out = { NT: pk.NT, NPH: pk.NPH, thmax: pk.thmax, H: pk.H, B: pk.B, ED: pk.ED, R, ct: p.ct, s: p.s, R2: p.R2, nSeeds: pk.nSeeds, nIn: pk.nIn };
  const tr = [pk.H.buffer, pk.ED.buffer]; if (pk.B) tr.push(pk.B.buffer);
  return { result: out, transfer: tr };
};
