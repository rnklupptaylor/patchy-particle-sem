// node tools/patch.cjs '{overrides}' -> rim roughness and surface roughness of one patch (R 125, cov 0.25, Tc 20)
const fs = require('fs'), vm = require('vm'), path = require('path');
const src = ['kernel.js', 'specimen.js'].map((f) => fs.readFileSync(path.join(__dirname, '../src', f), 'utf8')).join('\n');
const app = fs.readFileSync(path.join(__dirname, '../src/app.html'), 'utf8'), ps = app.slice(app.indexOf('function patchStats'), app.indexOf('function coreRecord'));
const ctx = { console, Math, Float64Array, Float32Array, Uint8Array, Uint16Array, Int32Array, Map, Set, JSON, Array, Object, Number, Infinity, NaN, isFinite };
vm.createContext(ctx); vm.runInContext(src.replace(/"use strict";/g, '') + '\n' + ps, ctx);
const pp = Object.assign({ spacing: 22, hMin: 8, bumpA: 2, bumpSd: 0.75, bumpSig: 8, lobeR: 14, lobeSd: 0.05, soft: 9, inner: 2, edge: 'nose', nose: 0.5, noseTopW: 16, edgeW: 4 }, JSON.parse(process.argv[2] || '{}'));
let out = [];
for (const seed of [1, 2, 3]) {
  const p = ctx.makeParticle(null, 125, true, 0.25, 20, [0, 0, 1]); const pk = ctx.buildPatch(p, 0, pp, { NT: 256, NPH: 1024 }, seed); const st = ctx.patchStats(p, pk);
  // surface roughness: rms of top height minus the smooth lens, over bins more than 20 nm inside the rim
  const dth = pk.thmax / pk.NT; let n = 0, s1 = 0, s2 = 0;
  for (let a = 0; a < pk.NT; a++) { const th = (a + 0.5) * dth, ct = Math.cos(th), lens = Math.max(p.s * ct + Math.sqrt(Math.max(p.R2 * p.R2 - p.s * p.s * (1 - ct * ct), 0)) - p.R, pp.hMin);
    for (let b = 0; b < pk.NPH; b++) { const k = a * pk.NPH + b; if (!pk.H[k] || pk.ED[k] * 0.25 < 20) continue; const d = pk.H[k] * 0.01 - lens; n++; s1 += d; s2 += d * d; } }
  const m = s1 / n; out.push({ rim: +(st.per / st.perSmooth).toFixed(3), rms: +Math.sqrt(s2 / n - m * m).toFixed(2), cov: +st.cov.toFixed(3) });
}
console.log(JSON.stringify(out));
