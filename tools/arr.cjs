// node tools/arr.cjs '{"attrRange":260,...}'  -> cluster statistics of a generated arrangement
const fs = require('fs'), vm = require('vm'), path = require('path');
const src = ['kernel.js', 'specimen.js'].map((f) => fs.readFileSync(path.join(__dirname, '../src', f), 'utf8')).join('\n');
const ctx = { console, Math, Float64Array, Float32Array, Uint8Array, Uint16Array, Int32Array, Uint32Array, Map, Set, JSON, Array, Object, Number, Infinity, NaN, isFinite, performance: { now: () => Date.now() } };
vm.createContext(ctx); vm.runInContext(src.replace(/"use strict";/g, ''), ctx);
const base = { mode: 'aggregate', N: 100, D: 250, Dsd: 5, fracPatched: 0.95, cov: 0.25, covSd: 10, Tc: 20, boxX: 5500, boxY: 4000, attrRange: 50, attrStrength: 1.5, aggSteps: 3000, seed: 20261202, compact: 1.5, gather: 0 };
const sp = Object.assign({}, base, JSON.parse(process.argv[2] || '{}'));
const t0 = Date.now(); const P = ctx.buildParticles(sp); const dt = (Date.now() - t0) / 1000;
const SUP = P.map(ctx.supportFn), N = P.length, par = [...Array(N).keys()], find = (i) => par[i] === i ? i : (par[i] = find(par[i]));
let minGap = 1e9; const deg = new Array(N).fill(0);
for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) { const dx = P[j].x - P[i].x, dy = P[j].y - P[i].y, r = Math.hypot(dx, dy); if (r > 800) continue; const a = Math.atan2(dy, dx), gap = r - ctx.supAt(SUP[i], a) - ctx.supAt(SUP[j], a + Math.PI); minGap = Math.min(minGap, gap); if (gap < 4) { par[find(i)] = find(j); deg[i]++; deg[j]++; } }
const sizes = {}; for (let i = 0; i < N; i++) sizes[find(i)] = (sizes[find(i)] || 0) + 1; const S = Object.values(sizes).sort((a, b) => b - a);
let x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9; for (const p of P) { x0 = Math.min(x0, p.x - p.R); x1 = Math.max(x1, p.x + p.R); y0 = Math.min(y0, p.y - p.R); y1 = Math.max(y1, p.y + p.R); }
console.log(JSON.stringify({ t: dt, clusters: S.length, sizes: S.slice(0, 12), singles: S.filter((s) => s === 1).length, meanCoord: +(deg.reduce((a, b) => a + b, 0) / N).toFixed(2), minGap: +minGap.toFixed(1), extent: [Math.round(x1 - x0), Math.round(y1 - y0)] }));
if (process.argv[3]) fs.writeFileSync(process.argv[3], JSON.stringify(P.map((p) => ({ x: p.x, y: p.y, R: p.R }))));
