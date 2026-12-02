// node tools/make_default.cjs [out.json] -> src/default_specimen.json, generated from the default settings in app.html
// (the same generator the app runs in its worker, so Restore defaults and a regeneration with the defaults agree)
const fs = require('fs'), vm = require('vm'), path = require('path');
const src = ['kernel.js', 'specimen.js'].map((f) => fs.readFileSync(path.join(__dirname, '../src', f), 'utf8')).join('\n');
const app = fs.readFileSync(path.join(__dirname, '../src/app.html'), 'utf8');
const ctx = { console, Math, Float64Array, Float32Array, Uint8Array, Uint16Array, Int32Array, Uint32Array, Map, Set, JSON, Array, Object, Number, Infinity, NaN, isFinite };
vm.createContext(ctx); vm.runInContext(src.replace(/"use strict";/g, ''), ctx);
const def = (k) => { const m = app.match(new RegExp('\\["' + k + '", "[^"]*", "[^"]*", "(?:num|int)", ([-0-9.]+), "(?:gen|spec)"')); if (!m) throw new Error(k); return +m[1]; };
const sp = { mode: 'aggregate' };
for (const k of ['N', 'D', 'Dsd', 'fracPatched', 'covSd', 'boxX', 'boxY', 'attrRange', 'attrStrength', 'compact', 'gather', 'aggSteps', 'seed']) sp[k] = def(k);
sp.cov = def('cov'); sp.Tc = def('Tc');
const P = ctx.buildParticles(sp);
fs.writeFileSync(process.argv[2] || path.join(__dirname, '../src/default_specimen.json'), JSON.stringify({ generated_with: sp, particles: P.map((p) => ({ x: p.x, y: p.y, z: p.z, R: p.R, pat: p.pat, e: p.e, s: p.s, R2: p.R2, ct: p.ct })) }));
console.log(JSON.stringify(sp), P.length);
