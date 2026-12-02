// ============================================================================================
// SEM image simulator - physics kernel (runs inside Web Workers).
// 3D Monte Carlo of an electron beam in spheres (optionally with a polycrystalline patch) on a
// substrate with a native oxide. Port of an earlier C implementation by the same author (screened Rutherford elastic scattering,
// Joy-Luo continuous slowing down, expected-value secondary-electron accounting, line-of-sight
// in-lens collection maps, height-field patches).
// Units: nm, keV. z = 0 is the top of the native oxide; the substrate fills z < 0.
// ============================================================================================
"use strict";

// ---------------------------------------------------------------- random numbers
// xoshiro128** (32-bit, fast in JS), seeded with splitmix32
function makeRng(seed) {
  let s0, s1, s2, s3;
  let z = (seed >>> 0) ^ 0x9e3779b9;
  function sm() { z = (z + 0x9e3779b9) | 0; let t = z ^ (z >>> 16); t = Math.imul(t, 0x21f0aaad); t ^= t >>> 15; t = Math.imul(t, 0x735a2d97); return (t ^ (t >>> 15)) >>> 0; }
  s0 = sm(); s1 = sm(); s2 = sm(); s3 = sm();
  if ((s0 | s1 | s2 | s3) === 0) s0 = 1;
  return function () {
    const r = Math.imul(((Math.imul(s1, 5) << 7) | (Math.imul(s1, 5) >>> 25)), 9) >>> 0;
    const t = s1 << 9;
    s2 ^= s0; s3 ^= s1; s1 ^= s2; s0 ^= s3; s2 ^= t; s3 = (s3 << 11) | (s3 >>> 21);
    return (r + 0.5) / 4294967296;
  };
}
function hash3(a, b, c) { let h = Math.imul(a ^ 0x27d4eb2d, 0x165667b1) ^ Math.imul(b + 0x9e3779b9, 0x85ebca77) ^ Math.imul(c + 0x7f4a7c15, 0xc2b2ae3d); h ^= h >>> 15; h = Math.imul(h, 0x2c1b3c6d); h ^= h >>> 12; return h >>> 0; }

// ---------------------------------------------------------------- materials
// index: 0 vacuum, 1 particle (silica), 2 patch (Ag), 3 native oxide, 4 substrate (Si)
const MAT_LIB = {
  silica: { ne: 2, Z: [14, 8], A: [28.086, 15.999], n: [1, 2], M: 60.08 },
  Ag: { ne: 1, Z: [47, 0], A: [107.868, 0], n: [1, 0], M: 107.868 },
  Au: { ne: 1, Z: [79, 0], A: [196.967, 0], n: [1, 0], M: 196.967 },
  Si: { ne: 1, Z: [14, 0], A: [28.086, 0], n: [1, 0], M: 28.086 },
};
function Jk(Z) { return (9.76 * Z + 58.5 * Math.pow(Z, -0.19)) * 1e-3; }
function alphaS(Z, E) { return 3.4e-3 * Math.pow(Z, 0.67) / E; }
function sigmaEl(Z, E) { const a = alphaS(Z, E), r = (E + 511) / (E + 1024); return 5.21e-21 * Z * Z / (E * E) * 4 * Math.PI / (a * (1 + a)) * r * r; }

// Precomputed tables on a log energy grid for speed: elastic mean free path, fraction of atom 0, stopping power
const NE_TAB = 400, E_LO = 0.05, E_HI = 40;
const LE_LO = Math.log(E_LO), LE_STEP = (Math.log(E_HI) - LE_LO) / (NE_TAB - 1);
let MATS = [];
function buildMat(spec, rho) {
  const m = { ne: spec.ne, Z: spec.Z, A: spec.A, n: spec.n, M: spec.M, rho, lam: new Float64Array(NE_TAB), f0: new Float64Array(NE_TAB), S: new Float64Array(NE_TAB) };
  const N = rho * 6.022e23 / spec.M;
  for (let k = 0; k < NE_TAB; k++) {
    const E = Math.exp(LE_LO + k * LE_STEP); let tot = 0; const s = [0, 0];
    for (let i = 0; i < spec.ne; i++) { s[i] = spec.n[i] * sigmaEl(spec.Z[i], E); tot += s[i]; }
    m.lam[k] = 1e7 / (N * tot); m.f0[k] = s[0] / tot;
    let sum = 0;
    for (let i = 0; i < spec.ne; i++) { const w = spec.n[i] * spec.A[i] / spec.M, J = Jk(spec.Z[i]); sum += w * spec.Z[i] / spec.A[i] * Math.log(1.166 * (E + 0.85 * J) / J); }
    m.S[k] = 78500.0 * rho / E * sum * 1e-7;
  }
  // Kanaya-Okayama range parameters (for the deep cut-off)
  const Zm = spec.ne === 1 ? spec.Z[0] : 10.8, Am = spec.ne === 1 ? spec.A[0] : spec.M / 3;
  m.koA = 27.6 * Am / (Math.pow(Zm, 0.889) * rho);
  return m;
}
function tabIdx(E) { let x = (Math.log(E) - LE_LO) / LE_STEP; if (x < 0) x = 0; if (x > NE_TAB - 1.001) x = NE_TAB - 1.001; return x; }
function tabGet(arr, x) { const i = x | 0, w = x - i; return arr[i] * (1 - w) + arr[i + 1] * w; }

// ---------------------------------------------------------------- world state
let W = null;   // geometry + settings
// W fields: np, PX,PY,PZ,PR,PAT,EX,EY,EZ,PS,PR2,PCT,EXT, patches[], OX, LAMSE[5], grid, collS, collW, zTop

function setupWorld(spec, settings) {
  const P = spec.particles, np = P.length;
  const w = { np, OX: spec.oxide_nm, LAMSE: settings.lamse, BULK: 0 };
  for (const k of ["PX", "PY", "PZ", "PR", "EX", "EY", "EZ", "PS", "PR2", "PCT", "EXT"]) w[k] = new Float64Array(np);
  w.PAT = new Int32Array(np); w.PIDX = new Int32Array(np).fill(-1);
  w.patches = [];
  let zTop = 0;
  for (let i = 0; i < np; i++) {
    const p = P[i];
    w.PX[i] = p.x; w.PY[i] = p.y; w.PZ[i] = p.z; w.PR[i] = p.R; w.PAT[i] = p.pat ? 1 : 0;
    w.EXT[i] = p.R;
    if (p.pat) {
      w.EX[i] = p.e[0]; w.EY[i] = p.e[1]; w.EZ[i] = p.e[2]; w.PS[i] = p.s; w.PR2[i] = p.R2; w.PCT[i] = p.ct;
      const lensExt = p.R + 2 * (p.R2 - p.R + p.s);
      const hp = spec.patches[p.patch];
      if (hp) {
        w.PIDX[i] = w.patches.length;
        w.patches.push(unpackPatch(hp));
        w.EXT[i] = Math.max(lensExt, p.R + hp.hmax + 0.01);
      } else w.EXT[i] = lensExt;
    }
    zTop = Math.max(zTop, p.z + w.EXT[i]);
  }
  w.zTop = zTop + 5;
  // materials
  w.mats = [null, buildMat(MAT_LIB[settings.particleMat || "silica"], settings.rhoParticle),
    buildMat(MAT_LIB[settings.patchMat || "Ag"], settings.rhoPatch),
    buildMat(MAT_LIB.silica, settings.rhoOxide), buildMat(MAT_LIB[settings.substrateMat || "Si"], settings.rhoSubstrate)];
  // 2D cell grid of particles (bounding discs) for region lookup and ray traversal
  let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
  for (let i = 0; i < np; i++) { x0 = Math.min(x0, w.PX[i] - w.EXT[i]); y0 = Math.min(y0, w.PY[i] - w.EXT[i]); x1 = Math.max(x1, w.PX[i] + w.EXT[i]); y1 = Math.max(y1, w.PY[i] + w.EXT[i]); }
  if (np === 0) { x0 = 0; y0 = 0; x1 = 1; y1 = 1; }
  const CS = 200;
  const g = { CS, x0: x0 - CS, y0: y0 - CS, nx: Math.ceil((x1 - x0) / CS) + 3, ny: Math.ceil((y1 - y0) / CS) + 3 };
  const lists = Array.from({ length: g.nx * g.ny }, () => []);
  for (let i = 0; i < np; i++) {
    const ia = Math.floor((w.PX[i] - w.EXT[i] - g.x0) / CS), ib = Math.floor((w.PX[i] + w.EXT[i] - g.x0) / CS);
    const ja = Math.floor((w.PY[i] - w.EXT[i] - g.y0) / CS), jb = Math.floor((w.PY[i] + w.EXT[i] - g.y0) / CS);
    for (let jj = ja; jj <= jb; jj++) for (let ii = ia; ii <= ib; ii++) lists[jj * g.nx + ii].push(i);
  }
  g.start = new Int32Array(g.nx * g.ny + 1); let n = 0;
  for (let c = 0; c < lists.length; c++) { g.start[c] = n; n += lists[c].length; }
  g.start[lists.length] = n; g.items = new Int32Array(n); n = 0;
  for (const L of lists) for (const v of L) g.items[n++] = v;
  w.grid = g; w.stamp = new Int32Array(np); w.stampN = 1;
  w.COLLMODE = 0; w.collS = null; w.collW = null;
  W = w;
  return w;
}
function unpackPatch(hp) {
  // hp: { NT, NPH, TT, TP, thmax, thag, hmax, e, t1, t2, H (Uint16 0.01 nm), ED (Uint8 0.25 nm), CM (Float32) }
  return { NT: hp.NT, NPH: hp.NPH, TT: hp.TT, TP: hp.TP, thmax: hp.thmax, thag: hp.thag, hmax: hp.hmax,
    t1x: hp.t1[0], t1y: hp.t1[1], t1z: hp.t1[2], t2x: hp.t2[0], t2y: hp.t2[1], t2z: hp.t2[2],
    H: hp.H, ED: hp.ED, CM: hp.CM, B: hp.B || null, CNP: hp.NPH / hp.TP };
}

// ---------------------------------------------------------------- patch height-field lookup
// direction (ux,uy,uz) from the core centre of particle i -> bin; sets FB_I, FB_J, FB_TH; returns 1 if inside the map
let FB_I = 0, FB_J = 0, FB_TH = 0;
function fbin(i, pt, ux, uy, uz) {
  let cu = ux * W.EX[i] + uy * W.EY[i] + uz * W.EZ[i]; if (cu > 1) cu = 1; else if (cu < -1) cu = -1;
  const t = Math.acos(cu); FB_TH = t; if (t >= pt.thmax) return 0;
  let ph = Math.atan2(ux * pt.t2x + uy * pt.t2y + uz * pt.t2z, ux * pt.t1x + uy * pt.t1y + uz * pt.t1z); if (ph < 0) ph += 2 * Math.PI;
  let a = (t / pt.thmax * pt.NT) | 0, b = (ph / (2 * Math.PI) * pt.NPH) | 0; if (a >= pt.NT) a = pt.NT - 1; if (b >= pt.NPH) b = pt.NPH - 1;
  FB_I = a; FB_J = b; return 1;
}
function fH(i, pt, ux, uy, uz) { return fbin(i, pt, ux, uy, uz) ? pt.H[FB_I * pt.NPH + FB_J] * 0.01 : 0; }
function thickAt(i, ct) { const s = W.PS[i], R2 = W.PR2[i]; const v = s * ct + Math.sqrt(Math.max(R2 * R2 - s * s * (1 - ct * ct), 0)) - W.PR[i]; return v > 0 ? v : 0; }
// is q inside the patch of particle i (height field)? also sets IN_R (distance from the core centre)
let IN_R = 0;
function inPatch(i, pt, qx, qy, qz) {
  const vx = qx - W.PX[i], vy = qy - W.PY[i], vz = qz - W.PZ[i], r = Math.sqrt(vx * vx + vy * vy + vz * vz); IN_R = r;
  const R = W.PR[i]; if (r < R || r >= R + pt.hmax) return false;
  if (!fbin(i, pt, vx / r, vy / r, vz / r)) return false;
  const k = FB_I * pt.NPH + FB_J;
  return r < R + pt.H[k] * 0.01 && (!pt.B || r >= R + pt.B[k] * 0.01);
}

// ---------------------------------------------------------------- regions
let RG_PI = -1;
function regionAt(qx, qy, qz) {
  RG_PI = -1;
  const w = W;
  if (w.BULK) return qz < 0 ? w.BULK : 0;
  if (qz < -w.OX) return 4; if (qz < 0) return 3;
  if (qz > w.zTop) return 0;
  const g = w.grid, ci = Math.floor((qx - g.x0) / g.CS), cj = Math.floor((qy - g.y0) / g.CS);
  if (ci < 0 || cj < 0 || ci >= g.nx || cj >= g.ny) return 0;
  const c = cj * g.nx + ci;
  for (let k = g.start[c]; k < g.start[c + 1]; k++) {
    const i = g.items[k], dx = qx - w.PX[i], dy = qy - w.PY[i], dz = qz - w.PZ[i], e = w.EXT[i];
    const r2 = dx * dx + dy * dy + dz * dz; if (r2 > e * e) continue;
    const R = w.PR[i]; if (r2 < R * R) { RG_PI = i; return 1; }
    if (w.PAT[i]) {
      const pi = w.PIDX[i];
      if (pi >= 0) { if (inPatch(i, w.patches[pi], qx, qy, qz)) { RG_PI = i; return 2; } }
      else { const s = w.PS[i], ax = qx - (w.PX[i] + s * w.EX[i]), ay = qy - (w.PY[i] + s * w.EY[i]), az = qz - (w.PZ[i] + s * w.EZ[i]), R2 = w.PR2[i]; if (ax * ax + ay * ay + az * az < R2 * R2) { RG_PI = i; return 2; } }
    }
  }
  return 0;
}
// ray-ball: sets RB_T0, RB_T1; returns true if hit
let RB_T0 = 0, RB_T1 = 0;
function rayBall(ox, oy, oz, dx, dy, dz, cx, cy, cz, R) {
  const px = ox - cx, py = oy - cy, pz = oz - cz, b = px * dx + py * dy + pz * dz, cc = px * px + py * py + pz * pz - R * R, D = b * b - cc;
  if (D <= 0) return false; const s = Math.sqrt(D); RB_T0 = -b - s; RB_T1 = -b + s; return true;
}
// distance to the boundary of the current region along the ray (only up to smax for the patch)
function boundaryDist(m, i, ox, oy, oz, dx, dy, dz, smax) {
  const w = W;
  if (w.BULK) return dz > 0 ? -oz / dz : 1e30;
  if (m === 4) return dz > 0 ? (-w.OX - oz) / dz : 1e30;
  if (m === 3) { if (dz > 0) return -oz / dz; if (dz < 0) return (-w.OX - oz) / dz; return 1e30; }
  const cx = w.PX[i], cy = w.PY[i], cz = w.PZ[i], R = w.PR[i];
  if (m === 1) { return rayBall(ox, oy, oz, dx, dy, dz, cx, cy, cz, R) ? Math.max(RB_T1, 0) : 0; }
  const pi = w.PIDX[i];
  if (pi >= 0) {
    const pt = w.patches[pi];
    let tc = 1e30; if (rayBall(ox, oy, oz, dx, dy, dz, cx, cy, cz, R) && RB_T0 > 1e-9) tc = RB_T0;
    const lim = Math.min(smax + 0.3, tc), h = 0.3; let t = 0;
    while (t < lim) {
      const tn = Math.min(t + h, lim);
      if (!inPatch(i, pt, ox + tn * dx, oy + tn * dy, oz + tn * dz)) {
        if (tn >= tc) return tc;
        let lo = t, hi = tn;
        for (let it = 0; it < 5; it++) { const tm = 0.5 * (lo + hi); if (inPatch(i, pt, ox + tm * dx, oy + tm * dy, oz + tm * dz)) lo = tm; else hi = tm; }
        return hi;
      }
      t = tn;
    }
    return t >= tc ? tc : 1e30;
  }
  // smooth lens patch
  const s = w.PS[i]; let best = 1e30;
  if (rayBall(ox, oy, oz, dx, dy, dz, cx + s * w.EX[i], cy + s * w.EY[i], cz + s * w.EZ[i], w.PR2[i])) best = Math.max(RB_T1, 0);
  if (rayBall(ox, oy, oz, dx, dy, dz, cx, cy, cz, R) && RB_T0 > 1e-9 && RB_T0 < best) best = RB_T0;
  return best;
}
// first entry into any solid along a vacuum ray (2D grid traversal); 1e30 = escapes upward
function hitParticle(i, ox, oy, oz, dx, dy, dz, best) {
  const w = W, cx = w.PX[i], cy = w.PY[i], cz = w.PZ[i], R = w.PR[i];
  if (!rayBall(ox, oy, oz, dx, dy, dz, cx, cy, cz, w.EXT[i]) || RB_T1 <= 1e-9 || RB_T0 > best) return best;
  if (rayBall(ox, oy, oz, dx, dy, dz, cx, cy, cz, R) && RB_T0 > 1e-9 && RB_T0 < best) best = RB_T0;
  if (!w.PAT[i]) return best;
  const pi = w.PIDX[i];
  if (pi < 0 || w.COLLMODE) {
    const s = w.PS[i];
    if (rayBall(ox, oy, oz, dx, dy, dz, cx + s * w.EX[i], cy + s * w.EY[i], cz + s * w.EZ[i], w.PR2[i]) && RB_T0 > 1e-9 && RB_T0 < best) best = RB_T0;
    return best;
  }
  const pt = w.patches[pi];
  if (!rayBall(ox, oy, oz, dx, dy, dz, cx, cy, cz, R + pt.hmax) || RB_T1 <= 1e-9) return best;
  let t = Math.max(RB_T0, 0) + 1e-6; const lim = Math.min(RB_T1, best), dth = pt.thmax / pt.NT * pt.TT, twoPi = 2 * Math.PI;
  while (t < lim) {
    const qx = ox + t * dx, qy = oy + t * dy, qz = oz + t * dz, vx = qx - cx, vy = qy - cy, vz = qz - cz, rr = Math.sqrt(vx * vx + vy * vy + vz * vz);
    const inmap = fbin(i, pt, vx / rr, vy / rr, vz / rr), th = FB_TH;
    if (inmap && rr >= R + (pt.B ? pt.B[FB_I * pt.NPH + FB_J] * 0.01 : 0) && rr < R + pt.H[FB_I * pt.NPH + FB_J] * 0.01) {
      let lo = Math.max(t - 0.3, 0), hi = t;
      for (let it = 0; it < 5; it++) { const tm = 0.5 * (lo + hi); if (inPatch(i, pt, ox + tm * dx, oy + tm * dy, oz + tm * dz)) hi = tm; else lo = tm; }
      if (hi < best) best = hi; break;
    }
    const gap = rr - R; let step;
    if (th >= pt.thag) step = Math.max(gap, rr * (th - pt.thag));
    else {
      const hc = pt.CM[((FB_I / pt.TT) | 0) * pt.CNP + ((FB_J / pt.TP) | 0)];
      const lt = Math.min(dth * R, twoPi / pt.NPH * pt.TP * R * Math.sin(Math.max(th - dth, 0)));
      step = Math.max(Math.min(gap - hc, lt), gap - pt.hmax);
    }
    t += Math.max(0.3, 0.8 * step);
  }
  return best;
}
function vacuumHit(ox, oy, oz, dx, dy, dz) {
  const w = W;
  if (w.BULK) return dz < 0 ? -oz / dz : 1e30;
  let best = dz < 0 ? -oz / dz : 1e30;
  // parameter range in which the ray is below the top of the particles
  let tEnd = best;
  if (dz > 0) { const tt = (w.zTop - oz) / dz; if (tt < tEnd) tEnd = tt; if (tEnd < 0) return best; }
  else if (oz > w.zTop) { if (dz >= 0) return best; }
  const g = w.grid, CS = g.CS;
  let tStart = 0; if (oz > w.zTop && dz < 0) tStart = (oz - w.zTop) / -dz;
  // 2D DDA from tStart to tEnd
  const sx = ox + tStart * dx, sy = oy + tStart * dy;
  let ci = Math.floor((sx - g.x0) / CS), cj = Math.floor((sy - g.y0) / CS);
  const hx = Math.hypot(dx, dy);
  const stepI = dx > 0 ? 1 : -1, stepJ = dy > 0 ? 1 : -1;
  const tDx = Math.abs(dx) > 1e-12 ? CS / Math.abs(dx) : 1e30, tDy = Math.abs(dy) > 1e-12 ? CS / Math.abs(dy) : 1e30;
  let tMx = Math.abs(dx) > 1e-12 ? tStart + ((dx > 0 ? (g.x0 + (ci + 1) * CS) - sx : sx - (g.x0 + ci * CS)) / Math.abs(dx)) : 1e30;
  let tMy = Math.abs(dy) > 1e-12 ? tStart + ((dy > 0 ? (g.y0 + (cj + 1) * CS) - sy : sy - (g.y0 + cj * CS)) / Math.abs(dy)) : 1e30;
  const st = w.stamp; const stampId = ++w.stampN; if (w.stampN > 2e9) { st.fill(0); w.stampN = 1; }
  let tCell = tStart, guard = 0;
  while (tCell <= Math.min(tEnd, best) && guard++ < 100000) {
    if (ci >= 0 && cj >= 0 && ci < g.nx && cj < g.ny) {
      const c = cj * g.nx + ci;
      for (let k = g.start[c]; k < g.start[c + 1]; k++) { const i = g.items[k]; if (st[i] === stampId) continue; st[i] = stampId; best = hitParticle(i, ox, oy, oz, dx, dy, dz, best); }
    } else {
      // outside the grid: if moving away, nothing more to hit
      if ((ci < 0 && stepI < 0) || (ci >= g.nx && stepI > 0) || (cj < 0 && stepJ < 0) || (cj >= g.ny && stepJ > 0) || hx < 1e-12) break;
    }
    if (hx < 1e-12) break;
    if (tMx < tMy) { tCell = tMx; tMx += tDx; ci += stepI; } else { tCell = tMy; tMy += tDy; cj += stepJ; }
  }
  return best;
}

// ---------------------------------------------------------------- in-lens collection (line of sight)
function losFrac(px, py, pz, nx, ny, nz, K, rnd) {
  let t1x, t1y, t1z; if (Math.abs(nz) < 0.9) { t1x = -ny; t1y = nx; t1z = 0; } else { t1x = 0; t1y = -nz; t1z = ny; }
  const l = Math.hypot(t1x, t1y, t1z); t1x /= l; t1y /= l; t1z /= l;
  const t2x = ny * t1z - nz * t1y, t2y = nz * t1x - nx * t1z, t2z = nx * t1y - ny * t1x;
  const ox = px + 0.3 * nx, oy = py + 0.3 * ny, oz = pz + 0.3 * nz; let ok = 0;
  for (let k = 0; k < K; k++) {
    const u = rnd(), ph = 2 * Math.PI * rnd(), s = Math.sqrt(u), c = Math.sqrt(1 - u), cp = Math.cos(ph) * s, sp = Math.sin(ph) * s;
    const dx = c * nx + cp * t1x + sp * t2x, dy = c * ny + cp * t1y + sp * t2y, dz = c * nz + cp * t1z + sp * t2z;
    if (vacuumHit(ox, oy, oz, dx, dy, dz) > 1e29) ok++;
  }
  return ok / K;
}
// outer surface along direction u of particle i: radius and normal (for collection maps)
let AH_NX = 0, AH_NY = 0, AH_NZ = 0;
function agHeight(i, ux, uy, uz) {
  const w = W; AH_NX = ux; AH_NY = uy; AH_NZ = uz;
  if (!w.PAT[i]) return 0;
  const pi = w.PIDX[i];
  if (pi < 0) {
    const cu = ux * w.EX[i] + uy * w.EY[i] + uz * w.EZ[i]; if (cu <= w.PCT[i]) return 0;
    const H = thickAt(i, cu); if (H <= 0) return 0; const s = w.PS[i], R = w.PR[i];
    let nx = (R + H) * ux - s * w.EX[i], ny = (R + H) * uy - s * w.EY[i], nz = (R + H) * uz - s * w.EZ[i]; const l = Math.hypot(nx, ny, nz);
    AH_NX = nx / l; AH_NY = ny / l; AH_NZ = nz / l; return H;
  }
  const pt = w.patches[pi]; if (!fbin(i, pt, ux, uy, uz)) return 0;
  const a = FB_I, b = FB_J, NPH = pt.NPH, Hs = pt.H; const H = Hs[a * NPH + b] * 0.01; if (H <= 0) return 0;
  const ex = w.EX[i], ey = w.EY[i], ez = w.EZ[i], cu = ux * ex + uy * ey + uz * ez, st = Math.sqrt(Math.max(1e-12, 1 - cu * cu));
  const A = ux * pt.t1x + uy * pt.t1y + uz * pt.t1z, B = ux * pt.t2x + uy * pt.t2y + uz * pt.t2z, cp = A / st, sp = B / st;
  const ethx = cu * (cp * pt.t1x + sp * pt.t2x) - st * ex, ethy = cu * (cp * pt.t1y + sp * pt.t2y) - st * ey, ethz = cu * (cp * pt.t1z + sp * pt.t2z) - st * ez;
  const ephx = -sp * pt.t1x + cp * pt.t2x, ephy = -sp * pt.t1y + cp * pt.t2y, ephz = -sp * pt.t1z + cp * pt.t2z;
  const a0 = a > 0 ? a - 1 : 0, a1 = a < pt.NT - 1 ? a + 1 : pt.NT - 1, b0 = (b + NPH - 1) % NPH, b1 = (b + 1) % NPH;
  const r = w.PR[i] + H, dth = pt.thmax / pt.NT, dph = 2 * Math.PI / NPH;
  const gth = (Hs[a1 * NPH + b] - Hs[a0 * NPH + b]) * 0.01 / ((a1 - a0) * dth * r), gph = (Hs[a * NPH + b1] - Hs[a * NPH + b0]) * 0.01 / (2 * dph * r * st);
  let nx = ux - gth * ethx - gph * ephx, ny = uy - gth * ethy - gph * ephy, nz = uz - gth * ethz - gph * ephz; const l = Math.hypot(nx, ny, nz);
  AH_NX = nx / l; AH_NY = ny / l; AH_NZ = nz / l; return H;
}
// collection map of particle i: NTH x NPH bins over the sphere directions from the core centre
function collMapParticle(i, NTH, NPHc, K, seed) {
  const w = W, out = new Float32Array(NTH * NPHc), rnd = makeRng(hash3(seed, 1000 + i, 7));
  w.COLLMODE = 1;
  for (let a = 0; a < NTH; a++) for (let b = 0; b < NPHc; b++) {
    const th = (a + 0.5) * Math.PI / NTH, ph = (b + 0.5) * 2 * Math.PI / NPHc, ux = Math.sin(th) * Math.cos(ph), uy = Math.sin(th) * Math.sin(ph), uz = Math.cos(th);
    const H = agHeight(i, ux, uy, uz), nx = AH_NX, ny = AH_NY, nz = AH_NZ, rad = w.PR[i] + H;
    out[a * NPHc + b] = losFrac(w.PX[i] + rad * ux, w.PY[i] + rad * uy, w.PZ[i] + rad * uz, nx, ny, nz, K, rnd);
  }
  w.COLLMODE = 0;
  return out;
}
function collMapWaferRows(cw, j0, j1, K, seed) {
  // cw: { x0, y0, px, nx, ny }; returns rows j0..j1-1
  const w = W, out = new Float32Array((j1 - j0) * cw.nx);
  w.COLLMODE = 1;
  for (let j = j0; j < j1; j++) {
    const rnd = makeRng(hash3(seed, 777777 + j, 3));
    for (let i = 0; i < cw.nx; i++) {
      const x = cw.x0 + (i + 0.5) * cw.px, y = cw.y0 + (j + 0.5) * cw.px;
      out[(j - j0) * cw.nx + i] = regionAt(x, y, 0.5) ? 0 : losFrac(x, y, 0, 0, 0, 1, K, rnd);
    }
  }
  w.COLLMODE = 0;
  return out;
}
function collSphere(i, ux, uy, uz) {
  const m = W.collS[i]; if (!m) return 1;
  const NTH = m.nth, NPHc = m.nph, C = m.data;
  const th = Math.acos(Math.max(-1, Math.min(1, uz))); let ph = Math.atan2(uy, ux); if (ph < 0) ph += 2 * Math.PI;
  const fa = th / Math.PI * NTH - 0.5, fb = ph / (2 * Math.PI) * NPHc - 0.5; let a = Math.floor(fa); const b = Math.floor(fb); const wa = fa - a, wb = fb - b;
  let a1 = a + 1; if (a < 0) a = 0; if (a1 >= NTH) a1 = NTH - 1; if (a >= NTH) a = NTH - 1;
  const b0 = (b + NPHc) % NPHc, b1 = (b + 1) % NPHc;
  return (1 - wa) * ((1 - wb) * C[a * NPHc + b0] + wb * C[a * NPHc + b1]) + wa * ((1 - wb) * C[a1 * NPHc + b0] + wb * C[a1 * NPHc + b1]);
}
function collWafer(x, y) {
  const cw = W.collW; if (!cw) return 1;
  const fi = (x - cw.x0) / cw.px - 0.5, fj = (y - cw.y0) / cw.px - 0.5, i = Math.floor(fi), j = Math.floor(fj);
  if (i < 0 || j < 0 || i + 1 >= cw.nx || j + 1 >= cw.ny) return 1.0;
  const wi = fi - i, wj = fj - j, C = cw.data, n = cw.nx;
  return (1 - wj) * ((1 - wi) * C[j * n + i] + wi * C[j * n + i + 1]) + wj * ((1 - wi) * C[(j + 1) * n + i] + wi * C[(j + 1) * n + i + 1]);
}

// ---------------------------------------------------------------- SE escape + collection at a generation point
let SE_PE = 0;
function seEsc(m, i, qx, qy, qz) {
  const w = W, lam = w.LAMSE[m]; let d, coll = 1, att = 1;
  if (w.BULK) { d = -qz; SE_PE = 0.5 * Math.exp(-d / lam); return SE_PE; }
  if (m === 3 || m === 4) { d = -qz; coll = collWafer(qx, qy); }
  else {
    const vx = qx - w.PX[i], vy = qy - w.PY[i], vz = qz - w.PZ[i], r = Math.sqrt(vx * vx + vy * vy + vz * vz), ir = r > 1e-9 ? 1 / r : 1;
    const ux = vx * ir, uy = vy * ir, uz = vz * ir, R = w.PR[i], pi = w.PIDX[i];
    if (m === 1) {
      d = R - r;
      if (w.PAT[i]) {
        let H;
        if (pi >= 0) { const pt = w.patches[pi]; H = 0; if (fbin(i, pt, ux, uy, uz)) { const k = FB_I * pt.NPH + FB_J; H = (pt.H[k] - (pt.B ? pt.B[k] : 0)) * 0.01; } }
        else { const cu = ux * w.EX[i] + uy * w.EY[i] + uz * w.EZ[i]; H = cu > w.PCT[i] ? thickAt(i, cu) : 0; }
        if (H > 0) att = Math.exp(-H / w.LAMSE[2]);
      }
    } else if (pi >= 0) {
      const pt = w.patches[pi];
      if (fbin(i, pt, ux, uy, uz)) { const k = FB_I * pt.NPH + FB_J; d = R + pt.H[k] * 0.01 - r; if (w.BOTESC && pt.B && pt.B[k] > 0) { const db = r - R - pt.B[k] * 0.01; if (db < d) d = db; } const ed = pt.ED[k] * 0.25 * r / R; if (ed < d) d = ed; } else d = 0;
    } else {
      const s = w.PS[i], ax = qx - (w.PX[i] + s * w.EX[i]), ay = qy - (w.PY[i] + s * w.EY[i]), az = qz - (w.PZ[i] + s * w.EZ[i]);
      d = w.PR2[i] - Math.sqrt(ax * ax + ay * ay + az * az);
    }
    coll = collSphere(i, ux, uy, uz);
  }
  if (d < 0) d = 0;
  const pe = 0.5 * Math.exp(-d / lam) * att; SE_PE = pe; return pe * coll;
}

// ---------------------------------------------------------------- one primary trajectory
// acc: Float64Array(10): 0-3 SE1 part per origin material, 4-7 the rest, 8 BSE fraction, 9 SE escaped (dE units)
const EMIN = 0.1;
function track(ox, oy, oz, dx, dy, dz, E, rnd, acc) {
  const w = W; let m = regionAt(ox, oy, oz), i = RG_PI, guard = 0, path = 0;
  while (E > EMIN && guard++ < 100000) {
    if (m === 0) {
      const t = vacuumHit(ox, oy, oz, dx, dy, dz);
      if (t > 1e29) { if (dz > 0) acc[8] += 1; return; }
      ox += (t + 1e-6) * dx; oy += (t + 1e-6) * dy; oz += (t + 1e-6) * dz;
      m = regionAt(ox, oy, oz); i = RG_PI;
      if (m === 0) { ox += 1e-4 * dx; oy += 1e-4 * dy; oz += 1e-4 * dz; m = regionAt(ox, oy, oz); i = RG_PI; }
      continue;
    }
    const M = w.mats[m];
    if (m === 4 && !w.BULK) { if (-oz > M.koA * Math.pow(E, 1.67) + 30) return; }
    if (w.BULK) { if (-oz > M.koA * Math.pow(E, 1.67) + 40) return; }
    const x = tabIdx(E), lam = tabGet(M.lam, x), f0 = tabGet(M.f0, x);
    const s = -lam * Math.log(rnd()), tb = boundaryDist(m, i, ox, oy, oz, dx, dy, dz, s);
    let L = s < tb ? s : tb;
    const S = tabGet(M.S, x); let dE = S * L; if (dE > E) { dE = E; L = E / S; }
    // SE accounting along the path element
    seEsc(m, i, ox, oy, oz); const pe0 = SE_PE, lamse = w.LAMSE[m];
    let n = Math.ceil(L / (0.5 * lamse)); if (n < 1) n = 1; if (n > 400) n = 400;
    const dstart = -Math.log(Math.max(2 * pe0, 1e-300)) * lamse;
    if (dstart - L > 8 * lamse && m !== 2) n = 0;
    const de = dE / (n > 0 ? n : 1);
    for (let k = 0; k < n; k++) {
      const f = (k + 0.5) / n * L, c = seEsc(m, i, ox + f * dx, oy + f * dy, oz + f * dz);
      acc[(path + f < 30 ? 0 : 4) + m - 1] += de * c; acc[9] += de * SE_PE;
    }
    ox += L * dx; oy += L * dy; oz += L * dz; E -= dE; path += L;
    if (s < tb) {
      const Z = (M.ne === 2 && rnd() > f0) ? M.Z[1] : M.Z[0];
      const a = alphaS(Z, E > EMIN ? E : EMIN), R = rnd(), ct = 1 - 2 * a * R / (1 + a - R), st = Math.sqrt(Math.max(0, 1 - ct * ct)), ph = 2 * Math.PI * rnd();
      const cph = Math.cos(ph), sph = Math.sin(ph); let nx, ny, nz;
      if (Math.abs(dz) > 0.99999) { nx = st * cph; ny = st * sph; nz = ct * (dz > 0 ? 1 : -1); }
      else { const sq = Math.sqrt(1 - dz * dz); nx = st * (dx * dz * cph - dy * sph) / sq + dx * ct; ny = st * (dy * dz * cph + dx * sph) / sq + dy * ct; nz = -st * cph * sq + dz * ct; }
      const l = Math.sqrt(nx * nx + ny * ny + nz * nz); dx = nx / l; dy = ny / l; dz = nz / l;
    } else {
      ox += 1e-5 * dx; oy += 1e-5 * dy; oz += 1e-5 * dz; m = regionAt(ox, oy, oz); i = RG_PI;
    }
  }
}
// bulk calibration: sum(dE * P_escape) per primary for a flat half-space of material m, and eta
function bulkCalib(settings, m, E0, N, seed) {
  const saved = W;
  const w = { BULK: m, LAMSE: settings.lamse, mats: [null,
    buildMat(MAT_LIB[settings.particleMat || "silica"], settings.rhoParticle), buildMat(MAT_LIB[settings.patchMat || "Ag"], settings.rhoPatch),
    buildMat(MAT_LIB.silica, settings.rhoOxide), buildMat(MAT_LIB[settings.substrateMat || "Si"], settings.rhoSubstrate)] };
  W = w; const acc = new Float64Array(10), rnd = makeRng(hash3(seed, m, 99));
  for (let k = 0; k < N; k++) track(0, 0, 1, 0, 0, -1, E0, rnd, acc);
  W = saved;
  return { S: (acc[m - 1] + acc[m + 3]) / N, S1: acc[m - 1] / N, eta: acc[8] / N };
}
// image rows j0..j1-1 of the region; returns Float32Array(10 * rows * nx), channel-major per row block
function imageRows(job) {
  const { x0, y0, px, nx, j0, j1, N, E0, fwhm, alpha, zf, seed } = job;
  const rows = j1 - j0, out = new Float32Array(10 * rows * nx), acc = new Float64Array(10), sig = fwhm / 2.355;
  const zs = W.zTop + 20;
  for (let j = j0; j < j1; j++) for (let i = 0; i < nx; i++) {
    const rnd = makeRng(hash3(seed, j, i)); acc.fill(0);
    const cx = x0 + (i + 0.5) * px, cy = y0 - (j + 0.5) * px;
    for (let k = 0; k < N; k++) {
      const u1 = rnd(), u2 = rnd(), g = Math.sqrt(-2 * Math.log(u1)), fx = cx + sig * g * Math.cos(2 * Math.PI * u2), fy = cy + sig * g * Math.sin(2 * Math.PI * u2);
      const ra = alpha * Math.sqrt(rnd()), pa = 2 * Math.PI * rnd(), dx = Math.sin(ra) * Math.cos(pa), dy = Math.sin(ra) * Math.sin(pa), dz = -Math.cos(ra);
      const tt = (zs - zf) / -dz;
      track(fx - tt * dx, fy - tt * dy, zs, dx, dy, dz, E0, rnd, acc);
    }
    for (let c = 0; c < 10; c++) out[(c * rows + (j - j0)) * nx + i] = acc[c] / N;
  }
  return out;
}
// ground truth (top view): class 0 substrate, 1 particle, 2 patch; height (nm); particle index
function truthRows(job) {
  const { x0, y0, px, nx, j0, j1 } = job, rows = j1 - j0;
  const cls = new Uint8Array(rows * nx), hgt = new Float32Array(rows * nx), idx = new Int32Array(rows * nx).fill(-1);
  const w = W, g = w.grid;
  for (let j = j0; j < j1; j++) for (let i = 0; i < nx; i++) {
    const x = x0 + (i + 0.5) * px, y = y0 - (j + 0.5) * px;
    // vertical ray down from the top: first solid hit
    const t = vacuumHit(x, y, w.zTop + 1, 0, 0, -1), z = w.zTop + 1 - t;
    const k = (j - j0) * nx + i;
    if (z > 0.01) { const m = regionAt(x, y, z - 0.05); cls[k] = m === 2 ? 2 : m === 1 ? 1 : 0; hgt[k] = z; idx[k] = RG_PI; }
  }
  return { cls, hgt, idx };
}
