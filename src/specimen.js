// ============================================================================================
// Specimen builder: spheres with lens-shaped polycrystalline patches on a substrate.
// - Particle geometry: a lens patch = region outside the core and inside a second, offset sphere (circular rim,
//   thickest in the middle). Coverage = cap area fraction, centre thickness T.
// - Arrangement: single particle (+ optional touching neighbours), or drying-like 2D Langevin aggregation
//   (short-range attraction, hard-core repulsion, annealed noise) -> close-packed islands.
// - Patch surface: height field over the patch (theta', phi' around the patch axis): continuous film + gently bumpy
//   grains (Gaussian bumps), outline = soft union of rounded lobes around the rim grains, and an edge profile
//   (rounded nose with slight undercut, step, or wedge).
// Units: nm.
// ============================================================================================
"use strict";

function gauss(rnd) { let u = rnd(); if (u < 1e-12) u = 1e-12; return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * rnd()); }
function clamp(v, a, b) { return v < a ? a : v > b ? b : v; }
function norm3(v) { const l = Math.hypot(v[0], v[1], v[2]); return [v[0] / l, v[1] / l, v[2] / l]; }
function cross3(a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; }
function randUnit(rnd) { return norm3([gauss(rnd), gauss(rnd), gauss(rnd)]); }

// lens patch geometry for core radius R, cap area fraction cov, centre thickness T (nm, absolute)
function lensGeom(R, cov, T) {
  const th = Math.acos(1 - 2 * cov), s = ((R + T) ** 2 - R * R) / (2 * (R + T) - 2 * R * Math.cos(th)), R2 = R + T - s;
  return { s, R2, ct: Math.cos(th), th };
}
const FIB = (() => { const n = 1500, a = []; for (let i = 0; i < n; i++) { const ph = Math.acos(1 - 2 * (i + 0.5) / n), t = Math.PI * (1 + Math.sqrt(5)) * (i + 0.5); a.push([Math.cos(t) * Math.sin(ph), Math.sin(t) * Math.sin(ph), Math.cos(ph)]); } return a; })();
// points on the outer lens surface (relative to the core centre)
function lensPoints(p) {
  const out = [];
  for (const u of FIB) { const q = [p.s * p.e[0] + p.R2 * u[0], p.s * p.e[1] + p.R2 * u[1], p.s * p.e[2] + p.R2 * u[2]]; if (Math.hypot(q[0], q[1], q[2]) >= p.R) out.push(q); }
  return out;
}
const NANG = 72;
function supportFn(p) {
  const h = new Float64Array(NANG).fill(p.R);
  if (p.pat) { const pts = lensPoints(p); for (let k = 0; k < NANG; k++) { const a = 2 * Math.PI * k / NANG, c = Math.cos(a), s = Math.sin(a); for (const q of pts) { const v = q[0] * c + q[1] * s; if (v > h[k]) h[k] = v; } } }
  return h;
}
function restHeight(p) { let zmin = -p.R; if (p.pat) for (const q of lensPoints(p)) if (q[2] < zmin) zmin = q[2]; return -zmin; }
function makeParticle(rnd, R, patched, cov, Tc, axis) {
  const p = { R, pat: patched ? 1 : 0, e: [0, 0, 1], s: 0, R2: 0, ct: 1, cover: 0, T: 0 };
  if (patched) { p.e = axis || randUnit(rnd); const T = Tc; const g = lensGeom(R, cov, T); p.s = g.s; p.R2 = g.R2; p.ct = g.ct; p.cover = cov; p.T = T; }
  return p;
}

// ------------------------------------------------------------------ arrangement
// sp: specimen parameters (see ui defaults). progress(f) optional.
function buildParticles(sp, progress) {
  const rnd = makeRng(hash3(sp.seed >>> 0, 11, 1));
  const P = [];
  if (sp.mode === "single") {
    const R = sp.D / 2, tilt = sp.tiltDeg * Math.PI / 180, az = sp.azDeg * Math.PI / 180;
    const ax = [Math.sin(tilt) * Math.cos(az), Math.sin(tilt) * Math.sin(az), Math.cos(tilt)];
    const c = makeParticle(rnd, R, true, sp.cov, sp.Tc, ax); c.x = 0; c.y = 0; P.push(c);
    const sup0 = supportFn(c);
    for (let k = 0; k < sp.neighbours; k++) {
      const Rn = Math.max(20, sp.D / 2 * (1 + sp.Dsd / 100 * gauss(rnd)));
      const covn = clamp(sp.cov * (1 + sp.covSd / 100 * gauss(rnd)), 0.05, 0.45);
      const n = makeParticle(rnd, Rn, rnd() < sp.fracPatched, covn, sp.Tc);
      const a = 2 * Math.PI * (k + 0.5) / Math.max(sp.neighbours, 1) + 0.6 * (rnd() - 0.5) / Math.max(sp.neighbours, 1);
      const sn = supportFn(n), ka = Math.round(a / (2 * Math.PI) * NANG) % NANG, kb = (ka + NANG / 2) % NANG;
      const d = sup0[ka] + sn[kb] + 1; n.x = d * Math.cos(a); n.y = d * Math.sin(a); P.push(n);
    }
    // overlap clean-up among neighbours (keep the centre fixed)
    relax(P, P.map(supportFn), 300, 0);
  } else {
    const N = sp.N, BX = sp.boxX, BY = sp.boxY, margin = Math.min(150, 0.2 * Math.min(BX, BY));
    const idx = []; for (let i = 0; i < N; i++) idx.push(i);
    const nPat = Math.round(N * sp.fracPatched); for (let i = N - 1; i > 0; i--) { const j = Math.floor(rnd() * (i + 1)); [idx[i], idx[j]] = [idx[j], idx[i]]; }
    const isPat = new Uint8Array(N); for (let k = 0; k < nPat; k++) isPat[idx[k]] = 1;
    for (let i = 0; i < N; i++) {
      const R = Math.max(10, sp.D / 2 * (1 + sp.Dsd / 100 * gauss(rnd)));
      const cov = clamp(sp.cov * (1 + sp.covSd / 100 * gauss(rnd)), 0.05, 0.45);
      const p = makeParticle(rnd, R, isPat[i], cov, sp.Tc); p.x = margin + rnd() * (BX - 2 * margin); p.y = margin + rnd() * (BY - 2 * margin); P.push(p);
    }
    const SUP = P.map(supportFn);
    aggregate(P, SUP, sp, rnd, margin, progress);
    relax(P, SUP, 500, -1);
  }
  for (const p of P) p.z = restHeight(p);
  return P;
}
function supAt(h, ang) { let k = Math.round(ang / (2 * Math.PI) * NANG) % NANG; if (k < 0) k += NANG; return h[k]; }
function aggregate(P, SUP, sp, rnd, margin, progress) {
  const N = P.length, steps = sp.aggSteps, RANGE = sp.attrRange, STR = sp.attrStrength;
  let maxSup = 0; for (const h of SUP) for (const v of h) maxSup = Math.max(maxSup, v);
  const cut = 2 * maxSup + RANGE + 80, X = new Float64Array(N), Y = new Float64Array(N);
  for (let i = 0; i < N; i++) { X[i] = P[i].x; Y[i] = P[i].y; }
  let pairs = [], CL = null;
  const FX = new Float64Array(N), FY = new Float64Array(N);
  for (let it = 0; it < steps; it++) {
    if (it % 20 === 0) {   // neighbour list (cell grid)
      pairs = []; const cs = cut, cells = new Map();
      for (let i = 0; i < N; i++) { const k = Math.floor(X[i] / cs) + "," + Math.floor(Y[i] / cs); if (!cells.has(k)) cells.set(k, []); cells.get(k).push(i); }
      for (let i = 0; i < N; i++) { const ci = Math.floor(X[i] / cs), cj = Math.floor(Y[i] / cs);
        for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) { const L = cells.get((ci + a) + "," + (cj + b)); if (L) for (const j of L) if (j > i) pairs.push(i, j); } }
      if (progress && it % 400 === 0) progress(it / steps);
    }
    FX.fill(0); FY.fill(0);
    const on = Math.min(1, it / 500);
    for (let k = 0; k < pairs.length; k += 2) {
      const i = pairs[k], j = pairs[k + 1], dx = X[j] - X[i], dy = Y[j] - Y[i], r = Math.hypot(dx, dy) + 1e-9;
      const ang = Math.atan2(dy, dx), c = supAt(SUP[i], ang) + supAt(SUP[j], ang + Math.PI) + 1.0, gap = r - c;
      let f = 0; if (gap < 0) f = 0.5 * gap; else if (gap < RANGE) f = STR * (1 - gap / RANGE) * on; else continue;
      const ux = dx / r, uy = dy / r; FX[i] += f * ux; FY[i] += f * uy; FX[j] -= f * ux; FY[j] -= f * uy;
    }
    // cluster compaction (capillary pull while drying): every core drifts towards the centre of the cluster it touches
    const CP = (sp.compact || 0) * (it < 0.9 * steps ? 1 : 0);
    if (CP > 0 && it % 10 === 0) {
      CL = new Int32Array(N); for (let i = 0; i < N; i++) CL[i] = i;
      const fd = (i) => { while (CL[i] !== i) { CL[i] = CL[CL[i]]; i = CL[i]; } return i; };
      for (let k = 0; k < pairs.length; k += 2) { const i = pairs[k], j = pairs[k + 1], dx = X[j] - X[i], dy = Y[j] - Y[i], r = Math.hypot(dx, dy), ang = Math.atan2(dy, dx);
        if (r - supAt(SUP[i], ang) - supAt(SUP[j], ang + Math.PI) < 4) CL[fd(i)] = fd(j); }
      for (let i = 0; i < N; i++) CL[i] = fd(i);
    }
    // drift towards the field centre (a receding drying front gathers all cores into one island)
    const GA = (sp.gather || 0) * (it < 0.9 * steps ? 1 : 0);
    if (GA > 0) { const cx = sp.boxX / 2, cy = sp.boxY / 2; for (let i = 0; i < N; i++) { const dx = cx - X[i], dy = cy - Y[i], r = Math.hypot(dx, dy) + 1e-9, f = GA * Math.min(1, r / 50); FX[i] += f * dx / r; FY[i] += f * dy / r; } }
    if (CP > 0 && CL) {
      const sx = new Float64Array(N), sy = new Float64Array(N), sn = new Float64Array(N);
      for (let i = 0; i < N; i++) { sx[CL[i]] += X[i]; sy[CL[i]] += Y[i]; sn[CL[i]]++; }
      for (let i = 0; i < N; i++) { const c = CL[i]; if (sn[c] < 2) continue; const dx = sx[c] / sn[c] - X[i], dy = sy[c] / sn[c] - Y[i], r = Math.hypot(dx, dy) + 1e-9, f = CP * Math.min(1, r / 50); FX[i] += f * dx / r; FY[i] += f * dy / r; }
    }
    const T = 6.0 * Math.sqrt(Math.max(0, 1 - it / (0.85 * steps)));
    for (let i = 0; i < N; i++) {
      X[i] = clamp(X[i] + 0.5 * FX[i] + T * gauss(rnd), margin, sp.boxX - margin);
      Y[i] = clamp(Y[i] + 0.5 * FY[i] + T * gauss(rnd), margin, sp.boxY - margin);
    }
  }
  for (let i = 0; i < N; i++) { P[i].x = X[i]; P[i].y = Y[i]; }
}
function relax(P, SUP, iters, fixed) {
  const N = P.length;
  for (let it = 0; it < iters; it++) {
    let worst = 0; const FX = new Float64Array(N), FY = new Float64Array(N);
    for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
      const dx = P[j].x - P[i].x, dy = P[j].y - P[i].y, r = Math.hypot(dx, dy) + 1e-9; if (r > 1200) continue;
      const ang = Math.atan2(dy, dx), gap = r - (supAt(SUP[i], ang) + supAt(SUP[j], ang + Math.PI) + 0.5);
      if (gap < 0) { worst = Math.min(worst, gap); const f = 0.55 * gap, ux = dx / r, uy = dy / r; FX[i] += f * ux; FY[i] += f * uy; FX[j] -= f * ux; FY[j] -= f * uy; }
    }
    if (worst >= 0) break;
    for (let i = 0; i < N; i++) if (i !== fixed) { P[i].x += FX[i]; P[i].y += FY[i]; }
  }
}

// ------------------------------------------------------------------ patch height field
// pp: patch-surface parameters; res: { NT, NPH }; returns packed patch for kernel.unpackPatch
const TT = 8, TP = 16;
function buildPatch(p, idx, pp, res, seed) {
  const rnd = makeRng(hash3(seed >>> 0, 5000 + idx, 17));
  const NT = res.NT, NPH = res.NPH, R = p.R, e = p.e;
  let t1 = cross3(e, Math.abs(e[2]) < 0.9 ? [0, 0, 1] : [1, 0, 0]); t1 = norm3(t1); const t2 = cross3(e, t1);
  const thR = Math.acos(clamp(p.ct, -1, 1)), thSeed = Math.min(thR + 25 / R, Math.PI), thMax = Math.min(thR + 45 / R, Math.PI);
  // grain seeds: random sequential addition on the cap (min chord spacing)
  const U = []; let fails = 0; const sp2 = (pp.spacing / R) ** 2, cmin = Math.cos(thSeed);
  while (fails < 800 && U.length < 20000) {
    const cu = cmin + (1 - cmin) * rnd(), ph = 2 * Math.PI * rnd(), st = Math.sqrt(Math.max(0, 1 - cu * cu)), c = Math.cos(ph) * st, s = Math.sin(ph) * st;
    const u = [cu * e[0] + c * t1[0] + s * t2[0], cu * e[1] + c * t1[1] + s * t2[1], cu * e[2] + c * t1[2] + s * t2[2]];
    let ok = true; for (const v of U) { const dx = v[0] - u[0], dy = v[1] - u[1], dz = v[2] - u[2]; if (dx * dx + dy * dy + dz * dz < sp2) { ok = false; break; } }
    if (!ok) { fails++; continue; } U.push(u); fails = 0;
  }
  const nS = U.length, amp = new Float64Array(nS), rho = new Float64Array(nS), inside = new Uint8Array(nS);
  for (let k = 0; k < nS; k++) {
    amp[k] = pp.bumpA > 0 ? Math.max(0.5, pp.bumpA + pp.bumpSd * gauss(rnd)) : 0; rho[k] = pp.lobeR * clamp(1 + pp.lobeSd * gauss(rnd), 0.7, 1.3);
    inside[k] = (U[k][0] * e[0] + U[k][1] * e[1] + U[k][2] * e[2]) > p.ct ? 1 : 0;
  }
  // 3D hash of seeds (positions on the sphere of radius R)
  const CSZ = Math.max(pp.lobeR * 1.3 + 6 * pp.soft, 4 * pp.bumpSig, 10), cells = new Map();
  const key = (a, b, c) => (a + 512) * 1048576 + (b + 512) * 1024 + (c + 512);
  for (let k = 0; k < nS; k++) { const kk = key(Math.floor(U[k][0] * R / CSZ), Math.floor(U[k][1] * R / CSZ), Math.floor(U[k][2] * R / CSZ)); if (!cells.has(kk)) cells.set(kk, []); cells.get(kk).push(k); }
  const H = new Uint16Array(NT * NPH), ED = new Uint8Array(NT * NPH), B = pp.edge === "nose" ? new Uint8Array(NT * NPH) : null;
  const thIn = Math.max(thR - pp.inner / R, 0), s = p.s, R2 = p.R2, sig2 = 2 * pp.bumpSig * pp.bumpSig, soft = pp.soft;
  let hmax = 0, rowMax = -1;
  const near = [];
  for (let a = 0; a < NT; a++) {
    const th = (a + 0.5) * thMax / NT, ct = Math.cos(th), st = Math.sin(th);
    for (let b = 0; b < NPH; b++) {
      const ph = (b + 0.5) * 2 * Math.PI / NPH, c = Math.cos(ph) * st, sn = Math.sin(ph) * st;
      const gx = ct * e[0] + c * t1[0] + sn * t2[0], gy = ct * e[1] + c * t1[1] + sn * t2[1], gz = ct * e[2] + c * t1[2] + sn * t2[2];
      const ci = Math.floor(gx * R / CSZ), cj = Math.floor(gy * R / CSZ), ck = Math.floor(gz * R / CSZ);
      // soft-min outline over in-patch seeds, and the bump sum
      let zmin = Infinity, bump = 0; near.length = 0;
      for (let da = -1; da <= 1; da++) for (let db = -1; db <= 1; db++) for (let dc = -1; dc <= 1; dc++) {
        const L = cells.get(key(ci + da, cj + db, ck + dc)); if (!L) continue;
        for (const k of L) {
          const dx = (U[k][0] - gx) * R, dy = (U[k][1] - gy) * R, dz = (U[k][2] - gz) * R, D2 = dx * dx + dy * dy + dz * dz;
          bump += amp[k] * Math.exp(-D2 / sig2);
          if (inside[k]) { const z = Math.sqrt(D2) - rho[k]; near.push(z); if (z < zmin) zmin = z; }
        }
      }
      let g = Infinity;
      if (near.length) { let sum = 0; for (const z of near) sum += Math.exp(-(z - zmin) / soft); g = zmin - soft * Math.log(sum); }
      const edDeep = R * (thIn - th), lin = g < 0 || edDeep > 0;
      if (!lin) continue;
      const ed = Math.max(-g, edDeep);
      const lens = Math.max(s * ct + Math.sqrt(Math.max(R2 * R2 - s * s * (1 - ct * ct), 0)) - R, 0);
      const t = Math.max(lens, pp.hMin) + bump;
      let top = t, bot = 0;
      if (pp.edge === "nose") {
        const rn = pp.nose * t;
        if (ed < rn) { const x = ed / rn, hw = rn * Math.sqrt(Math.max(0, 1 - (1 - x) * (1 - x))); top = rn + hw; bot = rn - hw; }
        // elongated nose: the upper surface rises over noseTopW nm (quarter ellipse); the lower half stays a half-circle
        if (pp.noseTopW > 0 && pp.nose >= 0.5 && ed < Math.max(pp.noseTopW, rn)) { const xw = Math.min(ed / pp.noseTopW, 1); top = rn + (t - rn) * Math.sqrt(Math.max(0, 1 - (1 - xw) * (1 - xw))); }
        // for nose fractions < 0.5 the round sits on a short vertical wall
        // nose fraction < 0.5: only the top corner is rounded (radius nose*t), vertical wall below, no undercut
        if (pp.nose < 0.5 && ed < rn) { top = t - rn + (top - rn); bot = 0; }
      } else if (pp.edge === "step") {
        const x = clamp(ed / pp.edgeW, 0, 1); top = t * Math.max(Math.sqrt(1 - (1 - x) * (1 - x)), 0.35);
      } else { // wedge
        const x = clamp(ed / pp.edgeW, 0, 1); top = t * (1 - (1 - x) * (1 - x));
      }
      if (top - bot < 0.3) continue;
      const k = a * NPH + b;
      H[k] = Math.min(65535, Math.round(top * 100)); ED[k] = Math.min(255, Math.round(Math.max(ed, 0.3) * 4));
      if (B) B[k] = Math.min(255, Math.round(bot * 10));
      if (top > hmax) hmax = top; rowMax = a;
    }
  }
  // tile maxima, dilated 3x3 (conservative step sizes for ray marching)
  const nI = NT / TT, nJ = NPH / TP, C = new Float32Array(nI * nJ), CM = new Float32Array(nI * nJ);
  for (let a = 0; a < NT; a++) for (let b = 0; b < NPH; b++) { const v = H[a * NPH + b] * 0.01, k = ((a / TT) | 0) * nJ + ((b / TP) | 0); if (v > C[k]) C[k] = v; }
  for (let i = 0; i < nI; i++) for (let j = 0; j < nJ; j++) { let m = 0; for (let di = -1; di <= 1; di++) { const ii = clamp(i + di, 0, nI - 1); for (let dj = -1; dj <= 1; dj++) { const v = C[ii * nJ + (j + dj + nJ) % nJ]; if (v > m) m = v; } } CM[i * nJ + j] = m; }
  // B is stored in 0.1 nm steps; convert to the kernel's 0.01 nm units
  let B16 = null; if (B) { B16 = new Uint16Array(NT * NPH); for (let k = 0; k < B.length; k++) B16[k] = B[k] * 10; }
  return { NT, NPH, TT, TP, thmax: thMax, thag: (rowMax + 1) * thMax / NT, hmax: hmax + 0.01, e: p.e, t1, t2, H, ED, CM, B: B16, nSeeds: nS, nIn: inside.reduce((a, b) => a + b, 0) };
}

// world spec for the kernel from particles + packed patches
function worldSpec(P, patches, oxide) {
  return { oxide_nm: oxide, particles: P.map((p, i) => ({ x: p.x, y: p.y, z: p.z, R: p.R, pat: p.pat, e: p.e, s: p.s, R2: p.R2, ct: p.ct, patch: patches[i] ? i : -1 })), patches };
}

// universal SE yield curve (Lin & Joy 2005): delta/delta_m = 1.28 (E/Em)^-0.67 (1 - exp(-1.614 (E/Em)^1.67))
function universalYield(dm, Em, E) { const x = E / Em; return dm * 1.28 * Math.pow(x, -0.67) * (1 - Math.exp(-1.614 * Math.pow(x, 1.67))); }
// Chung-Everhart: fraction of SEs that still escape over a surface barrier V (volts) for work function/affinity phi (eV)
function chargeFrac(V, phi) { return V <= 0 ? 1 : phi * phi * (3 * V + phi) / Math.pow(V + phi, 3); }
