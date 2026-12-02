// node --test tests/*.test.mjs
import { test } from "node:test";
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { readFileSync, mkdtempSync } from "node:fs";
import { tmpdir } from "node:os";
import { join, dirname } from "node:path";
import { fileURLToPath } from "node:url";

const root = join(dirname(fileURLToPath(import.meta.url)), "..");

test("embedded default specimen is the one the default settings generate", () => {
  const out = join(mkdtempSync(join(tmpdir(), "pps-")), "default.json");
  execFileSync("node", [join(root, "tools/make_default.cjs"), out]);
  const a = JSON.parse(readFileSync(out, "utf8")), b = JSON.parse(readFileSync(join(root, "src/default_specimen.json"), "utf8"));
  assert.equal(a.particles.length, b.particles.length);
  a.particles.forEach((p, i) => { assert.ok(Math.abs(p.x - b.particles[i].x) < 1e-6 && Math.abs(p.y - b.particles[i].y) < 1e-6, `core ${i + 1} moved`); });
});

test("patch measurements: smooth patch has a circular rim and the set coverage", () => {
  const r = JSON.parse(execFileSync("node", [join(root, "tools/patch.cjs"), '{"bumpA":0,"bumpSd":0,"lobeR":0,"lobeSd":0,"inner":0,"soft":0.5}']).toString());
  for (const s of r) { assert.ok(Math.abs(s.rim - 1) < 0.01, "rim " + s.rim); assert.ok(Math.abs(s.cov - 0.25) < 0.005, "coverage " + s.cov); assert.equal(s.rms, 0); }
});

test("build produces one self-contained page", () => {
  execFileSync("node", [join(root, "tools/build.mjs")]);
  const html = readFileSync(join(root, "build/deploy/index.html"), "utf8");
  assert.ok(html.startsWith("<!doctype html>"));
  assert.ok(!html.includes("/*ENGINE*/") && !html.includes("/*DEFAULT*/"));
  assert.ok(html.includes("Patchy Particle SEM version"));
});
