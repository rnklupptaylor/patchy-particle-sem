// Build the single-file app: build/deploy/index.html (engine sources and default specimen inlined).
import { readFileSync, writeFileSync, mkdirSync, cpSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const root = join(dirname(fileURLToPath(import.meta.url)), "..");
const read = (f) => readFileSync(join(root, f), "utf8");
const engine = ["src/kernel.js", "src/specimen.js", "src/worker.js"].map(read).join("\n");
if (engine.includes("</script")) throw new Error("engine source must not contain </script");
const specimen = read("src/default_specimen.json");
const body = read("src/app.html").replace("/*ENGINE*/", () => engine).replace("/*DEFAULT*/", () => specimen);
const html = '<!doctype html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n'
  + '<style>body{margin:0}[hidden]{display:none!important}</style>\n'
  + body.replace('<div class="app">', '</head><body>\n<div class="app">') + "\n</body></html>\n";
const out = join(root, "build", "deploy");
mkdirSync(out, { recursive: true });
writeFileSync(join(out, "index.html"), html);
cpSync(join(root, "src", "fonts"), join(out, "fonts"), { recursive: true }); // self-hosted fonts: nothing is loaded from other sites
writeFileSync(join(out, "_headers"), "/*\n  X-Content-Type-Options: nosniff\n  Referrer-Policy: strict-origin-when-cross-origin\n");
console.log(`build/deploy/index.html ${Math.round(html.length / 1024)} KB`);
