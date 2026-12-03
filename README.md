# Patchy Particle SEM

A browser app that simulates scanning electron microscope (SEM) images of silica cores carrying polycrystalline metal patches, lying on a silicon wafer with a native oxide. It runs a 3D Monte Carlo electron simulation on every CPU core of your computer (Web Workers). Nothing is installed and nothing is uploaded.

**Live:** https://patchy-particle-sem.ipt-apps.workers.dev  
**Preview of the next version:** https://dev-patchy-particle-sem.ipt-apps.workers.dev

## Using the app

1. **Settings** (left). Hover over any setting to see what it does and its default value. *Restore defaults* goes back to the default specimen and settings.
   - *Core particles*: number, diameter and spread.
   - *Patch geometry*: fraction of cores with a patch, patch size (as a fraction of the core surface or as a diameter), size spread and centre thickness. Neither depends on the core size.
   - *Patch surface*: grains, rim lobes and edge profile. It has four presets: ideal smooth, low, medium and high roughness.
   - *Particle arrangement*: a drying-like 2D aggregation. It has four presets: non-touching, small close-packed clusters, large close-packed clusters and a single close-packed monolayer.
   - *Materials*, *Beam and scan*, *Dose and display*, *SE yields* and *Charging*.
2. **01 Specimen model (top view)** is a quick top view of the 3D model: one vertical ray per pixel, with the grey level set by the material and the surface slope. It is not an SEM image.
   - Edit the scan area: drag to draw a new one, drag inside it to move it, or drag a corner to resize it. *Fit scan area to specimen* encloses every core.
   - Edit one core: click it and a panel opens next to it.
     - *Move* it by dragging it to a free place.
     - Change its *diameter*. The patch keeps its coverage fraction.
     - Change its *coverage*.
     - *Rotate* it in 3D by dragging on the image. It is placed when you release.

     Overlapped neighbours are pushed aside.
   - *Dilate by* widens every gap between cores by the given distance. *Repack* returns them to their close-packed places from before any dilation, also after saving and loading.
3. **02 Patch cross section and plan view** shows the patch edge on a demo core and updates as you type.
4. **Simulate image** (Ctrl+Enter) asks for the pixel size, trajectories per pixel, collection rays and Monte Carlo seed. It shows the image size and an estimated run time. **03 Simulated image** shows the result. Dose, display, SE yields and charging apply instantly, with no new run.
5. **04 Export**:
   - PNG, plain or with a scale bar and caption.
   - 8-bit TIFF with the scale stored for ImageJ / Fiji.
   - 32-bit TIFFs of the yield and counts.
   - Ground-truth maps.
   - Raw Monte Carlo components.
   - Specimen and settings files.

   Every image export also saves a numbered image of the cores and a CSV with each core's measured patch:
   - coverage and contact coverage
   - rim length and rim roughness
   - volume and mass
   - thickness at the centre, mean and maximum, and near the rim

Every saved image carries a white *Simulated image* label, burned in on bare substrate, and *Image simulated by Patchy Particle SEM* in its file header (PNG text chunks, TIFF DocumentName and Software tags), so that simulated and real images cannot be mixed up.

File names are short and unique: `PPS_<run date-time>_<kV>_<nm per px>_<content>.<ext>`, for example `PPS_261202-230512_10kV_3.9nm_SE_8bit.tif`.

The physics, the rules applied at each Monte Carlo step and the references are under *About the model* in the menu.

## Development

```
npm test          # default specimen, patch measurements, build
npm run build     # -> build/deploy/index.html (one self-contained page)
```

- `src/kernel.js`: the Monte Carlo kernel.
- `src/specimen.js`: the specimen and patch builder.
- `src/worker.js`: the Web Worker.
- `src/app.html`: the interface.
- `src/default_specimen.json`: the default specimen, made by `tools/make_default.cjs` from the default settings.

Two tools check the presets:

- `node tools/arr.cjs '{"attrRange":50,...}'` prints cluster statistics for an arrangement.
- `node tools/patch.cjs '{"bumpA":2,...}'` prints the rim length ratio, surface roughness and coverage of a patch.

Hosting: Cloudflare Workers static assets (`wrangler.jsonc`). Pushes to `main` publish the live site, and pushes to `dev` publish the preview.

## Credits and licence

Patchy Particle SEM version 1.0, December 2026. Created by Claude Opus 5.5 in conversation with Prof. Robin Klupp Taylor (FAU Erlangen-Nürnberg). MIT licence, see `LICENSE`.
