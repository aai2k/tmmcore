// Records what the JavaScript TFStudio's computeEFieldProfile (thinFilmMath.js) gives
// for a set of stacks, into tests/data/field.json. The Rust tests read
// that file, so they run without the JavaScript app.
//
//   node tools/reference/field.mjs
//
// The JavaScript app is read from ../TFStudio Open-source GH/TFStudio next to the
// tmmcore repository, or from the folder in the TFSTUDIO_JS_DIR environment variable. It is
// only read.
//
// The stacks are those of tmmcore's equivalence tests (an antireflection coating, a
// silver stack, 21 quarter-wave layers and an opaque silver layer), then the cases
// that reach the opaque-layer bound (aluminium past the imaginary-phase limit, an
// evanescent air gap), an absorbing incident medium, layers of no thickness, and a
// bare substrate. Each is sampled at 8 points a layer, and one at the 60 the window
// takes. A value that is NaN in JavaScript is written as null.

import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

process.removeAllListeners('warning');

const HERE = dirname(fileURLToPath(import.meta.url));
const REPO = resolve(HERE, '..', '..');
const JS_DIR = process.env.TFSTUDIO_JS_DIR ?? resolve(REPO, '..', '..', 'TFStudio Open-source GH', 'TFStudio');
const OUT = join(REPO, 'tests', 'data');

const load = file => import(pathToFileURL(join(JS_DIR, file)).href);
const jsVersion = JSON.parse(readFileSync(join(JS_DIR, 'package.json'), 'utf8')).version;

// The renderer modules read browser globals this helper installs.
await load('tests/_designCorpusApp.mjs');
const { initWasmForTest } = await load('tests/_wasmInit.mjs');
const { computeEFieldProfile } = await load('src/utils/physics/thinFilmMath.js');
if (!await initWasmForTest()) throw new Error('the WASM kernel did not load');

const num = value => (Number.isFinite(value) ? value : null);
const nums = values => Array.from(values, num);
const pair = ([re, im]) => [re, im];

const AIR = [1, 0], GLASS = [1.52, 0];
const H = [2.35, 0.0005], L = [1.46, 0], AG = [0.15, 3.2];
const STACKS = {
    'AR 4-layer': [[H, 110], [L, 95], [H, 60], [L, 130]],
    'Ag 7-layer': [[H, 88], [AG, 22], [L, 140], [H, 70], [AG, 15], [L, 210], [H, 55]],
    'QW 21-layer': Array.from({ length: 21 }, (_, i) => (i % 2 ? [L, 94.2] : [H, 58.5])),
    'opaque Ag': [[L, 120], [AG, 400], [H, 80]],
};
const layersOf = rows => rows.map(([n, d]) => ({ n, d }));

const cases = [];
function add(name, lambda, theta, pol, n0, ns, layers, points = 8) {
    const profile = computeEFieldProfile(lambda, theta, pol, n0, ns, layers, points);
    cases.push({
        name,
        wavelength_nm: lambda,
        angle_deg: theta,
        polarization: pol,
        incident: pair(n0),
        substrate: pair(ns),
        layers: layers.map(l => ({ index: pair(l.n), thickness_nm: num(l.d) })),
        points_per_layer: points,
        z_nm: nums(profile.z),
        e2: nums(profile.e2),
        e2_tangential: nums(profile.e2Tangential),
        e2_normal: nums(profile.e2Normal),
        layer_bounds_nm: nums(profile.layerBounds),
        layer_count: profile.nLayers,
    });
}

for (const [name, rows] of Object.entries(STACKS)) {
    for (const lambda of [550, 1064]) for (const theta of [0, 45, 60]) for (const pol of ['s', 'p']) {
        add(`${name} ${lambda} nm ${theta} deg ${pol}`, lambda, theta, pol, AIR, GLASS, layersOf(rows));
    }
}

// The window's own sampling.
add('AR 4-layer 550 nm 0 deg s, 60 points', 550, 0, 's', AIR, GLASS, layersOf(STACKS['AR 4-layer']), 60);
add('AR 4-layer 600 nm 45 deg p, 60 points', 600, 45, 'p', AIR, GLASS, layersOf(STACKS['AR 4-layer']), 60);

// Layers past the opaque-layer bound.
{
    const SIO2 = [1.46, 0], MGF2 = [1.38, 0], TIO2 = [2.35, 0.0005], AL = [0.96, 6.69];
    for (const theta of [0, 30, 60]) for (const pol of ['s', 'p']) {
        add(`SiO2 90 nm over Al 1000 nm ${theta} deg ${pol}`, 550, theta, pol, AIR, GLASS, layersOf([[SIO2, 90], [AL, 1000]]));
    }
    for (const theta of [0, 45]) for (const pol of ['s', 'p']) {
        add(`Al 2500 nm ${theta} deg ${pol}`, 550, theta, pol, AIR, GLASS, layersOf([[AL, 2500]]));
    }
    const gap = layersOf([[TIO2, 80], [AIR, 10000], [MGF2, 100]]);
    for (const lambda of [450, 550]) for (const theta of [45, 80]) for (const pol of ['s', 'p']) {
        add(`air gap 10 um in glass ${lambda} nm ${theta} deg ${pol}`, lambda, theta, pol, GLASS, GLASS, gap);
    }
}

// An absorbing incident medium at oblique incidence.
{
    const Hn = [2.3, 0], Ln = [1.46, 0];
    const rows = [[[2.3, 0.0005], 110], [Ln, 95], [[0.15, 3.2], 18], [Ln, 130], [Hn, 60]];
    for (const k0 of [1e-4, 1e-2]) for (const theta of [0, 30, 60]) for (const pol of ['s', 'p']) {
        add(`incident k ${k0}, silver in the stack ${theta} deg ${pol}`, 550, theta, pol, [1.5, k0], GLASS, layersOf(rows));
    }
}

// Layers of no thickness are left out, and so is a negative or NaN one.
for (const bad of [0, -25, NaN]) for (const pol of ['s', 'p']) {
    add(`thickness ${bad} in the middle, ${pol}`, 550, 40, pol, AIR, GLASS,
        [{ n: H, d: 110 }, { n: L, d: bad }, { n: H, d: 88 }]);
}

// A bare substrate has one sample, on its surface.
for (const theta of [0, 50]) for (const pol of ['s', 'p']) add(`bare substrate ${theta} deg ${pol}`, 550, theta, pol, AIR, GLASS, []);

mkdirSync(OUT, { recursive: true });
const source = `Written by tools/reference/field.mjs from TFStudio ${jsVersion} (computeEFieldProfile in thinFilmMath.js).`;
writeFileSync(join(OUT, 'field.json'), JSON.stringify({ source, cases }));
console.log(`${cases.length} profiles, ${cases.reduce((sum, c) => sum + c.z_nm.length, 0)} samples`);
