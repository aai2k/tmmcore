// Records the admittance at every interface that the JavaScript TFStudio's
// tmmWithAdmittances (thinFilmMath.js) computes on each stack of field.json, into
// tests/data/admittance.json. The Rust tests read that file, so they run without
// the JavaScript app.
//
//   node tools/reference/admittance.mjs
//
// The JavaScript app is read from ../TFStudio Open-source GH/TFStudio next to the
// tmmcore repository, or from the folder in the TFSTUDIO_JS_DIR environment variable.
// It is only read. Run field.mjs first.
//
// A value that is NaN or infinite in JavaScript is written as null.

import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, relative, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

process.removeAllListeners('warning');

const HERE = dirname(fileURLToPath(import.meta.url));
const REPO = resolve(HERE, '..', '..');
const JS_DIR = process.env.TFSTUDIO_JS_DIR ?? resolve(REPO, '..', '..', 'TFStudio Open-source GH', 'TFStudio');
const TMM_DIR = join(REPO, 'tests', 'data');

const load = file => import(pathToFileURL(join(JS_DIR, file)).href);
const jsVersion = JSON.parse(readFileSync(join(JS_DIR, 'package.json'), 'utf8')).version;

const { initWasmForTest } = await load('tests/_wasmInit.mjs');
const { tmmWithAdmittances } = await load('src/utils/physics/thinFilmMath.js');

if (!await initWasmForTest()) throw new Error('the WASM kernel did not load');

const num = value => (Number.isFinite(value) ? value : null);
const pair = ([re, im]) => [num(re), num(im)];
const source = `Written by tools/reference/admittance.mjs from TFStudio ${jsVersion}.`;

function write(path, value) {
    mkdirSync(dirname(path), { recursive: true });
    const text = JSON.stringify(value) + '\n';
    writeFileSync(path, text, 'utf8');
    console.log(`  ${relative(REPO, path)}  ${(text.length / 1024).toFixed(0)} KB`);
}

const field = JSON.parse(readFileSync(join(TMM_DIR, 'field.json'), 'utf8'));
const kernelCases = field.cases.map(c => {
    const layers = c.layers.map(l => ({ n: l.index, d: l.thickness_nm ?? NaN }));
    const r = tmmWithAdmittances(c.wavelength_nm, c.angle_deg, c.polarization, c.incident, c.substrate, layers);
    return {
        name: c.name, wavelength_nm: c.wavelength_nm, angle_deg: c.angle_deg, polarization: c.polarization,
        incident: c.incident, substrate: c.substrate, layers: c.layers,
        eta0: pair(r.eta0), eta_s: pair(r.etaS), y: r.Y.map(pair),
    };
});
console.log(`  ${kernelCases.length} stacks`);
write(join(TMM_DIR, 'admittance.json'), {
    source: `${source} tmmWithAdmittances on the stacks of field.json.`,
    cases: kernelCases,
});
