// Records what tmmcore's JavaScript jet arithmetic computes for every operation on
// two jets with all four coefficients non-zero, into
// tests/data/jets.json. The Rust tests read that file, so they run
// without tmmcore.
//
//   node tools/reference/jets.mjs
//
// tmmcore is read from the folder above rust/, or from
// the folder in the TMMCORE_DIR environment variable. It is only read.

import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const REPO = resolve(HERE, '..', '..');
const TMMCORE = process.env.TMMCORE_DIR ?? resolve(REPO, '..');
const OUT = join(REPO, 'tests', 'data');

const jets = await import(pathToFileURL(join(TMMCORE, 'src', 'js', 'jet.js')).href);
const version = JSON.parse(readFileSync(join(TMMCORE, 'package.json'), 'utf8')).version;

// Two complex jets, the second one in the left half plane of its derivatives so a
// sign slip shows, and a real one for the calls that take real arguments.
const a = jets.jetFromDerivatives([1.3, 0.4], [0.7, -0.2], [0.1, 0.05], [-0.3, 0.2]);
const b = jets.jetFromDerivatives([2.1, -0.7], [-0.5, 0.3], [0.2, 0], [0.05, -0.1]);
const x = jets.jetFromDerivatives(0.9, 1.1, -0.4, 0.25);
// A jet with a large imaginary part, for the clamp and the hyperbolic functions.
const lossy = jets.jetFromDerivatives([0.3, 80], [2, 3], [0.5, -1], [0, 0.25]);

const results = {
    add: jets.jetAdd(a, b),
    subtract: jets.jetSubtract(a, b),
    scale: jets.jetScale(a, -2.5),
    multiply: jets.jetMultiply(a, b),
    reciprocal: jets.jetReciprocal(a),
    divide: jets.jetDivide(a, b),
    sqrt: jets.jetSqrt(a),
    sqrt_b: jets.jetSqrt(b),
    exp: jets.jetExp(a),
    log: jets.jetLog(a),
    power: jets.jetPower(a, 2.5),
    power_negative: jets.jetPower(b, -0.75),
    sin: jets.jetSin(a),
    cos: jets.jetCos(a),
    sin_lossy: jets.jetSin(lossy),
    cos_lossy: jets.jetCos(lossy),
    compose: jets.jetCompose(Math.exp(0.7) ** 3, [3 * Math.exp(0.7) ** 2, 6 * Math.exp(0.7), 6],
        jets.jetExp(jets.jetFromDerivatives(0.7, 1))),
    wavelength_of_omega: jets.wavelengthOmegaJet(632.8, 2.9766),
    with_imaginary_part: jets.jetWithImaginaryPart(x, jets.jetFromDerivatives(0.25, -1, 0.5, 6)),
    real_part: jets.jetRealPart(a),
    clamp_imaginary: jets.jetClampImaginary(lossy, 50),
    clamp_real_minimum_bites: jets.jetClampRealMinimum(x, 2),
    clamp_real_minimum_kept: jets.jetClampRealMinimum(x, 0.5),
};

const flat = jet => jet.map(([re, im]) => [re, im]);
for (const [name, jet] of Object.entries(results)) {
    if (!jet.every(c => c.every(Number.isFinite))) throw new Error(`${name} is not finite`);
}

const source = `tmmcore ${version}, tools/reference/jets.mjs`;
mkdirSync(OUT, { recursive: true });
writeFileSync(join(OUT, 'jets.json'), JSON.stringify({
    source,
    inputs: { a: flat(a), b: flat(b), x: flat(x), lossy: flat(lossy) },
    results: Object.fromEntries(Object.entries(results).map(([name, jet]) => [name, flat(jet)])),
}));
console.log(`${source}: ${Object.keys(results).length} results`);
