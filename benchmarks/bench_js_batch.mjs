/**
 * Batch workload for tmmcore: NBATCH stacks of each 71-point case, each over
 * the full wavelength grid, s and p together. Writes results_js_batch.json for
 * summarize.mjs.
 *
 * Every tmmcore call takes one stack, so a batch is NBATCH rtaSpectrum calls,
 * on the JavaScript module and on a WebAssembly instance. Of the Python
 * libraries in bench_fast.py, only tmm_fast takes all the stacks in one call;
 * the driver there loops over the stacks for Byrnes' tmm and for tmm_faster.
 * What the caller pays is the total time for the same work.
 *
 * bench_c.py writes the shared 128 sets of thicknesses per stack.
 *
 * Run: node bench_js_batch.mjs after bench_c.py
 */

import { readFileSync, writeFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { rtaSpectrum } from '../src/js/index.js';
import { instantiateTmmWasm } from '../src/wasm/index.js';

const HERE = dirname(fileURLToPath(import.meta.url));
const { version } = JSON.parse(readFileSync(join(HERE, '..', 'package.json'), 'utf8'));

const wasm = await instantiateTmmWasm(readFileSync(join(HERE, '..', 'src', 'wasm', 'tmm_kernel_simd.wasm')));
const { cases } = JSON.parse(readFileSync(join(HERE, 'cases.json'), 'utf8'));

const NBATCH = 128;

const batches = JSON.parse(readFileSync(join(HERE, 'build', 'batches.json'), 'utf8'));

// A case as the stack rtaSpectrum takes, each n and k one value per
// wavelength, with the thicknesses given.
const medium = pairs => ({ n: pairs.map(p => p[0]), k: pairs.map(p => p[1]) });

function stackOf(c, thick) {
    return {
        incident: medium(c.n0),
        substrate: medium(c.ns),
        layers: c.layerNK.map((row, k) => ({ ...medium(row), d: thick[k] })),
    };
}

// The NBATCH stacks of a case, built before any timing.
function makeBatch(c) {
    const rows = batches[c.name];
    if (rows.length !== NBATCH || rows.some(row => row.length !== c.nLayers)) {
        throw new Error(`Invalid batch for ${c.name}, rerun bench_c.py`);
    }
    return rows.map(thick => stackOf(c, thick));
}

function timeIt(fn, minReps = 2, minSeconds = 0.5) {
    fn(); // warm up outside the timed interval
    let best = Infinity, reps = 0;
    const t0 = Number(process.hrtime.bigint());
    while (reps < minReps || (Number(process.hrtime.bigint()) - t0) / 1e9 < minSeconds) {
        const a = process.hrtime.bigint();
        fn();
        const dt = Number(process.hrtime.bigint() - a) / 1e9;
        if (dt < best) best = dt;
        reps++;
    }
    return best;
}

console.log(`\n=== BATCH of ${NBATCH} stacks, full grid, both pols (single-threaded) ===`);
console.log('case            N  nLam       js ms     wasm ms   wasm per-stack ms');
console.log('-'.repeat(70));

const out = [];
for (const c of cases) {
    if (!c.name.endsWith('g71')) continue;
    const batch = makeBatch(c);
    const options = { angle: c.theta_deg };

    const tj = timeIt(() => {
        for (const stack of batch) rtaSpectrum(stack, c.lambdas, options);
    });

    const tw = timeIt(() => {
        for (const stack of batch) wasm.rtaSpectrum(stack, c.lambdas, options);
    });

    console.log(`${c.name.padEnd(14)} ${String(c.nLayers).padStart(2)} `
        + `${String(c.lambdas.length).padStart(5)} ${(tj * 1e3).toFixed(1).padStart(11)} `
        + `${(tw * 1e3).toFixed(1).padStart(11)} ${(tw / NBATCH * 1e3).toFixed(3).padStart(19)}`);
    out.push({ name: c.name, nLayers: c.nLayers, nLam: c.lambdas.length,
               nbatch: NBATCH, js_s: tj, wasm_s: tw });
}

writeFileSync(join(HERE, 'results_js_batch.json'),
    JSON.stringify({ versions: { node: process.version, tmmcore: version }, wasm: 'SIMD128', nbatch: NBATCH,
                     results: out }, null, 1));
console.log('\nwrote results_js_batch.json');
