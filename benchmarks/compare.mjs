/**
 * Accuracy against an independent implementation. Needs nothing but Node.
 *
 * Feeds tmmcore the same inputs that were fed to Steven Byrnes' `tmm` package
 * (a different author, a different language) and reports the disagreement.
 *
 * The coherent inputs in cases.json include the wavelength grid, per-layer
 * complex indices and thicknesses. No dispersion evaluation, no material lookup,
 * no unit conversion happens on either side, so the only thing that differs
 * between the two implementations is the transfer-matrix mathematics itself.
 * The cases run at normal incidence and at 30° and 60°, where s and p part.
 *
 * R and T are compared from rta(), and the complex reflection coefficients from
 * phase(), which reports r as |r|² and its phase. r_s agrees as it stands. r_p
 * is compared with its sign reversed: Byrnes follows the Fresnel convention,
 * r_p = −r_s at normal incidence, and tmmcore the tilted admittances n/cosθ,
 * r_p = r_s there (Macleod 5th ed., §9.7.1, Eq. 9.36).
 *
 * The coherent outputs are in reference_byrnes.json. Stacks with incoherent
 * layers and their inc_tmm results share rust/tests/data/incoherent.json
 * with the Rust and Python tests. Only R and T apply to these stacks.
 * See benchmarks/README.md to regenerate both files.
 *
 *   node benchmarks/compare.mjs
 */

import { readFileSync, existsSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { rta, phase } from '../src/js/index.js';
import { instantiateTmmWasm } from '../src/wasm/index.js';

const HERE = dirname(fileURLToPath(import.meta.url));
const read = f => JSON.parse(readFileSync(join(HERE, f), 'utf8'));

const cases = read('cases.json');
const ref = read('reference_byrnes.json');
const incoherent = read('../rust/tests/data/incoherent.json');

const WASM_PATH = join(HERE, '..', 'src', 'wasm', 'tmm_kernel.wasm');
const kernel = existsSync(WASM_PATH)
    ? await instantiateTmmWasm(readFileSync(WASM_PATH))
    : null;

console.log(`Reference: ${ref.source.package} ${ref.source.version}, ${ref.source.author}`);
console.log(`           ${ref.source.url}`);
console.log(`Convention: ${ref.source.convention}\n`);

// r from the phase kernel's |r|² and phase, where phaseRad = −arg r.
const coefficient = side => {
    const magnitude = Math.sqrt(side.magnitudeSquared);
    return [magnitude * Math.cos(side.phaseRad), -magnitude * Math.sin(side.phaseRad)];
};
const distance = ([a, b], [c, d]) => Math.hypot(a - c, b - d);

// An index as the stack takes it, from the [re, im] pair cases.json stores.
const nk = ([n, k]) => ({ n, k });

const rows = [];
let worstAll = 0;
let worstR = 0;

for (const c of cases.cases) {
    const r = ref.cases[c.name];
    if (!r) continue;

    const N = c.nLayers;
    let worstJS = 0, worstWA = 0, worstCoefficient = 0;

    for (let i = 0; i < c.lambdas.length; i++) {
        const lam = c.lambdas[i];
        // layerNK is [layer][lambda] = [re, im]
        const stack = {
            incident: nk(c.n0[i]),
            substrate: nk(c.ns[i]),
            layers: Array.from({ length: N }, (_, k) => ({ ...nk(c.layerNK[k][i]), d: c.thick[k] })),
        };

        for (const [pol, Rref, Tref, rref, sign] of [
            ['s', r.Rs[i], r.Ts[i], r.rs[i], 1],
            ['p', r.Rp[i], r.Tp[i], r.rp[i], -1],
        ]) {
            const options = { angle: c.theta_deg, pol };
            const expected = [sign * rref[0], sign * rref[1]];

            const js = rta(stack, lam, options);
            worstJS = Math.max(worstJS, Math.abs(js.R - Rref), Math.abs(js.T - Tref));
            worstCoefficient = Math.max(worstCoefficient,
                distance(coefficient(phase(stack, lam, options).r), expected));

            if (kernel) {
                const wa = kernel.rta(stack, lam, options);
                worstWA = Math.max(worstWA, Math.abs(wa.R - Rref), Math.abs(wa.T - Tref));
                worstCoefficient = Math.max(worstCoefficient,
                    distance(coefficient(kernel.phase(stack, lam, options).r), expected));
            }
        }
    }

    worstAll = Math.max(worstAll, worstJS, worstWA);
    worstR = Math.max(worstR, worstCoefficient);
    rows.push({
        name: c.name, N, nLam: c.lambdas.length, theta: c.theta_deg,
        js: worstJS, wasm: worstWA, r: worstCoefficient,
    });
}

const pad = (s, n) => String(s).padEnd(n);
const lpad = (s, n) => String(s).padStart(n);
const e = v => v.toExponential(1);

console.log(`${pad('case', 18)}${lpad('angle', 6)}${lpad('layers', 7)}${lpad('points', 8)}`
    + `${lpad('max |Δ| JS', 13)}${lpad('max |Δ| WASM', 14)}${lpad('max |Δr|', 10)}`);
console.log('-'.repeat(76));
for (const r of rows) {
    console.log(pad(r.name, 18) + lpad(`${r.theta}°`, 6) + lpad(r.N, 7) + lpad(r.nLam, 8) +
                lpad(e(r.js), 13) + lpad(kernel ? e(r.wasm) : 'not built', 14) + lpad(e(r.r), 10));
}

const total = rows.reduce((a, r) => a + r.nLam * 4, 0);
console.log(`\n${total} values of R and T compared across ${rows.length} cases, both polarizations,`);
console.log(`and the complex r at each of their ${total / 2} pairs of wavelength and polarization.`);
console.log(`Worst coherent disagreement with Byrnes: ${e(worstAll)} in R and T, `
    + `${e(worstR)} in r`);

// Double precision carries ~16 significant digits; accumulated round-off over a
// 40-layer matrix product lands near 1e-14. Anything above this is a real
// difference in the mathematics, not arithmetic noise.
const LIMIT = 1e-12;

function compareIncoherent(label, api) {
    let worst = 0;
    for (const { name, stack, wavelength, angle, pol, R, T } of incoherent) {
        const actual = api.rta(stack, wavelength, { angle, pol });
        const error = Math.max(Math.abs(actual.R - R), Math.abs(actual.T - T));
        if (!Number.isFinite(error) || error > LIMIT) {
            console.error(`${label} ${name}: expected R=${R}, T=${T}, got R=${actual.R}, T=${actual.T}`);
        }
        worst = Math.max(worst, error);
    }
    console.log(`${label} max |Δ| in R and T: ${e(worst)}`);
    return worst;
}

console.log(`\nIncoherent layers: ${incoherent.length} polarized cases against Byrnes' inc_tmm`);
const worstJS = compareIncoherent('JS', { rta });
const worstWasm = kernel ? compareIncoherent('WASM', kernel) : 0;
if (!kernel) console.log('\nNote: tmm_kernel.wasm not built; JavaScript path only.');
const pass = Math.max(worstAll, worstR, worstJS, worstWasm) <= LIMIT;
console.log(pass
    ? '\nPASS : agreement is at the level of float64 accumulation noise.'
    : `\nFAIL : disagreement exceeds ${LIMIT}.`);
process.exit(pass ? 0 : 1);
