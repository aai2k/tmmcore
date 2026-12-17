/**
 * An absorbing incident medium at oblique incidence.
 *
 * Every wave in the stack shares the real transverse invariant n0 sinθ0, with
 * n0 the real part of the incident index. With that, the only way R + T
 * departs from 1 over lossless layers is the interference of the incident and
 * reflected waves inside the absorbing medium, which the transmittance
 * definition of Macleod's Eq. 2.83 carries:
 *
 *     1 − R − T = −2 (Im η0 / Re η0) Im(r)      (in this module's sign convention)
 *
 * exact at every angle and polarization, and second order in k0 for a bare
 * interface, where Im(r) is itself of order k0. Carrying the complex index
 * into the invariant instead makes the incident wave's amplitude vary along
 * the interface, energy flows sideways inside lossless layers, and R + T
 * exceeds 1 by a further term linear in k0 that grows with the angle and with
 * the stack's resonance.
 *
 *  1. The identity holds to round-off for lossless stacks at 0, 30 and 60
 *     degrees, both polarizations, incident k from 1e-6 to 1e-2, and the
 *     complex invariant would have broken it.
 *  2. A bare interface between an absorbing medium and its conjugate at
 *     normal incidence gives T = 1 + k0²/n0² and R = k0²/n0² (Eq. 2.84).
 *  3. A transparent incident medium, and normal incidence, are unchanged bit
 *     for bit.
 *  4. A is the absorptance of the layers, the net irradiance they keep: zero
 *     for lossless layers, and equal to the balance of Re(B C*) at the front
 *     and Re(ηs) at the back for absorbing ones. R + T + A then differs from 1
 *     by the interference term above.
 *  5. The WebAssembly kernel agrees with the JavaScript for an absorbing
 *     incident medium: R/T/A, the thickness Jacobian, the needle scan, the
 *     phase quantities and their thickness Jacobian, with and without a
 *     dispersive incident sine. Skipped when the kernel has not been built.
 *
 *   node tests/absorbing_incident.mjs
 */
import assert from 'node:assert/strict';
import { readFileSync, existsSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import {
    rta, jacobian, needleScan, phase, phaseJacobian, instantiateTmmWasm,
    cadd, csub, cmul, cdiv, csqrt, cabs2, matmul, layerMatrix, rescaleMatrix, snellCosTheta,
    incidentCosTheta, jetConstant, jetDivide, jetScale,
} from '../src/js/index.js';
import { mediumOf, stackOf } from './pair_stack.mjs';

const HERE = dirname(fileURLToPath(import.meta.url));

const near = (actual, expected, tolerance, message) => assert.ok(
    Math.abs(actual - expected) <= tolerance,
    `${message}: got ${actual}, expected ${expected}, tolerance ${tolerance}`);

// The kernel's own coefficients, from its exported primitives, so r, η0 and
// [B, C] are available; `cosineOf` chooses the incident-side geometry.
function coefficients(lam, { angle: thetaDeg, pol }, { n0, ns, layers }, cosineOf) {
    const rad = thetaDeg * Math.PI / 180;
    const sin0 = [Math.sin(rad), 0];
    const cos0 = [Math.cos(rad), 0];
    const eta = (n, cos) => (pol === 's' ? cmul(n, cos) : cdiv(n, cos));
    const eta0 = eta(n0, cosineOf.incident(n0, sin0, cos0));
    const etaS = eta(ns, cosineOf.medium(n0, sin0, ns, cos0));
    let M = [[[1, 0], [0, 0]], [[0, 0], [1, 0]]];
    let logScale = 0;
    for (const { n, d } of layers) {
        M = matmul(M, layerMatrix(n, d, lam, cosineOf.medium(n0, sin0, n, cos0), pol));
        logScale += rescaleMatrix(M);
    }
    const B = cadd(M[0][0], cmul(M[0][1], etaS));
    const C = cadd(M[1][0], cmul(M[1][1], etaS));
    const den = cadd(cmul(eta0, B), C);
    const r = cdiv(csub(cmul(eta0, B), C), den);
    const t = cdiv(cmul([2, 0], eta0), den);
    return {
        r, eta0, etaS, B, C, R: cabs2(r),
        T: etaS[0] / eta0[0] * cabs2(t) * Math.exp(-2 * logScale),
    };
}
const plainCosine = sin0 => csqrt(csub([1, 0], cmul(sin0, sin0)));
// The kernel's geometry: real invariant everywhere.
const realInvariant = { incident: incidentCosTheta, medium: snellCosTheta };
// The former geometry: the complex index carried into the invariant.
const complexInvariant = {
    incident: (n0, sin0) => plainCosine(sin0),
    medium: (n0, sin0, nj) => {
        const s = cdiv(cmul(n0, sin0), nj);
        return csqrt(csub([1, 0], cmul(s, s)));
    },
};

const H = [2.3, 0], L = [1.46, 0], GLASS = [1.52, 0];
const STACKS = {
    'AR 4-layer': [[H, 110], [L, 95], [H, 60], [L, 130]],
    'QW 21-layer': Array.from({ length: 21 }, (_, i) => (i % 2 ? [L, 94.2] : [H, 58.5])),
};
const mk = rows => rows.map(([n, d]) => ({ n, d }));
const INCIDENCES = [0, 30, 60].flatMap(angle => ['s', 'p'].map(pol => ({ angle, pol })));

// ── 1. The energy identity ───────────────────────────────────────────────────

let worstGap = 0;
let formerWorst = 0;
for (const [name, rows] of Object.entries(STACKS)) {
    const layers = mk(rows);
    for (const k0 of [1e-6, 1e-4, 1e-2]) {
        const n0 = [1.5, k0];
        const stack = stackOf(n0, GLASS, layers);
        const media = { n0, ns: GLASS, layers };
        for (const options of INCIDENCES) {
            const at = `${name} k0=${k0} ${options.angle}° ${options.pol}`;
            const { r, eta0, R, T } = coefficients(550, options, media, realInvariant);
            const kernel = rta(stack, 550, options);
            near(kernel.R, R, 1e-15, `${at}: kernel R against the primitives`);
            near(kernel.T, T, 1e-15, `${at}: kernel T against the primitives`);
            const interference = -2 * (eta0[1] / eta0[0]) * r[1];
            const gap = Math.abs(1 - R - T - interference);
            worstGap = Math.max(worstGap, gap);
            assert.ok(gap <= 1e-14,
                `${at}: 1 − R − T = ${1 - R - T}, interference term ${interference}, gap ${gap}`);
            if (options.angle > 0) {
                const former = coefficients(550, options, media, complexInvariant);
                const formerTerm = -2 * (former.eta0[1] / former.eta0[0]) * former.r[1];
                formerWorst = Math.max(formerWorst, Math.abs(1 - former.R - former.T - formerTerm) / k0);
            }
        }
    }
}
assert.ok(formerWorst > 0.1, `the complex invariant breaks the identity by a term linear in k0 (${formerWorst} per unit k0)`);

// ── 2. The bare interface of Eq. 2.82 ───────────────────────────────────────

for (const [n, k] of [[1.5, 0.01], [1.5, 0.1], [2, 0.3]]) {
    const { R, T } = rta(stackOf([n, k], [n, -k], []), 550, { angle: 0, pol: 's' });
    near(T, 1 + (k / n) ** 2, 1e-15, `T into the conjugate admittance, n0 = ${n} + ${k}i`);
    near(R, (k / n) ** 2, 1e-15, `R from the conjugate admittance, n0 = ${n} + ${k}i`);
}

// ── 3. Nothing moves for a transparent incident medium or at normal incidence

{
    const sin0 = [Math.sin(Math.PI / 4), 0];
    assert.deepEqual(incidentCosTheta([1.5, 0], sin0), plainCosine(sin0),
        'a transparent incident medium keeps the plain cosine');
    assert.deepEqual(snellCosTheta([1.5, 0], sin0, [2.3, 0.001]),
        complexInvariant.medium([1.5, 0], sin0, [2.3, 0.001]),
        'and the layers keep the former arithmetic exactly');
    assert.deepEqual(incidentCosTheta([1.5, 0.02], [0, 0]), [1, 0],
        'an absorbing incident medium at normal incidence has cosθ0 = 1 exactly');
    const layers = mk(STACKS['AR 4-layer']);
    const n0 = [1.5, 0.02];
    const options = { angle: 0, pol: 'p' };
    const a = rta(stackOf(n0, GLASS, layers), 550, options);
    const b = coefficients(550, options, { n0, ns: GLASS, layers }, complexInvariant);
    assert.equal(a.R, b.R, 'normal incidence into an absorbing medium is unchanged');
}

// ── 4. A is the absorptance of the layers ───────────────────────────────────
// The net irradiance entering the front surface is ½Re(B C*) and the one
// leaving into the substrate ½Re(ηs), per unit tangential field at the
// substrate (Macleod Eq. 2.120); the incident irradiance is ½Re(η0)|E⁺|² with
// E⁺ = (η0 B + C)/(2η0). Their balance is the absorptance, computed here from
// [B, C] rather than from r, and it is zero for lossless layers whatever the
// incident medium absorbs.

const ABSORBING = mk([[[2.3, 0.0005], 110], [L, 95], [[0.15, 3.2], 18], [L, 130], [H, 60]]);
const LOSSLESS = mk(STACKS['QW 21-layer']);
const SAMPLES = [0, 1e-4, 1e-2].flatMap(k0 => INCIDENCES.flatMap(options =>
    Array.from({ length: 61 }, (_, i) => [[1.5, k0], options, 400 + 5 * i])));
let worstLossless = 0;
let worstField = 0;
for (const [n0, options, lam] of SAMPLES) {
    worstLossless = Math.max(worstLossless, rta(stackOf(n0, GLASS, LOSSLESS), lam, options).A);
    const media = { n0, ns: GLASS, layers: ABSORBING };
    const { eta0, etaS, B, C } = coefficients(lam, options, media, realInvariant);
    const netIn = cmul(B, [C[0], -C[1]])[0] - etaS[0];
    const field = netIn * 4 * cabs2(eta0) / (eta0[0] * cabs2(cadd(cmul(eta0, B), C)));
    worstField = Math.max(worstField, Math.abs(rta(stackOf(n0, GLASS, ABSORBING), lam, options).A - field));
}
assert.ok(worstLossless <= 1e-14, `lossless layers absorb nothing: A up to ${worstLossless}`);
assert.ok(worstField <= 1e-14, `A is the net irradiance the layers keep: off by ${worstField}`);

// The case that showed R + T + A = 1.047 while A was 1 − R − T clamped at 0:
// R + T exceeds 1 there by the mixed Poynting term, and A stays 0.
{
    const { R, T, A } = rta(stackOf([1.5, 0.01], GLASS, LOSSLESS), 505, { angle: 60, pol: 's' });
    assert.ok(A <= 1e-14, `lossless 21-layer, 505 nm, 60°, s: A = ${A}`);
    near(R + T, 1.047, 1e-3, 'lossless 21-layer, 505 nm, 60°, s: R + T carries the interference term');
}

// ── 5. The WebAssembly kernel ───────────────────────────────────────────────

const WASM = join(HERE, '..', 'src', 'wasm', 'tmm_kernel.wasm');
let wasmChecks = 0;

function close(js, wa, label) {
    wasmChecks++;
    const diff = Math.abs(js - wa);
    const rel = diff / Math.max(Math.abs(js), Math.abs(wa), Number.MIN_VALUE);
    assert.ok(diff <= 1e-12 || rel <= 1e-7, `${label}: js=${js} wasm=${wa}`);
}

function comparePower(kernel, stack, options, at) {
    const a = rta(stack, 550, options);
    const b = kernel.rta(stack, 550, options);
    for (const q of ['R', 'T', 'A']) close(a[q], b[q], `${at} ${q}`);
    const ja = jacobian(stack, 550, options);
    const jb = kernel.jacobian(stack, 550, options);
    for (const q of ['dRdd', 'dTdd', 'dAdd']) {
        for (let i = 0; i < stack.layers.length; i++) close(ja[q][i], jb[q][i], `${at} ${q}[${i}]`);
    }
    const needles = { ...options, candidates: [H, L].map(mediumOf) };
    const na = needleScan(stack, 550, needles);
    const nb = kernel.needleScan(stack, 550, needles);
    for (let pos = 0; pos < na.gaps.length; pos++) {
        for (let c = 0; c < 2; c++) {
            for (const q of ['dR', 'dT', 'dA']) {
                close(na.gaps[pos][c][q], nb.gaps[pos][c][q], `${at} needle[${pos}][${c}] ${q}`);
            }
        }
    }
}

function comparePhase(kernel, stack, options, at) {
    const pa = phase(stack, 550, options);
    const pb = kernel.phase(stack, 550, options);
    const ja = phaseJacobian(stack, 550, options);
    const jb = kernel.phaseJacobian(stack, 550, options);
    for (const side of ['r', 't']) {
        for (const q of ['phaseRad', 'gd', 'gdd', 'tod', 'magnitudeSquared']) {
            close(pa[side][q], pb[side][q], `${at} phase ${side}.${q}`);
        }
        for (const q of ['dPhaseDeg', 'dGd', 'dGdd', 'dTod']) {
            for (let i = 0; i < stack.layers.length; i++) {
                close(ja[side][q][i], jb[side][q][i], `${at} phase jacobian ${side}.${q}[${i}]`);
            }
        }
    }
}

if (existsSync(WASM)) {
    const kernel = await instantiateTmmWasm(readFileSync(WASM));
    assert.ok(kernel, 'the kernel instantiates');
    const n0 = [1.5, 0.02];
    const stack = stackOf(n0, GLASS, ABSORBING);
    const n0Jet = jetConstant(...n0);
    for (const options of INCIDENCES) {
        const { angle, pol } = options;
        const at = `θ=${angle} ${pol}`;
        comparePower(kernel, stack, options, at);
        // Once at the external angle, once with the incident sine as a jet.
        const sine = jetDivide(jetScale(jetConstant(1), Math.sin(angle * Math.PI / 180)), n0Jet);
        comparePhase(kernel, stack, options, at);
        comparePhase(kernel, stack, { sine, pol }, `${at} embedded`);
    }
} else {
    console.log('NOTE : src/wasm/tmm_kernel.wasm not built; the WebAssembly checks were skipped.');
}

console.log(`worst gap in the energy identity: ${worstGap.toExponential(2)}`);
console.log(`the former complex invariant broke it by ${formerWorst.toExponential(2)} per unit k0`);
console.log(`WebAssembly comparisons: ${wasmChecks}`);
console.log('PASS : absorbing incident medium');
