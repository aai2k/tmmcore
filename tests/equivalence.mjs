/**
 * JavaScript ⇆ WebAssembly equivalence.
 *
 * The C kernel is a line-by-line port of the JavaScript implementation. This
 * test drives both with identical inputs across absorbing, dispersive and
 * oblique-incidence cases in s and p polarization, and checks every returned
 * quantity : R, T, A, the thickness Jacobian, the thickness Hessian, the
 * needle P-function, and the phase quantities with their thickness derivatives.
 *
 * Agreement is not bit-exact by design. The only divergence is libm: the WASM
 * build uses musl's sin/cos/exp/atan2, the JavaScript engine uses its own, and
 * they differ at roughly 1 ULP. The tolerances below sit far above that noise
 * and far below any tolerance that matters physically.
 *
 * The phase quantities amplify that noise, because each derivative order is a
 * difference of nearly equal terms: the coefficient agrees to a few ULP, GD to
 * tens, GDD and TOD to a few hundred. Still 1e-11 relative in the worst case,
 * which is orders below the precision of any measured n and k.
 *
 * Skips cleanly if tmm_kernel.wasm has not been built.
 *
 *   node tests/equivalence.mjs
 */

import { tmm } from '../src/js/rta.js';
import { tmmThicknessJacobian, tmmThicknessHessian, tmmNeedleScan } from '../src/js/derivatives.js';
import {
    omegaFromLambdaNm, tmmPhaseDispersion, tmmPhaseThicknessJacobian,
} from '../src/js/phase.js';
import { jetConstant, jetDivide, jetScale } from '../src/js/jet.js';
import { loadKernel } from './design.mjs';
import { mediumOf, stackOf } from './pair_stack.mjs';
import {
    n0, ns, STACKS, LAMBDAS, ANGLES, POLS, CANDIDATES, INTRA_FRACS,
    cauchyJet, DISPERSIVE, PHASE_STACKS, OVERFLOW_STACK, PHASE_SUBSTRATE, PHASE_GRID,
} from './cases.mjs';

const ABS_RTA = 1e-9;      // R, T, A live in [0,1]
const REL_DERIV = 1e-7;    // analytic derivatives span many orders of magnitude
const ABS_DERIV = 1e-12;

const candidates = CANDIDATES.map(mediumOf);
const incidence = ANGLES.flatMap(angle => POLS.map(([pol]) => ({ angle, pol })));

// ── Comparison ───────────────────────────────────────────────────────────────

let checks = 0, failures = 0;
const worst = { rta: 0, derivAbs: 0, derivRel: 0 };

function near(js, wa, kind, label) {
    checks++;
    const diff = Math.abs(js - wa);
    if (kind === 'rta') {
        if (diff > worst.rta) worst.rta = diff;
        if (diff <= ABS_RTA) return;
    } else {
        const rel = diff / Math.max(Math.abs(js), Math.abs(wa), Number.MIN_VALUE);
        if (diff > worst.derivAbs) worst.derivAbs = diff;
        // A relative figure is only meaningful once the absolute difference is
        // above the noise floor; below it, rel divides one rounding error by
        // another and reports nonsense.
        if (diff > ABS_DERIV && rel > worst.derivRel) worst.derivRel = rel;
        if (diff <= ABS_DERIV || rel <= REL_DERIV) return;
    }
    failures++;
    if (failures <= 10) console.log(`  FAIL ${label}: js=${js} wasm=${wa} Δ=${diff}`);
}

const nearAll = (js, wa, kind, label) => {
    for (let i = 0; i < js.length; i++) near(js[i], wa[i], kind, `${label}[${i}]`);
};

// The needle output at the interfaces and inside every layer.
function nearNeedles(na, nb, at) {
    for (let pos = 0; pos < na.gaps.length; pos++) {
        for (let c = 0; c < CANDIDATES.length; c++) {
            const g = na.gaps[pos][c], h = nb.gaps[pos][c];
            near(g.dR, h.dR, 'deriv', `${at} needle[${pos}][${c}] dR`);
            near(g.dT, h.dT, 'deriv', `${at} needle[${pos}][${c}] dT`);
            near(g.dA, h.dA, 'deriv', `${at} needle[${pos}][${c}] dA`);
        }
    }
    const entries = na.intra.flatMap((row, layer) => row.flatMap(({ frac, perCand }, f) =>
        perCand.map((g, c) => [`${at} intra[${layer}] at ${frac} [${c}]`, g, nb.intra[layer][f].perCand[c]])));
    for (const [where, g, h] of entries) {
        for (const q of ['dR', 'dT', 'dA']) near(g[q], h[q], 'deriv', `${where} ${q}`);
    }
}

// ── Run ──────────────────────────────────────────────────────────────────────

const k = await loadKernel();

for (const [stackName, rows] of Object.entries(STACKS)) {
    const layers = rows.map(([n, d]) => ({ n, d }));
    const stack = stackOf(n0, ns, layers);
    for (const lam of LAMBDAS) {
        for (const options of incidence) {
            const { angle: th, pol } = options;
            const at = `${stackName} λ=${lam} θ=${th} ${pol}`;

            const a = tmm(lam, th, pol, n0, ns, layers);
            const b = k.rta(stack, lam, options);
            near(a.R, b.R, 'rta', `${at} R`);
            near(a.T, b.T, 'rta', `${at} T`);
            near(a.A, b.A, 'rta', `${at} A`);

            const ja = tmmThicknessJacobian(lam, th, pol, n0, ns, layers);
            const jb = k.jacobian(stack, lam, options);
            nearAll(ja.dRdd, jb.dRdd, 'deriv', `${at} dR/dd`);
            nearAll(ja.dTdd, jb.dTdd, 'deriv', `${at} dT/dd`);
            nearAll(ja.dAdd, jb.dAdd, 'deriv', `${at} dA/dd`);

            const ha = tmmThicknessHessian(lam, th, pol, n0, ns, layers);
            const hb = k.hessian(stack, lam, options);
            for (let i = 0; i < ha.N; i++) {
                nearAll(ha.d2Rdd[i], hb.d2Rdd[i], 'deriv', `${at} d²R[${i}]`);
                nearAll(ha.d2Tdd[i], hb.d2Tdd[i], 'deriv', `${at} d²T[${i}]`);
                nearAll(ha.d2Add[i], hb.d2Add[i], 'deriv', `${at} d²A[${i}]`);
            }

            const na = tmmNeedleScan(lam, th, pol, n0, ns, layers, CANDIDATES, INTRA_FRACS);
            const nb = k.needleScan(stack, lam, { ...options, candidates, fractions: INTRA_FRACS });
            nearNeedles(na, nb, at);
        }
    }
}

// ── Phase dispersion ─────────────────────────────────────────────────────────
// The indices are Cauchy jets built through the jet arithmetic (cases.mjs).

let phaseChecks = 0;
const worstPhase = { abs: 0, rel: 0 };

// `floor` replaces ABS_DERIV where a quantity's own cancellation sets a higher
// noise level than round-off in the result.
function nearPhase(js, wa, label, floor = ABS_DERIV) {
    phaseChecks++;
    if (js === null && wa === null) return;
    if (js === null || wa === null) {
        failures++;
        if (failures <= 10) console.log(`  FAIL ${label}: js=${js} wasm=${wa} (validity differs)`);
        return;
    }
    const diff = Math.abs(js - wa);
    const rel = diff / Math.max(Math.abs(js), Math.abs(wa), Number.MIN_VALUE);
    if (diff > worstPhase.abs) worstPhase.abs = diff;
    if (diff > floor && rel > worstPhase.rel) worstPhase.rel = rel;
    if (diff <= floor || rel <= REL_DERIV) return;
    failures++;
    if (failures <= 10) console.log(`  FAIL ${label}: js=${js} wasm=${wa} Δ=${diff}`);
}

const PHASE_KEYS = ['phaseRad', 'phaseDeg', 'gd', 'gdd', 'tod', 'magnitudeSquared'];

function comparePhaseSide(a, b, label) {
    if (a === null || b === null) { nearPhase(a, b, label); return; }
    for (const key of PHASE_KEYS) nearPhase(a[key], b[key], `${label}.${key}`);
}

const PHASE_DERIVATIVES = ['dPhaseDeg', 'dGd', 'dGdd', 'dTod', 'dLogMagnitudeSquared'];

function comparePhaseDerivatives(a, b, count, label, offset = 0) {
    if (!a || !b) return; // comparePhaseSide checks validity before derivatives.
    for (const key of PHASE_DERIVATIVES) {
        for (let j = 0; j < count; j++) {
            nearPhase(a[key][j], b[key][offset + j], `${label}.${key}[${j}]`);
        }
    }
}

function compareBatchSide(point, batch, i, label) {
    for (const key of ['phaseRad', 'gd', 'gdd', 'tod', 'magnitudeSquared']) {
        nearPhase(point[key], batch[key][i], `${label}.${key}`);
    }
}

const jetStack = (incident, substrate, layers) => ({
    incident: { n: incident },
    substrate: { n: substrate },
    layers: layers.map(({ nJet, d }) => ({ n: nJet, d })),
});

for (const [stackName, rows] of Object.entries(PHASE_STACKS)) {
    for (const lam of LAMBDAS) {
        const omega = omegaFromLambdaNm(lam);
        const jetFor = name => cauchyJet(lam, omega, DISPERSIVE[name]);
        const layers = rows.map(([name, d]) => ({ nJet: jetFor(name), d }));
        const n0Jet = jetConstant(1);
        const nsJet = cauchyJet(lam, omega, PHASE_SUBSTRATE);
        const stack = jetStack(n0Jet, nsJet, layers);
        const embedded = jetStack(nsJet, n0Jet, layers);
        for (const options of incidence) {
            const { angle: th, pol } = options;
            const at = `${stackName} λ=${lam} θ=${th} ${pol}`;

            const a = tmmPhaseDispersion(lam, th, pol, n0Jet, nsJet, layers);
            const b = k.phase(stack, lam, options);
            comparePhaseSide(a.r, b.r, `${at} r`);
            comparePhaseSide(a.t, b.t, `${at} t`);

            const ja = tmmPhaseThicknessJacobian(lam, th, pol, n0Jet, nsJet, layers);
            const jb = k.phaseJacobian(stack, lam, options);
            for (const s of ['r', 't']) {
                comparePhaseSide(ja[s], jb[s], `${at} ${s} (jac)`);
                comparePhaseDerivatives(ja[s], jb[s], layers.length, `${at} ${s}`);
            }

            // An embedded stack at a fixed external angle: the internal
            // sine disperses, so it arrives as a jet of its own.
            const externalSine = Math.sin(th * Math.PI / 180);
            const sinTheta0Jet = jetDivide(
                jetScale(jetConstant(1), externalSine), nsJet);
            const ea = tmmPhaseDispersion(lam, th, pol, nsJet, n0Jet, layers, { sinTheta0Jet });
            const eb = k.phase(embedded, lam, { sine: sinTheta0Jet, pol });
            comparePhaseSide(ea.r, eb.r, `${at} embedded r`);
            comparePhaseSide(ea.t, eb.t, `${at} embedded t`);
        }
    }
}

// Batched grid against the point evaluator, which is where a layout mistake
// in the [layer][λ] packing would show up.
const omegas = PHASE_GRID.map(omegaFromLambdaNm);
const n0Jets = PHASE_GRID.map(() => jetConstant(1));
const nsJets = PHASE_GRID.map((lam, i) => cauchyJet(lam, omegas[i], PHASE_SUBSTRATE));
const gridLayers = rows => rows.map(([name, d]) => ({
    nJet: PHASE_GRID.map((lam, i) => cauchyJet(lam, omegas[i], DISPERSIVE[name])), d,
}));
const layersAt = (grid, i) => grid.map(({ nJet, d }) => ({ nJet: nJet[i], d }));

{
    const grid = gridLayers(PHASE_STACKS['chirped 12-layer']);
    const stack = jetStack(n0Jets, nsJets, grid);
    for (const [pol] of POLS) {
        const batch = k.phaseSpectrum(stack, PHASE_GRID, { angle: 22.5, pol });
        for (const [i, lam] of PHASE_GRID.entries()) {
            const point = tmmPhaseDispersion(lam, 22.5, pol, n0Jets[i], nsJets[i], layersAt(grid, i));
            for (const s of ['r', 't']) {
                compareBatchSide(point[s], batch[s], i, `batch ${pol} λ=${lam} ${s}`);
            }
        }
    }
}

// The batched Jacobian against the point Jacobian, on a grid and on a stack
// holding a zero-thickness layer whose derivative slot must survive.
for (const stackName of ['chirped 12-layer', 'with a zero layer']) {
    const grid = gridLayers(PHASE_STACKS[stackName]);
    const stack = jetStack(n0Jets, nsJets, grid);
    for (const [pol] of POLS) {
        const batch = k.phaseJacobianSpectrum(stack, PHASE_GRID, { angle: 22.5, pol });
        for (const [i, lam] of PHASE_GRID.entries()) {
            const layers = layersAt(grid, i);
            const point = tmmPhaseThicknessJacobian(lam, 22.5, pol, n0Jets[i], nsJets[i], layers);
            for (const s of ['r', 't']) {
                const at = `batched jacobian ${stackName} ${pol} λ=${lam} ${s}`;
                compareBatchSide(point[s], batch[s], i, at);
                comparePhaseDerivatives(point[s], batch[s], layers.length, at, i * layers.length);
            }
        }
    }
}

// The rescaled path. The matrix product of this stack runs past the rescale
// threshold. The Jacobian carries binary exponents through its prefix and
// suffix products, the point evaluator rescales its one product, and the
// two reach the coefficient by different roundings. The derivatives must
// come back, and the point call, the kernel and the batched kernel must
// agree on them.
//
// The q-th frequency order of each coefficient is a difference of terms of
// order GD^q, GD the group delay through the whole stack, about 800 fs
// here; its thickness derivative, of terms of order |Q|·GD^q with Q = dδ/dd
// of the opaque layers. That cancellation, not round-off in the result,
// sets how closely two roundings of the same quantity can agree, and the
// derivatives of r with respect to the opaque layers are zero up to exactly
// that noise; those of t are not, since t falls and turns with each one.
{
    const lam = 550;
    const omega = omegaFromLambdaNm(lam);
    const n0Jet = jetConstant(1);
    const nsJet = cauchyJet(lam, omega, PHASE_SUBSTRATE);
    const layers = OVERFLOW_STACK.map(([name, d]) => ({
        nJet: cauchyJet(lam, omega, DISPERSIVE[name]), d,
    }));
    const point = tmmPhaseDispersion(lam, 0, 's', n0Jet, nsJet, layers);
    const jacobian = tmmPhaseThicknessJacobian(lam, 0, 's', n0Jet, nsJet, layers);
    const kernel = k.phaseJacobian(jetStack(n0Jet, nsJet, layers), lam, { pol: 's' });
    const groupDelay = Math.abs(point.t.gd);
    const opaque = DISPERSIVE.K;
    const phasePerNm = 2 * Math.PI * Math.hypot(opaque[0], opaque[3]) / lam;
    const cancellation = 64 * Number.EPSILON;
    const BASE = { phaseRad: 0, phaseDeg: 0, gd: 1, gdd: 2, tod: 3, magnitudeSquared: 0 };
    const DERIVATIVES = { dPhaseDeg: 0, dGd: 1, dGdd: 2, dTod: 3, dLogMagnitudeSquared: 0 };
    const baseFloor = order => Math.max(ABS_DERIV, cancellation * groupDelay ** order);
    const derivativeFloor = order =>
        Math.max(ABS_DERIV, cancellation * phasePerNm * groupDelay ** order);
    // [side, quantity, frequency order, layer] for every derivative entry.
    const entries = ['r', 't'].flatMap(side => Object.entries(DERIVATIVES).flatMap(
        ([quantity, order]) => layers.map((_, j) => [side, quantity, order, j])));
    for (const side of ['r', 't']) {
        for (const [key, order] of Object.entries(BASE)) {
            nearPhase(point[side][key], jacobian[side][key], `rescaled ${side} base.${key}`,
                baseFloor(order));
            nearPhase(jacobian[side][key], kernel[side][key], `rescaled ${side} kernel.${key}`,
                baseFloor(order));
        }
    }
    for (const [side, quantity, order, j] of entries) {
        nearPhase(jacobian[side][quantity][j], kernel[side][quantity][j],
            `rescaled ${side}.${quantity}[${j}]`, derivativeFloor(order));
    }

    const grid = layers.map(({ nJet, d }) => ({ nJet: [nJet], d }));
    const batch = k.phaseJacobianSpectrum(jetStack([n0Jet], [nsJet], grid), [lam], { pol: 's' });
    for (const side of ['r', 't']) {
        nearPhase(kernel[side].magnitudeSquared, batch[side].magnitudeSquared[0],
            `rescaled batched ${side}.magnitudeSquared`);
    }
    for (const [side, quantity, order, j] of entries) {
        nearPhase(kernel[side][quantity][j], batch[side][quantity][j],
            `rescaled batched ${side}.${quantity}[${j}]`, derivativeFloor(order));
    }
}

// The point path skips negative thickness. The Jacobian must report the
// same base coefficient and reserve a zero derivative at that layer index.
{
    const lam = 550;
    const omega = omegaFromLambdaNm(lam);
    const n0Jet = jetConstant(1);
    const nsJet = cauchyJet(lam, omega, PHASE_SUBSTRATE);
    const layers = PHASE_STACKS['with a negative layer']
        .map(([name, d]) => ({ nJet: cauchyJet(lam, omega, DISPERSIVE[name]), d }));
    const point = tmmPhaseDispersion(lam, 0, 's', n0Jet, nsJet, layers);
    const jacobian = tmmPhaseThicknessJacobian(lam, 0, 's', n0Jet, nsJet, layers);
    for (const side of ['r', 't']) {
        comparePhaseSide(point[side], jacobian[side], `negative thickness ${side} base`);
        for (const quantity of PHASE_DERIVATIVES) {
            nearPhase(jacobian[side][quantity][1], 0,
                `negative thickness ${side}.${quantity}[1]`);
        }
    }
}

console.log(`\n${checks} comparisons across ${Object.keys(STACKS).length} stacks, ` +
            `${LAMBDAS.length} wavelengths, ${ANGLES.length} angles, s and p.`);
console.log(`worst |Δ| on R/T/A     : ${worst.rta.toExponential(2)}  (tolerance ${ABS_RTA})`);
console.log(`worst |Δ| on derivatives: ${worst.derivAbs.toExponential(2)}  (tolerance ${ABS_DERIV} abs / ${REL_DERIV} rel)`);
console.log(`worst relative, above the ${ABS_DERIV} floor: ` +
            (worst.derivRel === 0 ? 'none exceeded the floor' : worst.derivRel.toExponential(2)));
if (phaseChecks) {
    console.log(`\n${phaseChecks} phase comparisons (phase, GD, GDD, TOD and their ` +
                `thickness derivatives, point and batched).`);
    console.log(`worst |Δ| on phase quantities: ${worstPhase.abs.toExponential(2)}`);
    console.log(`worst relative, above the ${ABS_DERIV} floor: ` +
                (worstPhase.rel === 0 ? 'none exceeded the floor' : worstPhase.rel.toExponential(2)));
}
console.log(failures === 0 ? '\nPASS : JavaScript and WebAssembly agree.'
                           : `\nFAIL : ${failures} comparisons outside tolerance.`);
// The process ends on its own rather than through process.exit: on Windows,
// process.exit shortly after the WebAssembly kernel has run can crash Node's
// shutdown.
process.exitCode = failures === 0 ? 0 : 1;
