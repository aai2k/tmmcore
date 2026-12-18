/** Ψ, Δ and thickness derivatives from the point and spectrum calls. */
import assert from 'node:assert/strict';
import * as js from 'tmmcore';
import { ANGLES, GRID_STACK, LAMBDAS, N, hasSimd, loadKernel, pointStack } from './design.mjs';

const bare = { incident: 1, substrate: 1.5, layers: [] };
const film = d => ({ ...bare, layers: [{ n: 2, d }] });
const values = ['psiDeg', 'deltaDeg'];
const slopes = ['dPsiDd', 'dDeltaDd'];

// Macleod, Thin-Film Optical Filters, 5th ed., Eqs. 14.17 (p. 554) and
// 16.2 (p. 609). The reflected p basis reverses, so use −rp/rs.
function fromCoefficients(stack, nm, { angle, deltaConvention }) {
    const r = pol => js.coefficients(stack, nm, { angle, pol }).reflection;
    const [sr, si] = r('s'), [pr, pi] = r('p');
    const psiDeg = Math.atan(Math.hypot(pr, pi) / Math.hypot(sr, si)) * 180 / Math.PI;
    const phase = Math.atan2(pr * si - pi * sr, -pr * sr - pi * si) * 180 / Math.PI;
    const deltaDeg = ((deltaConvention === 'azzam' ? -phase : phase) + 360) % 360;
    return { psiDeg, deltaDeg };
}

const difference = (a, b) => a - b - 360 * Math.round((a - b) / 360);

// Stay on the same phase branch, even for a film where Δ crosses zero.
// Thickness zero only admits positive perturbations.
function slope(stack, nm, options, k, h = 1e-4) {
    const { layers } = stack;
    const at = step => fromCoefficients({
        ...stack, layers: layers.map((layer, i) => i === k ? { ...layer, d: layer.d + step * h } : layer),
    }, nm, options);
    const zero = layers[k].d === 0;
    const a = at(zero ? 0 : -1), b = at(1);
    const c = zero ? at(2) : null;
    const rate = key => (zero ? 4 * difference(b[key], a[key]) - difference(c[key], a[key])
        : difference(b[key], a[key])) / (2 * h);
    return [rate('psiDeg'), rate('deltaDeg')];
}

function near(actual, expected, tolerance, what) {
    assert.ok(Math.abs(actual - expected) <= tolerance, `${what}: ${actual} against ${expected}`);
}

function checkValues(result, expected, what) {
    assert.ok(result.deltaDeg >= 0 && result.deltaDeg < 360, what);
    near(result.psiDeg, expected.psiDeg, 1e-10, `${what} Ψ`);
    near(difference(result.deltaDeg, expected.deltaDeg), 0, 1e-10, `${what} Δ`);
}

function checkPoint(api, stack, nm, options) {
    const expected = fromCoefficients(stack, nm, options);
    const jac = api.ellipsometryJacobian(stack, nm, options);
    checkValues(api.ellipsometry(stack, nm, options), expected, `${nm} nm`);
    checkValues(jac, expected, `${nm} nm Jacobian`);
    assert.equal(jac.N, stack.layers.length);
    for (const key of slopes) {
        assert.ok(jac[key] instanceof Float64Array);
        assert.equal(jac[key].length, jac.N);
    }
    stack.layers.forEach((_, k) => {
        const [psi, delta] = slope(stack, nm, options, k);
        near(jac.dPsiDd[k], psi, 1e-8, `${nm} nm dΨ/dd[${k}]`);
        near(jac.dDeltaDd[k], delta, 1e-8, `${nm} nm dΔ/dd[${k}]`);
    });
    return jac;
}

function checkGrid(api, angle, deltaConvention) {
    const options = { angle, deltaConvention };
    const grid = api.ellipsometrySpectrum(GRID_STACK, Float64Array.from(LAMBDAS), options);
    const jac = api.ellipsometryJacobianSpectrum(GRID_STACK, LAMBDAS, options);
    assert.equal(jac.N, N);
    for (const key of [...values, ...slopes]) {
        assert.ok(jac[key] instanceof Float64Array);
        assert.equal(jac[key].length, LAMBDAS.length * (slopes.includes(key) ? N : 1));
    }
    for (const key of values) {
        assert.ok(grid[key] instanceof Float64Array);
        assert.equal(grid[key].length, LAMBDAS.length);
    }
    LAMBDAS.forEach((nm, i) => {
        const point = checkPoint(api, pointStack(i), nm, { angle: angle[i] ?? angle, deltaConvention });
        checkValues({ psiDeg: grid.psiDeg[i], deltaDeg: grid.deltaDeg[i] }, point, `${nm} nm grid`);
        for (const key of values) assert.equal(jac[key][i], point[key]);
        for (const key of slopes) assert.deepEqual(jac[key].slice(i * N, (i + 1) * N), point[key]);
    });
}

function edgeCases(api) {
    assert.deepEqual(api.ellipsometry(bare, 550), { psiDeg: 45, deltaDeg: 180 });
    checkPoint(api, bare, 550, { angle: 70 });
    const opaque = { incident: { n: 1.5, k: 0.03 }, substrate: 1.52,
        layers: [{ n: 2, d: 54 }, { n: 0.15, k: 3.2, d: 24000 }] };
    checkPoint(api, opaque, 550, { angle: 61 });
    // Above Brewster's angle a half-wave film takes Δ through 360° to 0°.
    const d = 550 / (2 * Math.sqrt(4 - Math.sin(70 * Math.PI / 180) ** 2));
    checkPoint(api, film(d), 550, { angle: 70 });
    const layers = [{ n: 2.2, k: 0.1, d: 0 }, { n: 1.3, d: -1 }, { n: 1.42, d: NaN }, { n: 1.6, d: 90 }];
    const jac = checkPoint(api, { ...bare, layers }, 550, { angle: 70 });
    for (const key of slopes) assert.deepEqual([...jac[key].slice(1, 3)], [0, 0]);

    for (const [stack, wavelengths] of [[bare, LAMBDAS], [film(64), []]]) {
        const result = api.ellipsometryJacobianSpectrum(stack, wavelengths);
        assert.equal(result.N, stack.layers.length);
        for (const key of slopes) assert.equal(result[key].length, 0);
        for (const key of values) assert.equal(result[key].length, wavelengths.length);
    }
}

function homogeneousMedia(api) {
    const stack = { incident: 1.5, substrate: 1.5, layers: [{ n: 1.5, d: 40 }] };
    const options = { angle: 70 };
    const none = { psiDeg: NaN, deltaDeg: NaN };
    assert.deepEqual(api.ellipsometry(stack, 550, options), none);
    assert.deepEqual(api.ellipsometry({ ...stack, layers: [] }, 550, options), none);
    const point = api.ellipsometryJacobian(stack, 550, options);
    for (const key of slopes) assert.deepEqual([...point[key]], [NaN]);

    const sampled = { ...stack, layers: [{ n: [1.5, 1.5, 1.5], k: [0.01, 0, 1e-10], d: 40 }] };
    const grid = api.ellipsometrySpectrum(sampled, [500, 550, 600], options);
    const jac = api.ellipsometryJacobianSpectrum(sampled, [500, 550, 600], options);
    for (const array of [...values.map(k => grid[k]), ...[...values, ...slopes].map(k => jac[k])]) {
        assert.deepEqual(Array.from(array, Number.isNaN), [false, true, false]);
    }
}

function reflectionZeros(api) {
    homogeneousMedia(api);
    const matched = { ...film(0), substrate: 1 };
    const result = api.ellipsometryJacobian(matched, 550);
    assert.deepEqual(api.ellipsometry(matched, 550), { psiDeg: NaN, deltaDeg: NaN });
    for (const key of values) assert.ok(Number.isNaN(result[key]));
    for (const key of slopes) assert.deepEqual([...result[key]], [NaN]);

    // At Brewster's angle libm rounding can leave a tiny nonzero rp.
    // Only an exact zero makes the phase undefined.
    const angle = Math.atan(bare.substrate) * 180 / Math.PI;
    const rp = api.coefficients(bare, 550, { angle, pol: 'p' }).reflection;
    const brewster = api.ellipsometryJacobian(film(0), 550, { angle });
    near(brewster.psiDeg, 0, 1e-12, 'Brewster Ψ');
    const zero = Math.hypot(...rp) === 0;
    assert.equal(Number.isNaN(brewster.deltaDeg), zero);
    for (const key of slopes) assert.equal(Number.isNaN(brewster[key][0]), zero);

    // Only the middle wavelength is index matched. Its singular derivatives
    // must not affect the neighbouring wavelengths.
    const stack = { ...matched, substrate: { n: [1.5, 1, 1.5] } };
    const grid = api.ellipsometryJacobianSpectrum(stack, [500, 550, 600]);
    for (const key of [...values, ...slopes]) {
        assert.deepEqual(Array.from(grid[key], Number.isNaN), [false, true, false]);
    }
}

const calls = [
    ['ellipsometry', 550, 'tmm_ellipsometry'],
    ['ellipsometryJacobian', 550, 'tmm_ellipsometry_jacobian'],
    ['ellipsometrySpectrum', LAMBDAS, 'tmm_ellipsometry_spectrum'],
    ['ellipsometryJacobianSpectrum', LAMBDAS, 'tmm_ellipsometry_jacobian_spectrum'],
];

function invalidInputs(api) {
    const stack = { ...bare, layers: [{ n: 1.4, d: 120, incoherent: true }] };
    for (const [name, nm] of calls) {
        const run = options => api[name](bare, nm, options);
        assert.throws(() => api[name](stack, nm), /incoherent/);
        assert.throws(() => run({ pol: 's' }), /pol/);
        assert.throws(() => run({ angle: [30] }), /angle/);
        for (const deltaConvention of [null, 1, 'Azzam']) {
            assert.throws(() => run({ deltaConvention }), /deltaConvention/);
        }
    }
}

// A current module evaluates a whole spectrum in one kernel call. A cached
// module with no ellipsometry exports uses the JavaScript calculations.
function wasmCalls(api) {
    const exports = { ...api.exports };
    delete exports._initialize;
    delete exports.__wasm_call_ctors;
    const partial = { ...exports };
    delete partial.tmm_ellipsometry_jacobian_spectrum;
    assert.throws(() => new js.TmmWasmInstance({ exports: partial }), /tmm_ellipsometry_jacobian_spectrum/);
    const options = { angle: 63, deltaConvention: 'azzam' };
    for (const [name, nm, kernel] of calls) {
        const key = `_${kernel}`, run = api[key];
        let count = 0;
        api[key] = (...args) => { count++; return run(...args); };
        try {
            api[name](film(64), nm, options);
            assert.equal(count, 1, kernel);
        } finally {
            api[key] = run;
        }
        delete exports[kernel];
    }
    const cached = new js.TmmWasmInstance({ exports });
    for (const [name, nm] of calls) {
        assert.deepEqual(cached[name](film(64), nm, options), js[name](film(64), nm, options));
    }
}

function check(api, name) {
    for (const angle of [63, Float64Array.from(ANGLES)]) {
        for (const convention of ['reversed', 'azzam']) checkGrid(api, angle, convention);
    }
    edgeCases(api);
    reflectionZeros(api);
    invalidInputs(api);
    if (api.memory) wasmCalls(api);
    console.log(`PASS : ellipsometry (${name})`);
}

check(js, 'JavaScript');
check(await loadKernel(), 'scalar WebAssembly');
if (hasSimd) check(await loadKernel('tmm_kernel_simd.wasm'), 'SIMD WebAssembly');
