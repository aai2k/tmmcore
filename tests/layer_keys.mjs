/**
 * A missing thickness must throw. Zero, negative and NaN thicknesses
 * contribute no film, but all keep their positions in derivative arrays.
 * Only zero thickness retains the derivatives of the inserted film.
 */
import assert from 'node:assert/strict';
import * as js from '../src/js/index.js';
import { LAMBDAS, loadKernel, pointStack } from './design.mjs';

const wavelength = LAMBDAS[2];
const options = { angle: 34, pol: 's' };
const base = pointStack(2);

// A misnamed key on the second layer must point to it, even after a valid
// first layer. calls.mjs covers the power calls and unknown extra keys.
function missingKeys(api) {
    const calls = {
        jacobian: options,
        hessian: options,
        needleScan: { ...options, candidates: [1.38] },
        phase: options,
        phaseJacobian: options,
        monitorCurve: { top: 1.46, thicknesses: [0, 50] },
    };
    for (const bad of [{ n: 1.46, thickness: 95 }, { index: 1.46, d: 95 }]) {
        const stack = pointStack(2);
        stack.layers[1] = bad;
        for (const [name, opts] of Object.entries(calls)) {
            assert.throws(() => api[name](stack, wavelength, opts),
                { name: 'TypeError', message: 'layer 1 needs {n, d}' }, name);
        }
    }
}

function checkColumns(actual, expected, keys, d) {
    for (const key of keys) {
        const values = actual[key];
        const label = `${key} with an extra layer of ${d} nm`;
        assert.equal(values.length, base.layers.length + 1, label);
        assert.deepEqual(values.filter((_, i) => i !== 2), expected[key], label);
        if (d !== 0) assert.ok(values[2] === 0, label);  // -0 also denotes zero.
    }
}

function thickness(api, d) {
    const stack = pointStack(2);
    stack.layers.splice(2, 0, { n: 1.85, d });
    const run = (name, design) => api[name](design, wavelength, options);
    for (const name of ['rta', 'phase']) {
        assert.deepEqual(run(name, stack), run(name, base), `${name} with an extra layer of ${d} nm`);
    }

    const jacobian = run('jacobian', stack);
    const baseJacobian = run('jacobian', base);
    const phase = run('phaseJacobian', stack).t;
    const basePhase = run('phaseJacobian', base).t;
    const hessian = run('hessian', stack);
    assert.equal(jacobian.R, baseJacobian.R);
    assert.equal(phase.gd, basePhase.gd);
    checkColumns(jacobian, baseJacobian, ['dRdd', 'dTdd', 'dAdd'], d);
    checkColumns(phase, basePhase, ['dPhaseDeg', 'dGd', 'dGdd', 'dTod', 'dLogMagnitudeSquared'], d);
    if (d === 0) {
        assert.ok(jacobian.dRdd[2] !== 0, 'zero thickness retains the reflectance derivative');
        assert.ok(phase.dPhaseDeg[2] !== 0, 'zero thickness retains the phase derivative');
        assert.ok(hessian.d2Rdd[2][2] !== 0, 'zero thickness retains the second derivative');
    } else {
        for (const matrix of [hessian.d2Rdd, hessian.d2Tdd, hessian.d2Add]) {
            assert.ok(matrix[2].every(value => value === 0), `zero Hessian row for ${d} nm`);
            assert.ok(matrix.every(row => row[2] === 0), `zero Hessian column for ${d} nm`);
        }
    }
}

function check(api, name) {
    missingKeys(api);
    for (const d of [0, -5, NaN]) thickness(api, d);
    console.log(`PASS : layer keys and thicknesses (${name})`);
}

check(js, 'JavaScript');
check(await loadKernel(), 'WebAssembly');
