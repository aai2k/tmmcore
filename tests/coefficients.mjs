/** Coefficient jets at one wavelength, shared with the Python and Rust tests. */
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as js from 'tmmcore';
import { loadKernel, pointJetStack } from './design.mjs';

const wasm = await loadKernel();
const fixture = JSON.parse(readFileSync(new URL('../rust/tests/data/coefficients.json', import.meta.url)));
let count = 0;
function close(actual, expected, path, tolerance = 2e-12) {
    if (typeof expected === 'number') {
        count++;
        const limit = tolerance * Math.max(1, Math.abs(expected));
        assert.ok(Math.abs(actual - expected) <= limit, `${path}: ${actual} vs ${expected}`);
        return;
    }
    assert.deepEqual(Object.keys(actual).sort(), Object.keys(expected).sort(), path);
    for (const key of Object.keys(expected)) close(actual[key], expected[key], path + '.' + key, tolerance);
}

function checkPhase(api, stack, options) {
    const jets = api.coefficientJets(stack, 550, options);
    const full = api.coefficientThicknessJets(stack, 550, options);
    const phase = api.phase(stack, 550, options);
    const jac = api.phaseJacobian(stack, 550, options);
    for (const [key, side] of [['reflection', 'r'], ['transmission', 't']]) {
        const scale = side === 't' ? jets.transmissionLogScale : 0;
        close(api.coefficientPhaseDispersion(jets[key], scale), phase[side], side);
        const d = api.coefficientPhaseThicknessDerivatives(full[key], full[key + 'Thickness']);
        for (const [field, values] of Object.entries(d)) {
            const name = 'd' + field[0].toUpperCase() + field.slice(1);
            close(values, jac[side][name], name);
        }
    }
    return full;
}

function splitAbsorber(api) {
    // Cutting a uniform 24 µm metal film into slices cannot change its GD.
    // Across eight slices even the held transmission squared rounds to zero.
    const film = { n: 0.15, k: 3.2, d: 24000 };
    const part = { incident: 1, substrate: 1.5, layers: [film] };
    const gd = api.phase(part, 550).t.gd;
    for (const n of [1, 8, 24]) {
        const stack = { ...part, layers: Array(n).fill({ ...film, d: film.d / n }) };
        for (const method of [api.coefficientJets, api.coefficientThicknessJets]) {
            const c = method(stack, 550);
            const t = api.coefficientPhaseDispersion(c.transmission, c.transmissionLogScale);
            assert.equal(t.magnitudeSquared, 0);
            close(t.gd, gd, 'opaque transmission GD', 1e-10);
            if (c.transmissionThickness) {
                const d = api.coefficientPhaseThicknessDerivatives(c.transmission, c.transmissionThickness);
                for (const x of d.gd) close(x, 0.15 / js.C_NM_PER_FS, 'opaque dGD/dd', 1e-10);
            }
        }
    }
}

for (const api of [js, wasm]) {
    splitAbsorber(api);
    const { stack, angle, pol, expected } = fixture;
    close(checkPhase(api, stack, { angle, pol }), expected, 'shared fixture');
    const air = { incident: 1, substrate: 1.5, layers: [] };
    const metal = { ...air, layers: [{ n: 1.4, k: 3.2, d: 22000 }] };
    for (const part of [air, pointJetStack(1), metal]) {
        const options = { pol: 'p', sine: js.jetFromDerivatives(0.5, 0.02, -0.003) };
        const full = checkPhase(api, part, options);
        // A 22 µm metal film has negligible transmission. The third-order
        // terms in r cancel to about 1e-10 across the two math libraries.
        close(full, js.coefficientThicknessJets(part, 550, options), 'dispersive incidence',
            part === metal ? 2e-10 : 2e-12);
        if (part === metal) assert.ok(full.transmissionLogScale > 0);
    }
    assert.equal(api.coefficientPhaseDispersion(js.jetConstant(0)), null);
    assert.equal(api.coefficientPhaseThicknessDerivatives(js.jetConstant(1), null), null);
    const incoherent = { ...air, layers: [{ n: 1.5, d: 1e6, incoherent: true }] };
    for (const method of [api.coefficientJets, api.coefficientThicknessJets]) {
        assert.throws(() => method(stack, 550, { angle: 30 }), /pol/);
        assert.throws(() => method(incoherent, 550), /incoherent/);
    }
    for (const bad of [[], new Array(4), [[1, 0]], [[0, 0], [0, 0], [0, 0], [0, 'x']]]) {
        assert.throws(() => api.coefficientPhaseDispersion(bad), TypeError);
        assert.throws(() => api.coefficientPhaseThicknessDerivatives(js.jetConstant(1), [bad]), TypeError);
    }
}
console.log(`PASS : ${count} coefficient jet and phase values`);
