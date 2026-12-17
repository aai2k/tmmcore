/** Shared Rust fixtures for the three coherent point calculations. */
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as js from 'tmmcore';
import { loadKernel } from './design.mjs';

const wasm = await loadKernel();
const medium = ([n, k]) => ({ n, k });
function* cases(file) {
    const path = new URL('../rust/tests/data/' + file + '.json', import.meta.url);
    for (const c of JSON.parse(readFileSync(path)).cases) {
        const stack = {
            incident: medium(c.incident), substrate: medium(c.substrate),
            layers: c.layers.map(l => ({ ...medium(l.index), d: l.thickness_nm ?? NaN })),
        };
        yield [c, stack, c.wavelength_nm, { angle: c.angle_deg, pol: c.polarization }];
    }
}

let checked = 0;
function near(actual, expected, what, floor = 1) {
    if (typeof expected === 'number') {
        checked++;
        assert.ok(Math.abs(actual - expected) <= 1e-11 * Math.max(Math.abs(expected), floor),
            `${what}: ${actual} vs ${expected}`);
        return;
    }
    assert.equal(actual.length, expected.length, what);
    expected.forEach((v, i) => near(actual[i], v, what, floor));
}

function amplitudes(api) {
    for (const [c, stack, nm, options] of cases('tmmcore')) {
        const a = api.coefficients(stack, nm, options);
        assert.deepEqual(a.rta, api.rta(stack, nm, options), c.name);
        near([a.rta.R, a.rta.A], [c.reflectance, c.absorptance], c.name);
        near(a.rta.T, c.transmittance, c.name, 1e-290);
        near(a.transmissionLogScale, c.t_log_scale, c.name);
        near(a.incidentAdmittance, c.incident_admittance, c.name);
        // The jet-based reference omits the amplitude at critical incidence.
        assert.ok([...a.reflection, ...a.transmission].every(Number.isFinite), c.name);
        if (c.r) near(a.reflection, c.r, c.name);
        if (c.t) near(a.transmission, c.t, c.name, Math.hypot(...c.t));
    }
}

function depth(api) {
    for (const [c, stack, nm, options] of cases('admittance')) {
        const a = api.interfaceAdmittances(stack, nm, options);
        assert.equal(a.layers.length, c.y.length - 1);
        near([a.incident, a.substrate, ...a.interfaces], [c.eta0, c.eta_s, ...c.y], c.name);
        const layers = js.interfaceAdmittances(stack, nm, options).layers;
        a.layers.forEach(({ phase, admittance }, i) => {
            near(phase, layers[i].phase, c.name);
            near(admittance, layers[i].admittance, c.name);
        });
    }
    for (const [c, stack, nm, options] of cases('field')) {
        const a = api.fieldProfile(stack, nm, { ...options, pointsPerLayer: c.points_per_layer });
        assert.equal(a.layerCount, c.layer_count);
        for (const key of ['z_nm', 'e2', 'e2_tangential', 'e2_normal', 'layer_bounds_nm']) {
            const values = a[key.replace(/_([a-z])/g, (_, ch) => ch.toUpperCase())];
            assert.ok(values instanceof Float64Array);
            near(values, c[key], c.name + ' ' + key, 1e-289);
        }
    }
}

function edgeCases(api) {
    const bare = { incident: 1, substrate: 1.5, layers: [] };
    const metal = { n: 0.15, k: 3.2, d: 24000 };
    const part = { ...bare, layers: [metal] };
    const first = api.coefficients(part, 550);
    for (const n of [1, 24, 200]) {
        const stack = { ...bare, layers: Array(n).fill({ ...metal, d: metal.d / n }) };
        const c = api.coefficients(stack, 550);
        near(Math.log(Math.hypot(...c.transmission)) - c.transmissionLogScale,
            Math.log(Math.hypot(...first.transmission)) - first.transmissionLogScale, 'log |t|');
        const profile = api.fieldProfile(stack, 550, { pointsPerLayer: 2 });
        assert.ok(profile.e2.every(Number.isFinite));
        near(profile.e2[0], js.cabs2(js.cadd([1, 0], first.reflection)), 'front field');
        assert.ok(api.interfaceAdmittances(stack, 550).interfaces.flat().every(Number.isFinite));
    }
    // The incident amplitude is one. With complex incidence the p ellipse
    // itself has a different squared semimajor axis, even with no reflection.
    const loss = { n: 1.5, k: 0.4 };
    const matched = { incident: loss, substrate: loss, layers: [] };
    const field = api.fieldProfile(matched, 550, { angle: 62, pol: 'p' });
    near(field.e2[0], 1.122452217388039, 'absorbing incident normalization');
    const before = api.fieldProfile(part, 550, { pointsPerLayer: 1 });
    assert.equal(api.fieldProfile(bare, 550).e2.length, 1);
    assert.deepEqual([...before.zNm], [0, 12000, 24000]);
    for (const method of [api.coefficients, api.fieldProfile, api.interfaceAdmittances]) {
        assert.throws(() => method(part, 550, { angle: 30 }), /pol/);
        assert.throws(() => method(part, 550, { pol: 'avg' }), /pol/);
        assert.throws(() => method({ ...bare, layers: [{ ...metal, incoherent: true }] }, 550), /incoherent/);
        assert.throws(() => method(part, 0), /wavelength/);
    }
    for (const pointsPerLayer of [-1, 1.5, NaN, 2 ** 31, 2 ** 30]) {
        assert.throws(() => api.fieldProfile(part, 550, { pointsPerLayer }), /pointsPerLayer/);
    }
}

for (const api of [js, wasm]) {
    amplitudes(api);
    depth(api);
    edgeCases(api);
}
console.log(`PASS : ${checked} amplitudes, powers, fields and admittances`);
