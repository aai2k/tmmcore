/**
 * Power through thick parallel layers. See also npm run compare for the
 * mixed stacks calculated independently with Byrnes' inc_tmm.
 */
import assert from 'node:assert/strict';
import { existsSync, readFileSync } from 'node:fs';
import * as js from '../src/js/index.js';
import { ANGLES, LAMBDAS, GRID_STACK, pointStack } from './design.mjs';

const lambda = 550;
const glass = { n: 1.5, d: 1e6 };
const slab = { ...glass, incoherent: true };
const air = layers => ({ incident: 1, substrate: 1, layers });
const near = (actual, expected, what) => assert.ok(Math.abs(actual - expected) <= 1e-12,
    `${what}: got ${actual}, expected ${expected}`);

// Two lossless surfaces, Macleod 5th ed., §2.14, pp. 60-61, Eq. 2.165.
function plate(api, angle) {
    const stack = air([slab]);
    let mean = 0;
    for (const pol of ['s', 'p']) {
        const face = api.rta({ incident: 1, substrate: glass.n, layers: [] }, lambda, { angle, pol });
        const { R, T, A } = api.rta(stack, lambda, { angle, pol });
        const expected = 2 * face.R / (1 + face.R);
        near(R, expected, `glass ${angle}° ${pol}`);
        near(R + T, 1, 'lossless plate');
        near(A, 0, 'lossless plate absorption');
        mean += expected / 2;
    }
    near(api.rtaMixed(air([glass]), [true], lambda, { angle }).R, mean, 'mean of both plate reflectances');
}

// A uniform average over one coherent fringe of the spacer removes all
// cross terms between different round trips (Macleod pp. 60-61 for power
// addition and p. 337, Eq. 9.2, for the oblique phase thickness).
function coatedPlate(api) {
    const front = [{ n: 1.38, d: 93 }, { n: 2.2, d: 65 }];
    const back = [{ n: 2.3, d: 72 }, { n: 1.46, d: 120 }];
    const stack = d => air([...front, { ...glass, d }, ...back]);
    const options = { angle: 45 };
    const period = lambda / (2 * Math.sqrt(glass.n ** 2 - Math.sin(Math.PI / 4) ** 2));
    const actual = api.rtaMixed(stack(glass.d), [false, false, true, false, false], lambda, options);
    let average = 0;
    for (let i = 0; i < 64; i++) average += api.rta(stack((1 + i / 64) * period), lambda, options).R / 64;
    near(actual.R, average, 'coated plate, unpolarized average over one fringe');
    near(actual.R + actual.T, 1, 'coated plate energy');
}

// Matched boundaries isolate the pass. Im sqrt(N² - a²) evaluated directly,
// with a = n sinθ. Byrnes, arXiv:1603.02720, p. 12, Eq. 26.
function attenuation(api, pol) {
    const n = 1.5, k = 0.1, angle = 77;
    const medium = { n, k };
    const real = n ** 2 - k ** 2 - (n * Math.sin(angle * Math.PI / 180)) ** 2;
    const decay = Math.sqrt((Math.hypot(real, 2 * n * k) - real) / 2);
    for (const d of [750, 15000]) {
        const stack = { incident: medium, substrate: medium, layers: [{ n, k, d, incoherent: true }] };
        const { R, T, A } = api.rta(stack, lambda, { angle, pol });
        const pass = Math.exp(-4 * Math.PI * decay * d / lambda);
        near(R, 0, 'matched boundaries');
        near(T / pass, 1, 'exact oblique attenuation, including tiny transmission');
        near(A, 1 - pass, 'absorption of a matched slab');
    }
}

function terminations(api, pol) {
    const options = { angle: 45, pol };
    const top = { n: 2.3, k: 0.05, d: 65 };
    // At and above critical, a coherent gap could transmit by tunnelling.
    // The incoherent gap supports no propagating wave in either case.
    const critical = 1.5 * Math.sin(Math.PI / 4);
    for (const medium of [{ n: critical }, { n: 1 }, { n: 1.8, k: 0.25 }]) {
        const front = { incident: 1.5, substrate: medium, layers: [top] };
        const opaque = { ...medium, d: medium.k ? 1e6 : 5, incoherent: true };
        const stack = { ...front, substrate: 1.7, layers: [top, opaque, slab, top] };
        const expected = api.rta(front, lambda, options);
        const { R, T, A } = api.rta(stack, lambda, options);
        near(R, expected.R, 'reflection from front coating');
        assert.equal(T, 0, 'no transmission beyond a zero pass');
        near(A, 1 - R, 'all admitted power stays in the stack');
    }
    const matched = air([{ ...slab, n: 1 }]);
    near(api.rta(matched, lambda, { angle: 89.9999999, pol }).T, 1, 'matched at grazing incidence');
}

function criticalAngles(api, pol) {
    // At 30 degrees the exact value is 1/2, but sin(pi/6) rounds down.
    for (const angle of [30, 60, 89]) {
        const incident = angle === 30 ? 2 : glass.n;
        const n = angle === 30 ? 1 : incident * Math.sin(angle * Math.PI / 180);
        const stack = { incident, substrate: incident, layers: [{ ...slab, n }] };
        const grid = api.rtaSpectrum(stack, [550, 550, 550], { angle: [angle - 1e-6, angle, angle + 1e-6], pol });
        assert.ok(grid.T[0] > 0, 'transmission just below critical incidence');
        for (const i of [1, 2]) {
            assert.equal(grid.T[i], 0, 'no transmission at or above critical incidence');
            near(grid.R[i], 1, 'total reflection');
            near(grid.A[i], 0, 'no spurious absorption');
        }
    }
}

// Two identical mirrors, Macleod Eq. 2.166. Both reflectances round to 1.
function mirrors(api) {
    const mirror = Array.from({ length: 35 }, () => [{ n: 2, d: lambda / 8 }, { n: 1, d: lambda / 4 }]).flat();
    const one = api.rta(air(mirror), lambda);
    const both = api.rta(air([...mirror, { ...slab, n: 1 }, ...[...mirror].reverse()]), lambda);
    assert.ok(one.T > 0 && one.T < Number.EPSILON);
    near(both.T / one.T, 1 / (2 - one.T), 'transmission of two mirrors');
    near(both.R + both.T, 1, 'mirror pair energy');

    // Off the design wavelength, round-off in 1 - R can exceed the tiny
    // transmittance of either coating by several orders of magnitude.
    const pair = [2.35, 1.45].map(n => ({ n, d: lambda / (4 * n) }));
    const films = Array(50).fill(pair).flat();
    const front = api.rta({ incident: 1, substrate: slab.n, layers: films }, 560);
    const plate = api.rta(air([...films, slab, ...[...films].reverse()]), 560);
    near(front.T / 3.937718273482492e-21, 1, '560 nm mirror transmission');
    const expected = front.T / (2 - front.T);
    near(plate.T / expected, 1, '560 nm mirror pair transmission');
    // Macleod Eq. 2.165 evaluated with 90-digit film matrices at 560 nm.
    for (const [k, target] of [
        [1e-35, 1.9688591366290212e-21],
        [1e-25, 1.2541489590064008e-21],
        [-1e-25, 4.577428843646871e-21],
    ]) {
        const part = air([...films, { ...slab, k }, ...[...films].reverse()]);
        near(api.rta(part, 560).T / target, 1, 'weak loss or gain between the mirrors');
    }
    const absorbing = { n: 1, k: 0.01 };
    for (const [incident, substrate, target] of [
        [1, absorbing, 1.9694744643830567e-21],
        [absorbing, 1, 1.969671411829495e-21],
    ]) {
        const part = { incident, substrate, layers: [...films, slab, ...[...films].reverse()] };
        near(api.rta(part, 560).T / target, 1, 'absorption outside the mirrors');
    }
    // Extending the exit medium by 1 mm adds a single attenuating pass.
    // Its matched back face cannot change the returns between the mirrors.
    const substrate = { n: 1, k: 1e-5 };
    const exit = { ...substrate, d: 1e6, incoherent: true };
    const coated = { incident: 1, substrate, layers: [...films, slab, ...[...films].reverse()] };
    const extended = { ...coated, layers: [...coated.layers, exit] };
    const through = api.rta(coated, 560).T * Math.exp(-4 * Math.PI * exit.k * exit.d / 560);
    near(through / 1.5731108528057965e-21, 1, 'mirror pair with matched absorber');
    near(api.rta(extended, 560).T / through, 1, 'lossless mirror pair followed by an absorbing slab');
    absorbingFilms(api, coated.layers);
    const inactive = { n: 1.7, k: 0.1, d: 0 };
    const layers = [...films, glass, inactive, ...[...films].reverse()];
    const spectrum = api.rtaSpectrumMixed(air(layers), layers.map(layer => layer === glass), [550, 560]);
    near(spectrum.T[1] / expected, 1, 'a zero-thickness absorber leaves the mirrors lossless');
}

// A matched absorbing film adds only one pass. The unmatched results use
// Macleod Eqs. 2.120 and 2.165 evaluated with 90-digit film matrices.
function absorbingFilms(api, mirrors) {
    const substrate = { n: 1, k: 0.1 };
    const film = { ...substrate, d: 100 };
    const bare = api.rta({ incident: 1, substrate, layers: mirrors }, 560);
    const layers = [...mirrors, film];
    const matched = api.rta({ incident: 1, substrate, layers }, 560);
    const expected = bare.T * Math.exp(-4 * Math.PI * film.k * film.d / 560);
    near(matched.T / expected, 1, 'mirror pair with a matched coherent absorbing film');
    for (const [part, target] of [[layers, 1.6495996463918496e-21], [[...layers, slab], 1.4508421723029046e-21]]) {
        near(api.rta(air(part), 560).T / target, 1, 'absorbing film after mirror pair');
        near(api.rta(air([...part].reverse()), 560).T / target, 1, 'absorbing film before mirror pair');
    }
}

// Returning irradiance is set by the rear reflection. In a gain medium
// the rear transmittance may exceed 1 - R.
function gain(api) {
    const active = { ...slab, k: -2e-5 };
    const rear = api.rta({ incident: slab.n, substrate: 1, layers: [active] }, lambda);
    const expected = 0.96 * rear.T / (1 - 0.04 * rear.R);
    const actual = api.rta(air([slab, active]), lambda);
    near(expected, 1.4612809960925133, 'gain slab behind a 4% face');
    near(actual.T, expected, 'amplifying rear assembly');
}

// Only the first block's reflected amplitude interferes with the incident
// wave in an absorbing ambient (Macleod §2.13, Eq. 2.163).
function absorbingIncident(api) {
    const incident = { n: 1.2, k: 0.04 };
    const films = [{ n: 2.1, k: 0.01, d: 73 }];
    const options = { angle: 61, pol: 's' };
    const front = api.rta({ incident, substrate: slab.n, layers: films }, lambda, options);
    const layers = [...films, slab, { n: 2.2, k: 0.01, d: 51 }];
    const { R, T, A } = api.rta({ incident, substrate: 1.3, layers }, lambda, options);
    assert.ok(Math.abs(front.R + front.T + front.A - 1) > 0.01);
    near(R + T + A, front.R + front.T + front.A, 'incident interference term');
}

// Two adjacent slabs and a third beyond a metal film. The first is dispersive.
const mask = [false, true, true, false, true, false];
function spaced(stack) {
    const [first, spacer, metal, last] = stack.layers;
    const layers = [first, { ...spacer, d: 2e6 }, glass, metal, { n: 1.7, k: 1e-5, d: 5e5 }, last];
    return { ...stack, layers };
}
const flagged = stack => ({
    ...stack, layers: stack.layers.map((layer, i) => ({ ...layer, incoherent: mask[i] })),
});

function spectrum(api, pol) {
    const stack = spaced(GRID_STACK);
    const options = { angle: Float64Array.from(ANGLES), pol };
    const grid = api.rtaSpectrumMixed(stack, mask, LAMBDAS, options);
    assert.deepEqual(grid, api.rtaSpectrum(flagged(stack), LAMBDAS, options));
    for (const [i, wavelength] of LAMBDAS.entries()) {
        const point = spaced(pointStack(i));
        const at = { angle: ANGLES[i], pol };
        const actual = api.rtaMixed(point, mask, wavelength, at);
        const expected = js.rta(flagged(point), wavelength, at);
        for (const key of ['R', 'T', 'A']) {
            assert.ok(grid[key] instanceof Float64Array);
            assert.equal(grid[key][i], actual[key], `${wavelength} nm ${pol} mixed spectrum ${key}`);
            near(grid[key][i], expected[key], `${wavelength} nm ${pol} spectrum ${key}`);
            near(actual[key], expected[key], `${wavelength} nm ${pol} point ${key}`);
        }
    }
}

function inactive(api) {
    const film = { n: 2.1, d: 100 };
    assert.deepEqual(api.rtaMixed(air([]), [], lambda), api.rta(air([]), lambda));
    assert.deepEqual(api.rtaMixed(air([film]), [false], lambda), api.rta(air([film]), lambda));
    assert.deepEqual(api.rta(air([{ ...film, incoherent: false }]), lambda), api.rta(air([film]), lambda));
    for (const d of [0, -20, NaN]) {
        const skipped = { ...slab, n: 3, d };
        const stack = air([film, skipped, film, slab]);
        assert.deepEqual(api.rtaSpectrum(stack, LAMBDAS), api.rtaSpectrum(air([film, film, slab]), LAMBDAS));
    }
}

function invalidMasks(api) {
    for (const incoherent of [1, 0, 'false', null, undefined, [true]]) {
        const stack = air([{ ...glass, incoherent }]);
        assert.throws(() => api.rta(stack, lambda), /incoherent must be a boolean/);
        assert.throws(() => api.rtaSpectrum(stack, LAMBDAS), /incoherent must be a boolean/);
    }
    for (const invalid of [null, 1, [], [true, false], [0], ['true'], Array(1), new Uint8Array([1])]) {
        assert.throws(() => api.rtaMixed(air([glass]), invalid, lambda), /booleans/);
        assert.throws(() => api.rtaSpectrumMixed(air([glass]), invalid, LAMBDAS), /booleans/);
    }
    for (const incoherent of [true, false]) {
        const stack = air([{ ...glass, incoherent }]);
        assert.throws(() => api.rtaMixed(stack, [true], lambda), /either layer flags or a separate mask/);
        assert.throws(() => api.rtaSpectrumMixed(stack, [false], LAMBDAS), /either layer flags or a separate mask/);
    }
}

function accessorLayers(api) {
    class Glass {
        n = 1.5;
        d = 1e6;
        get k() { return 1e-4; }
    }
    const plain = air([{ ...slab, k: 1e-4 }]);
    const layer = new Glass();
    const stack = Object.create({ incident: 1, substrate: 1 });
    stack.layers = [layer];
    assert.deepEqual(api.rtaMixed(air([layer]), [true], lambda), api.rta(plain, lambda));
    assert.deepEqual(api.rtaSpectrumMixed(stack, [true], LAMBDAS), api.rtaSpectrum(plain, LAMBDAS));
    const hidden = Object.defineProperties({}, { n: { value: 1.5 }, d: { value: 1e6 }, k: { value: 1e-4 } });
    assert.deepEqual(api.rtaMixed(air([hidden]), [true], lambda), api.rta(plain, lambda));
    const invalid = Object.assign(Object.create({ kappa: 0.1 }), glass);
    assert.throws(() => api.rtaMixed(air([invalid]), [true], lambda), /layer 0 has 'kappa'/);
    const unknown = Object.assign(Object.create({ bad: true }), air([layer]));
    assert.throws(() => api.rtaSpectrumMixed(unknown, [true], LAMBDAS), /stack has 'bad'/);
}

function coherentOnly(api) {
    const stack = air([slab]);
    for (const name of ['jacobian', 'hessian', 'phase', 'phaseJacobian', 'needleScan']) {
        const options = name === 'needleScan' ? { candidates: [1.5] } : {};
        assert.throws(() => api[name](stack, lambda, options), /incoherent/);
        assert.throws(() => api[name + 'Spectrum'](stack, LAMBDAS, options), /incoherent/);
    }
    assert.throws(() => api.monitorCurve(stack, lambda, { top: 1.6, thicknesses: [80] }), /incoherent/);
    assert.throws(() => api.depositionSpectra(stack, LAMBDAS), /incoherent/);
    assert.throws(() => api.growingStack(stack, LAMBDAS), /incoherent/);
    assert.throws(() => api.rtaSpectrumPolarized(stack, LAMBDAS, { pol: 's' }), /incoherent/);
}

function check(api, name) {
    for (const angle of [0, 45, 70]) plate(api, angle);
    coatedPlate(api);
    for (const pol of ['s', 'p']) {
        attenuation(api, pol);
        terminations(api, pol);
        criticalAngles(api, pol);
    }
    mirrors(api);
    gain(api);
    absorbingIncident(api);
    for (const pol of ['s', 'p', 'avg']) spectrum(api, pol);
    inactive(api);
    invalidMasks(api);
    accessorLayers(api);
    coherentOnly(api);
    console.log(`PASS : incoherent layers (${name})`);
}

check(js, 'JavaScript');
const wasm = new URL('../src/wasm/tmm_kernel.wasm', import.meta.url);
if (existsSync(wasm)) check(await js.instantiateTmmWasm(readFileSync(wasm)), 'WebAssembly');
else console.log('SKIP : src/wasm/tmm_kernel.wasm not built');
