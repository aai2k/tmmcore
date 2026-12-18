/** Coherent JavaScript spectra and their independent point solves, bit for bit. */
import { rta, rtaSpectrum, rtaSpectrumPolarized } from '../src/js/index.js';
import { counts, sameBits } from './design.mjs';

const wavelengths = Float64Array.of(400, 450, 510, 550, 630, 740, 800);
const critical = Math.asin(0.5) * 180 / Math.PI;
const angles = Float64Array.of(-0, -23, critical, 37, 65, 89.9999999, 90);

function check(name, stack, angle) {
    const both = rtaSpectrum(stack, wavelengths, { angle });
    for (const pol of ['s', 'p']) {
        const single = rtaSpectrumPolarized(stack, wavelengths, { angle, pol });
        for (const [i, lambda] of wavelengths.entries()) {
            const at = x => ArrayBuffer.isView(x) ? x[i] : x;
            const layers = stack.layers.map(({ n, k, d }) => ({ n: at(n), k: at(k), d }));
            const expected = rta({ ...stack, layers }, lambda, { angle: at(angle), pol });
            for (const key of ['R', 'T', 'A']) {
                const label = `${name}, ${lambda} nm, ${at(angle)}°, ${key}${pol}`;
                sameBits(both[key + pol][i], expected[key], `both, ${label}`);
                sameBits(single[key][i], expected[key], `single, ${label}`);
            }
        }
    }
}

const high = { n: wavelengths.map(w => 2.2 + 40000 / (w * w)), d: 60 };
const low = { n: 1.45, k: -0, d: 95 };
const mirror = Array.from({ length: 21 }, (_, i) => i % 2 ? low : high);
check('transparent mirror', { incident: 1, substrate: 1.52, layers: mirror }, 53);
check('grazing and absorbing incident medium', {
    incident: { n: 1.45, k: 0.01 }, substrate: 1.52, layers: mirror,
}, angles);
check('critical and evanescent film', {
    incident: 2, substrate: 2, layers: [high, { n: 1, d: 5000 }, low],
}, angles);
const lossy = { ...high, k: Float64Array.of(0.0005, 0.1, 0.02, 0, -0, 3, 1e-12) };
const silver = { n: 0.14, k: wavelengths.map(w => 3.2 + 0.004 * w), d: 18 };
const absorbing = { incident: 1, substrate: 1.52, layers: [lossy, low, silver, low, lossy] };
check('absorbing entrance film and silver at normal incidence', absorbing, 0);
check('absorbing entrance film and silver at oblique incidence', absorbing, 45);
check('critical or evanescent gap between absorbing films', {
    incident: 2, substrate: 1.5, layers: [lossy, { n: 1, d: 120 }, silver, high],
}, angles);
check('weakly absorbing film near grazing incidence', {
    incident: 1.5, substrate: 1, layers: [high, { n: 1.5, k: 1e-14, d: 260 }, low],
}, angles);
check('critical substrate and absent films', {
    incident: 2, substrate: 1, layers: [high, ...[0, NaN, -3].map(d => ({ n: 1, d }))],
}, angles);
check('transparent and opaque films with matrix rescaling', {
    incident: 1, substrate: { n: 1.52, k: 1e-6 },
    layers: Array.from({ length: 12 }, (_, i) => i % 2 ? low
        : { n: 2, k: Float64Array.of(0, 1, 0, 0.9, 1e-7, 0.05, 0), d: 5000 }),
}, angles);

console.log(`PASS : JavaScript coherent spectra, ${counts.values} exact comparisons`);
