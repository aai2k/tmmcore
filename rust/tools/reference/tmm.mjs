// Records what tmmcore's JavaScript computes for the cases of its own tests, and
// copies the Essential Macleod numbers its tests hold it to, into
// tests/data/. The Rust tests read these files, so they run
// without tmmcore.
//
//   node tools/reference/tmm.mjs
//
// tmmcore is read from the folder above rust/, or from
// the folder in the TMMCORE_DIR environment variable. It is only read.
//
// Files written:
//   tmmcore.json   one stack, one wavelength, one polarization: R, T, A and the
//                  complex r, t and incident admittance
//   spectra.json   dispersive stacks over a wavelength grid, R, T, A in s and p
//   macleod.json   Essential Macleod's R, T, A, substrate-side R, phases and
//                  delays (GD, GDD, TOD) for ten designs (tmmcore
//                  tests/macleod/*.json, trimmed)
//
// A thickness of NaN is written as null.

import { readFileSync, readdirSync, writeFileSync, mkdirSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const REPO = resolve(HERE, '..', '..');
const TMMCORE = process.env.TMMCORE_DIR ?? resolve(REPO, '..');
const OUT = join(REPO, 'tests', 'data');

const load = file => import(pathToFileURL(join(TMMCORE, 'src', 'js', file)).href);
const { tmm } = await load('rta.js');
const { snellCosTheta } = await load('primitives.js');
const { tmmCoefficientJets, omegaFromLambdaNm } = await load('phase.js');
const { jetConstant, wavelengthOmegaJet } = await load('jet.js');
const tmmcore = await load('index.js');
const version = JSON.parse(readFileSync(join(TMMCORE, 'package.json'), 'utf8')).version;

// ── Inputs of tmmcore's tests ────────────────────────────────────────────────

// tests/cases.mjs
const AIR = [1, 0], GLASS = [1.52, 0];
const H = [2.35, 0.0005], L = [1.46, 0], AG = [0.15, 3.2];
const STACKS = {
    'AR 4-layer': [[H, 110], [L, 95], [H, 60], [L, 130]],
    'Ag 7-layer': [[H, 88], [AG, 22], [L, 140], [H, 70], [AG, 15], [L, 210], [H, 55]],
    'QW 21-layer': Array.from({ length: 21 }, (_, i) => (i % 2 ? [L, 94.2] : [H, 58.5])),
    'opaque Ag': [[L, 120], [AG, 400], [H, 80]],
};
const LAMBDAS = [400, 550, 632.8, 1064];
const ANGLES = [0, 15, 45, 60];
const POLS = ['s', 'p'];

const layersOf = rows => rows.map(([n, d]) => ({ n, d }));

// ── One point ────────────────────────────────────────────────────────────────

const pair = ([re, im]) => [re, im];
const finitePair = z => (z.every(Number.isFinite) ? pair(z) : null);

// R, T, A from tmm(), and r, t and the incident admittance from the coefficient
// jets of the phase kernel (value of each jet), null where those are not finite.
function point(name, lambda, theta, pol, n0, ns, layers) {
    const { R, T, A } = tmm(lambda, theta, pol, n0, ns, layers);
    const jets = tmmCoefficientJets({
        wavelengthJet: wavelengthOmegaJet(lambda, omegaFromLambdaNm(lambda)),
        thetaDeg: theta,
        polarization: pol,
        incidentIndexJet: jetConstant(n0[0], n0[1]),
        substrateIndexJet: jetConstant(ns[0], ns[1]),
        layers: layers.map(l => ({ indexJet: jetConstant(l.n[0], l.n[1]), thicknessNm: l.d })),
    });
    const r = finitePair(jets.reflection[0]);
    const t = finitePair(jets.transmission[0]);
    return {
        name,
        wavelength_nm: lambda,
        angle_deg: theta,
        polarization: pol,
        incident: pair(n0),
        substrate: pair(ns),
        layers: layers.map(l => ({ index: pair(l.n), thickness_nm: Number.isNaN(l.d) ? null : l.d })),
        reflectance: R,
        transmittance: T,
        absorptance: A,
        r,
        t,
        t_log_scale: jets.transmissionLogScale,
        incident_admittance: finitePair(jets.incidentEta[0]),
    };
}

const cases = [];
const add = (...args) => cases.push(point(...args));

// tests/equivalence.mjs: four stacks, four wavelengths, four angles, s and p.
for (const [name, rows] of Object.entries(STACKS)) {
    for (const lambda of LAMBDAS) for (const theta of ANGLES) for (const pol of POLS) {
        add(`${name} ${lambda} nm ${theta} deg ${pol}`, lambda, theta, pol, AIR, GLASS, layersOf(rows));
    }
}

// tests/absorbing_incident.mjs: an absorbing incident medium at oblique incidence.
{
    const Hn = [2.3, 0], Ln = [1.46, 0];
    const quarter = Array.from({ length: 21 }, (_, i) => (i % 2 ? [Ln, 94.2] : [Hn, 58.5]));
    const stacks = {
        'AR 4-layer': [[Hn, 110], [Ln, 95], [Hn, 60], [Ln, 130]],
        'QW 21-layer': quarter,
        'silver in the stack': [[[2.3, 0.0005], 110], [Ln, 95], [[0.15, 3.2], 18], [Ln, 130], [Hn, 60]],
    };
    for (const [name, rows] of Object.entries(stacks)) {
        for (const k0 of [0, 1e-6, 1e-4, 1e-2]) for (const theta of [0, 30, 60]) for (const pol of POLS) {
            add(`incident k ${k0}, ${name} 550 nm ${theta} deg ${pol}`, 550, theta, pol,
                [1.5, k0], GLASS, layersOf(rows));
        }
    }
    add('lossless 21 layers, 505 nm, 60 deg, s, incident k 0.01', 505, 60, 's', [1.5, 0.01], GLASS, layersOf(quarter));
    // A bare interface into the conjugate index (Macleod Eq. 2.84).
    for (const [n, k] of [[1.5, 0.01], [1.5, 0.1], [2, 0.3]]) {
        add(`bare interface into the conjugate, n0 ${n} + ${k}i`, 550, 0, 's', [n, k], [n, -k], []);
    }
}

// tests/opaque_transmittance.mjs: layers past the opaque bound.
{
    const SIO2 = [1.46, 0], MGF2 = [1.38, 0], TIO2 = [2.35, 0.0005], AL = [0.96, 6.69];
    const runs = [
        ['SiO2 90 nm over Al 1000 nm', [550], [0, 30, 60], AIR, GLASS, [[SIO2, 90], [AL, 1000]]],
        ['Al 2500 nm', [550], [0, 45], AIR, GLASS, [[AL, 2500]]],
        ['air gap 10 um in glass', [450, 550], [45, 80], GLASS, GLASS, [[TIO2, 80], [AIR, 10000], [MGF2, 100]]],
        ['dielectric AR', [450, 550, 700], [0, 45], AIR, GLASS, [[TIO2, 110], [SIO2, 95], [TIO2, 60], [MGF2, 130]]],
    ];
    for (const [name, lambdas, angles, n0, ns, rows] of runs) {
        for (const lambda of lambdas) for (const theta of angles) for (const pol of POLS) {
            add(`${name} ${lambda} nm ${theta} deg ${pol}`, lambda, theta, pol, n0, ns, layersOf(rows));
        }
    }
}

// tests/edge_cases.mjs: grazing incidence, the critical angle, invalid thickness.
{
    const GRAZING = [89.9, 89.99999, 89.9999999, 90];
    const AIR_LAYER = [{ n: AIR, d: 50 }];
    for (const theta of GRAZING) for (const pol of POLS) {
        add(`bare interface ${theta} deg ${pol}`, 550, theta, pol, AIR, GLASS, []);
        add(`air layer under air ${theta} deg ${pol}`, 550, theta, pol, AIR, GLASS, AIR_LAYER);
    }

    // The double nearest 30 degrees whose sine puts cos(theta) exactly at zero in
    // a medium of index 1 below glass of index 2.
    const DENSE = [2, 0], RARE = [1, 0];
    const cosInRare = theta => {
        const rad = theta * Math.PI / 180;
        return snellCosTheta(DENSE, [Math.sin(rad), 0], RARE, [Math.cos(rad), 0]);
    };
    const ULP = 2 ** -48;
    const zeros = Array.from({ length: 2001 }, (_, i) => 30 + (i - 1000) * ULP)
        .filter(theta => cosInRare(theta).every(part => part === 0));
    const critical = zeros[0];
    const below = critical - ULP, above = zeros[zeros.length - 1] + ULP;
    const gap = [{ n: RARE, d: 120 }];
    for (const pol of POLS) {
        for (const [where, theta] of [['at', critical], ['one ulp below', below], ['one ulp above', above]]) {
            add(`air gap in glass, ${where} the critical angle, ${pol}`, 550, theta, pol, DENSE, DENSE, gap);
        }
        add(`critical substrate, bare, ${pol}`, 550, critical, pol, DENSE, RARE, []);
        add(`critical substrate, one layer, ${pol}`, 550, critical, pol, DENSE, RARE, [{ n: [1.5, 0], d: 90 }]);
        const stack = [{ n: [1.5, 0], d: 90 }, ...gap, { n: [1.5, 0], d: 70 }];
        add(`critical angle inside a stack, ${pol}`, 550, critical, pol, DENSE, DENSE, stack);
    }

    const Hn = [2.35, 0], Ln = [1.46, 0];
    for (const bad of [NaN, -25, 0]) for (const theta of [0, 40]) for (const pol of POLS) {
        add(`thickness ${bad} in the middle, ${theta} deg ${pol}`, 550, theta, pol, AIR, GLASS,
            [{ n: Hn, d: 110 }, { n: Ln, d: bad }, { n: Hn, d: 88 }]);
    }
}

// ── Spectra ──────────────────────────────────────────────────────────────────
// Indices that vary with wavelength, written here as plain functions: they are
// inputs of the test, not a claim about any material.

const cauchy = (A, B, C, k) => lambda => [A + B / lambda ** 2 + C / lambda ** 4, k];
const MATERIALS = {
    H: cauchy(2.25, 2.4e4, 1.1e9, 0.0005),
    L: cauchy(1.44, 3.6e3, 2.0e8, 0),
    M: cauchy(1.85, 1.2e4, 0, 0.02),
    metal: lambda => [0.05 + 2.5e-4 * lambda, 1.5 + 3.5e-3 * lambda],
    glass: cauchy(1.5, 4.2e3, 0, 0),
    air: () => [1, 0],
    cement: lambda => [1.55 + 5e3 / lambda ** 2, 2e-3],
};
const GRID = Array.from({ length: 61 }, (_, i) => 400 + 10 * i);
const over = name => GRID.map(MATERIALS[name]);

function spectrumCase(name, incident, substrate, rows, angle) {
    const stack = {
        incident: { n: over(incident).map(z => z[0]), k: over(incident).map(z => z[1]) },
        substrate: { n: over(substrate).map(z => z[0]), k: over(substrate).map(z => z[1]) },
        layers: rows.map(([material, d]) => ({
            n: over(material).map(z => z[0]), k: over(material).map(z => z[1]), d,
        })),
    };
    const result = {};
    for (const pol of POLS) {
        const rta = tmmcore.rtaSpectrum(stack, GRID, { angle, pol });
        result[pol] = {
            reflectance: Array.from(rta.R), transmittance: Array.from(rta.T), absorptance: Array.from(rta.A),
        };
    }
    return {
        name,
        wavelengths_nm: GRID,
        angles_deg: typeof angle === 'number' ? [angle] : angle,
        incident: over(incident),
        substrate: over(substrate),
        layers: rows.map(([material, d]) => ({ index: over(material), thickness_nm: d })),
        s: result.s,
        p: result.p,
    };
}

const ramp = GRID.map((_, i) => (60 * i) / (GRID.length - 1));
const spectra = [
    spectrumCase('4 layers, normal incidence', 'air', 'glass',
        [['H', 110], ['L', 95], ['H', 60], ['L', 130]], 0),
    spectrumCase('7 layers with a metal, 30 degrees', 'air', 'glass',
        [['H', 88], ['metal', 22], ['L', 140], ['H', 70], ['metal', 15], ['L', 210], ['H', 55]], 30),
    spectrumCase('21 layers, one angle per wavelength', 'air', 'glass',
        Array.from({ length: 21 }, (_, i) => (i % 2 ? ['L', 94.2] : ['H', 58.5])), ramp),
    spectrumCase('absorbing incident medium, 50 degrees', 'cement', 'glass',
        [['H', 110], ['L', 95], ['M', 45], ['L', 130]], 50),
    spectrumCase('a layer of no thickness', 'air', 'glass',
        [['H', 110], ['L', 0], ['H', 88]], 20),
];

// ── Essential Macleod ────────────────────────────────────────────────────────

const MACLEOD_DIR = join(TMMCORE, 'tests', 'macleod');
const KEEP = { R: 'reflectance', T: 'transmittance', A: 'absorptance', Rback: 'reflectance_from_substrate',
    rPhaseDeg: 'r_phase_deg', tPhaseDeg: 't_phase_deg',
    rGd: 'r_gd_fs', rGdd: 'r_gdd_fs2', rTod: 'r_tod_fs3',
    tGd: 't_gd_fs', tGdd: 't_gdd_fs2', tTod: 't_tod_fs3' };
const macleod = readdirSync(MACLEOD_DIR).filter(f => f.endsWith('.json')).sort().map(file => {
    const c = JSON.parse(readFileSync(join(MACLEOD_DIR, file), 'utf8'));
    const side = s => Object.fromEntries(Object.entries(KEEP).map(([from, to]) => [to, s[from]]));
    return {
        case: c.case,
        program: c.program,
        incident: c.incident.n,
        substrate: c.substrate.n,
        layers: c.layers.map(l => ({ index: l.n, thickness_nm: l.d })),
        scans: c.scans.map(s => ({ angle_deg: s.angle, wavelengths_nm: s.wavelengths, s: side(s.s), p: side(s.p) })),
    };
});

// ── Write ────────────────────────────────────────────────────────────────────

const source = `tmmcore ${version}, tools/reference/tmm.mjs`;
mkdirSync(OUT, { recursive: true });
const write = (file, body) => writeFileSync(join(OUT, file), JSON.stringify({ source, ...body }));
write('tmmcore.json', { cases });
write('spectra.json', { cases: spectra });
write('macleod.json', { designs: macleod });
console.log(`${source}: ${cases.length} points, ${spectra.length} spectra, ${macleod.length} Macleod designs`);
