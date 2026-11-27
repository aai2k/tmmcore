// Records what tmmcore's JavaScript phase kernel computes, into
// tests/data/phase.json. The Rust tests read that file, so they run
// without tmmcore.
//
//   node tools/reference/phase.mjs
//
// tmmcore is read from the folder above rust/, or from
// the folder in the TMMCORE_DIR environment variable. It is only read.
//
// One case is one stack at one wavelength, angle and polarization, with every
// index given as a jet [[re, im] x 4] in angular frequency (rad/fs): the phase,
// GD, GDD, TOD and |c|^2 of r and t, and the same with their derivatives with
// respect to every layer thickness. The stacks are those of tmmcore's
// tests/equivalence.mjs and derivatives_fd.mjs (Cauchy materials through the jet
// arithmetic, a zero and a negative layer, the stack that passes the rescale
// threshold, a stack embedded in a dispersive medium), then an absorbing
// incident medium and grazing incidence, which those files leave to
// absorbing_incident.mjs and edge_cases.mjs.
//
// A thickness of NaN is written as null, and a value that is not finite as null.

import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const REPO = resolve(HERE, '..', '..');
const TMMCORE = process.env.TMMCORE_DIR ?? resolve(REPO, '..');
const OUT = join(REPO, 'tests', 'data');

const load = file => import(pathToFileURL(join(TMMCORE, file)).href);
const { tmmPhaseDispersion, tmmPhaseThicknessJacobian, omegaFromLambdaNm } = await load('src/js/phase.js');
const { jetConstant, jetDivide, jetScale } = await load('src/js/jet.js');
const cases = await load('tests/cases.mjs');
const { cauchyJet, DISPERSIVE, PHASE_STACKS, OVERFLOW_STACK, PHASE_SUBSTRATE, LAMBDAS, ANGLES } = cases;
const version = JSON.parse(readFileSync(join(TMMCORE, 'package.json'), 'utf8')).version;

const number = x => (Number.isFinite(x) ? x : null);
const jet4 = jet => jet.map(([re, im]) => [re, im]);

function phaseOf(side) {
    if (!side) return null;
    return {
        phase_rad: number(side.phaseRad),
        phase_deg: number(side.phaseDeg),
        gd: number(side.gd),
        gdd: number(side.gdd),
        tod: number(side.tod),
        magnitude_squared: number(side.magnitudeSquared),
    };
}

function derivativesOf(side) {
    if (!side) return null;
    return {
        phase_deg: Array.from(side.dPhaseDeg, number),
        gd: Array.from(side.dGd, number),
        gdd: Array.from(side.dGdd, number),
        tod: Array.from(side.dTod, number),
        log_magnitude_squared: Array.from(side.dLogMagnitudeSquared, number),
    };
}

const POLARIZATIONS = ['s', 'p'];
const out = [];

// One case. `layers` is [{ nJet, d }], `sineJet` the incident sine as a jet or null.
function add(name, lambda, theta, pol, n0Jet, nsJet, layers, sineJet = null) {
    const options = sineJet ? { sinTheta0Jet: sineJet } : {};
    const plain = tmmPhaseDispersion(lambda, theta, pol, n0Jet, nsJet, layers, options);
    const jacobian = tmmPhaseThicknessJacobian(lambda, theta, pol, n0Jet, nsJet, layers, options);
    out.push({
        name,
        wavelength_nm: lambda,
        angle_deg: theta,
        polarization: pol,
        incident: jet4(n0Jet),
        substrate: jet4(nsJet),
        layers: layers.map(l => ({ index: jet4(l.nJet), thickness_nm: Number.isNaN(l.d) ? null : l.d })),
        incident_sine: sineJet ? jet4(sineJet) : null,
        r: phaseOf(plain.r),
        t: phaseOf(plain.t),
        jacobian_r: phaseOf(jacobian.r),
        jacobian_t: phaseOf(jacobian.t),
        derivatives_r: derivativesOf(jacobian.r),
        derivatives_t: derivativesOf(jacobian.t),
    });
}

// tests/equivalence.mjs: the dispersive stacks, four wavelengths, four angles, s
// and p, and each embedded in the dispersive substrate at a fixed external angle.
for (const [stackName, rows] of Object.entries(PHASE_STACKS)) {
    for (const lambda of LAMBDAS) {
        const omega = omegaFromLambdaNm(lambda);
        const layers = rows.map(([name, d]) => ({ nJet: cauchyJet(lambda, omega, DISPERSIVE[name]), d }));
        const n0Jet = jetConstant(1);
        const nsJet = cauchyJet(lambda, omega, PHASE_SUBSTRATE);
        for (const theta of ANGLES) for (const pol of POLARIZATIONS) {
            const at = `${stackName} ${lambda} nm ${theta} deg ${pol}`;
            add(at, lambda, theta, pol, n0Jet, nsJet, layers);
            const sine = jetDivide(jetScale(jetConstant(1), Math.sin(theta * Math.PI / 180)), nsJet);
            add(`${at}, embedded`, lambda, theta, pol, nsJet, n0Jet, layers, sine);
        }
    }
}

// tests/equivalence.mjs: the stack whose matrix product passes the rescale threshold.
{
    const lambda = 550, omega = omegaFromLambdaNm(lambda);
    const layers = OVERFLOW_STACK.map(([name, d]) => ({ nJet: cauchyJet(lambda, omega, DISPERSIVE[name]), d }));
    add('opaque layers past the rescale threshold', lambda, 0, 's',
        jetConstant(1), cauchyJet(lambda, omega, PHASE_SUBSTRATE), layers);
}

// tests/derivatives_fd.mjs: constant indices, a layer past the imaginary-phase bound
// and nine dielectric layers from an absorbing incident medium.
{
    const K = jetConstant(2.0, 0.6);
    const NINE = Array.from({ length: 9 }, (_, i) => ({
        nJet: jetConstant(i % 2 ? 1.4375 : 2.25), d: i % 2 ? 97.5 : 62.25,
    }));
    const clamped = [
        { nJet: jetConstant(2.35, 0.0005), d: 110 }, { nJet: K, d: 20000 }, { nJet: jetConstant(1.46), d: 90 },
    ];
    for (const lambda of [550, 1064]) for (const pol of POLARIZATIONS) {
        add(`one clamped layer ${lambda} nm 30 deg ${pol}`, lambda, 30, pol, jetConstant(1), jetConstant(1.52), clamped);
        for (const theta of [0, 60]) {
            add(`nine layers ${lambda} nm ${theta} deg ${pol}`, lambda, theta, pol,
                jetConstant(1), jetConstant(1.52), NINE);
        }
        add(`nine layers, absorbing incident, ${lambda} nm 60 deg ${pol}`, lambda, 60, pol,
            jetConstant(1.5, 0.015625), jetConstant(1.52), NINE);
    }
}

// tests/absorbing_incident.mjs: an absorbing incident medium at oblique incidence.
{
    const Hn = jetConstant(2.3), Ln = jetConstant(1.46);
    const stacks = {
        'AR 4-layer': [[Hn, 110], [Ln, 95], [Hn, 60], [Ln, 130]],
        'silver in the stack': [[jetConstant(2.3, 0.0005), 110], [Ln, 95], [jetConstant(0.15, 3.2), 18],
            [Ln, 130], [Hn, 60]],
    };
    for (const [name, rows] of Object.entries(stacks)) {
        const layers = rows.map(([nJet, d]) => ({ nJet, d }));
        for (const k0 of [1e-6, 1e-4, 1e-2]) for (const theta of [0, 30, 60]) for (const pol of POLARIZATIONS) {
            add(`incident k ${k0}, ${name} 550 nm ${theta} deg ${pol}`, 550, theta, pol,
                jetConstant(1.5, k0), jetConstant(1.52), layers);
        }
    }
    // An absorbing incident medium that disperses.
    const lambda = 550, omega = omegaFromLambdaNm(lambda);
    const layers = PHASE_STACKS['lossy 5-layer'].map(([name, d]) => ({ nJet: cauchyJet(lambda, omega, DISPERSIVE[name]), d }));
    for (const theta of [20, 55]) for (const pol of POLARIZATIONS) {
        add(`dispersive absorbing incident medium ${theta} deg ${pol}`, lambda, theta, pol,
            cauchyJet(lambda, omega, [1.5, 3000, 0, 0.003]), cauchyJet(lambda, omega, PHASE_SUBSTRATE), layers);
    }
}

// tests/edge_cases.mjs: grazing incidence, where cos(theta) in a layer of the
// incident index keeps its value only through the second form of Snell's law.
{
    const AIR = jetConstant(1), GLASS = jetConstant(1.52);
    for (const theta of [89.9, 89.99999, 89.9999999]) for (const pol of POLARIZATIONS) {
        add(`bare interface ${theta} deg ${pol}`, 550, theta, pol, AIR, GLASS, []);
        add(`air layer under air ${theta} deg ${pol}`, 550, theta, pol, AIR, GLASS, [{ nJet: AIR, d: 50 }]);
    }
    // A NaN thickness is absent in the point evaluation and has zero derivatives.
    const H = jetConstant(2.35), L = jetConstant(1.46);
    for (const bad of [NaN, -25, 0]) for (const pol of POLARIZATIONS) {
        add(`thickness ${bad} in the middle, ${pol}`, 550, 40, pol, AIR, GLASS,
            [{ nJet: H, d: 110 }, { nJet: L, d: bad }, { nJet: H, d: 88 }]);
    }
}

mkdirSync(OUT, { recursive: true });
const source = `tmmcore ${version}, tools/reference/phase.mjs`;
writeFileSync(join(OUT, 'phase.json'), JSON.stringify({ source, cases: out }));
console.log(`${source}: ${out.length} cases`);
