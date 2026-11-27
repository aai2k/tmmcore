// Records what tmmcore's JavaScript computes for the thickness Jacobian, the
// thickness Hessian and the needle scan, on the stacks of its own test
// tests/derivatives_fd.mjs, into tests/data/derivatives.json. The
// Rust tests read that file, so they run without tmmcore.
//
//   node tools/reference/derivatives.mjs
//
// tmmcore is read from the folder above rust/, or from
// the folder in the TMMCORE_DIR environment variable. It is only read.
//
// The stacks are the ones that reach the overflow guards: an opaque metal, a
// lossless air gap past the critical angle, a deep Ge/ZnS stack where Ge absorbs,
// an air gap at its exact critical angle and an absorbing incident medium, with
// an ordinary dielectric stack beside them. Each is run at its angles in s and p.
//
// Files written:
//   derivatives.json   `points`: per stack, angle and polarization, the Jacobian,
//                      the Hessian and the needle scan at one wavelength;
//                      `grids`: the three grid kernels over a dispersive stack.

import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const REPO = resolve(HERE, '..', '..');
const TMMCORE = process.env.TMMCORE_DIR ?? resolve(REPO, '..');
const OUT = join(REPO, 'tests', 'data');

const load = file => import(pathToFileURL(join(TMMCORE, 'src', 'js', file)).href);
const {
    tmmThicknessJacobian, tmmThicknessHessian, tmmNeedleScan,
    jacobianSpectrumKernel, hessianSpectrumKernel, needleScanSpectrumKernel,
} = await load('derivatives.js');
const { snellCosTheta } = await load('primitives.js');
const version = JSON.parse(readFileSync(join(TMMCORE, 'package.json'), 'utf8')).version;

// ── The stacks of tests/derivatives_fd.mjs ───────────────────────────────────

const AIR = [1, 0];
const GLASS = [1.52, 0];
const H = [2.35, 0.0005];
const L = [1.46, 0];
const SIO2 = [1.46, 0];
// Al at 550 nm (Rakic): Im delta grows by 0.076 per nm at normal incidence, so
// 700 nm is just past the bound of 50 and 1500 nm far past it.
const AL = [0.96, 6.69];
// Ge and ZnS at 579 nm (Nunley; Querry), where Ge sits on its E1 absorption.
const GE = [5.564, 1.88];
const ZNS = [2.363, 0.001];

const mk = rows => rows.map(([n, d]) => ({ n, d }));

// From glass of index 2 the critical angle into air is 30 degrees. The double
// nearest 30 whose sine is exactly 1/2 puts cos(theta) exactly at zero in air.
const DENSE = [2, 0];
const CRITICAL = Array.from({ length: 2001 }, (_, i) => 30 + (i - 1000) * 2 ** -48).find(theta => {
    const rad = theta * Math.PI / 180;
    const c = snellCosTheta(DENSE, [Math.sin(rad), 0], AIR, [Math.cos(rad), 0]);
    return c[0] === 0 && c[1] === 0;
});

const CASES = [
    {
        name: 'dielectric AR', lambda: 550, angles: [0, 45], n0: AIR, ns: GLASS,
        layers: mk([[H, 110], [L, 95], [H, 60], [L, 130]]),
        candidates: [H, L], fracs: [0, 0.3, 1],
    },
    {
        name: 'Al 700 nm between SiO2', lambda: 550, angles: [0, 30], n0: AIR, ns: GLASS,
        layers: mk([[SIO2, 100], [AL, 700], [SIO2, 100]]),
        candidates: [SIO2, H], fracs: [0, 0.05, 0.3, 0.9, 1],
    },
    {
        name: 'Al 1500 nm between SiO2', lambda: 550, angles: [0], n0: AIR, ns: GLASS,
        layers: mk([[SIO2, 100], [AL, 1500], [SIO2, 100]]),
        candidates: [SIO2], fracs: [0.05, 0.3],
    },
    {
        name: 'k = 5 slab, 3 um and 12 um', lambda: 532, angles: [0], n0: AIR, ns: GLASS,
        layers: mk([[[1, 5], 3000], [L, 80], [[1, 5], 12000]]),
        candidates: [L], fracs: [0.5],
    },
    {
        // n0 sin(theta0) = 1.43 at 70 degrees, so the gap carries an evanescent
        // wave whose phase thickness is purely imaginary and about 116 over 10 um.
        name: 'air gap 10 um under a prism at 70 degrees', lambda: 550, angles: [70], n0: GLASS, ns: GLASS,
        layers: mk([[H, 80], [AIR, 10000], [L, 100]]),
        candidates: [H, L], fracs: [0.02, 0.5],
    },
    {
        // A quarter-wave long-wave stack for 10 um, ZnS outermost, 16 pairs.
        name: 'Ge/ZnS 16 pairs at 579 nm', lambda: 579.4, angles: [0], n0: AIR, ns: GE,
        layers: Array.from({ length: 32 }, (_, i) => (i % 2 ? { n: GE, d: 625 } : { n: ZNS, d: 1136 })),
        candidates: [ZNS, GE], fracs: [0.5],
    },
    {
        // The middle layer and the first candidate sit at the critical angle.
        name: 'air gap at its exact critical angle', lambda: 550, angles: [CRITICAL], n0: DENSE, ns: DENSE,
        layers: mk([[[1.5, 0], 90], [AIR, 120], [[1.5, 0], 70]]),
        candidates: [AIR, [1.5, 0]], fracs: [0, 0.3, 1],
    },
    {
        // A carries the mixed Poynting term here, so dA is not -(dR + dT).
        name: 'absorbing incident medium', lambda: 550, angles: [0, 50], n0: [1.5, 0.01], ns: GLASS,
        layers: mk([[H, 110], [AL, 18], [L, 95]]),
        candidates: [H, L], fracs: [0.5],
    },
];

// Every number has to survive JSON, so a NaN or an infinity stops the script.
const finite = (value, what) => {
    if (typeof value === 'number' && !Number.isFinite(value)) throw new Error(`${what} is ${value}`);
    return value;
};
const numbers = (list, what) => Array.from(list, (v, i) => finite(v, `${what}[${i}]`));

const pair = ([re, im]) => [re, im];
const triple = ({ dR, dT, dA }, what) => [finite(dR, what), finite(dT, what), finite(dA, what)];

const points = [];
for (const c of CASES) {
    for (const theta of c.angles) {
        for (const pol of ['s', 'p']) {
            const at = `${c.name} ${theta} ${pol}`;
            const args = [c.lambda, theta, pol, c.n0, c.ns, c.layers];
            const jac = tmmThicknessJacobian(...args);
            const hess = tmmThicknessHessian(...args);
            const scan = tmmNeedleScan(...args, c.candidates, c.fracs);
            points.push({
                name: at,
                wavelength_nm: c.lambda,
                angle_deg: theta,
                polarization: pol,
                incident: pair(c.n0),
                substrate: pair(c.ns),
                layers: c.layers.map(l => ({ index: pair(l.n), thickness_nm: l.d })),
                candidates: c.candidates.map(pair),
                fractions: c.fracs,
                jacobian: {
                    R: jac.R, T: jac.T, A: jac.A,
                    dR: numbers(jac.dRdd, at), dT: numbers(jac.dTdd, at), dA: numbers(jac.dAdd, at),
                },
                hessian: {
                    d2R: hess.d2Rdd.flatMap(row => numbers(row, at)),
                    d2T: hess.d2Tdd.flatMap(row => numbers(row, at)),
                    d2A: hess.d2Add.flatMap(row => numbers(row, at)),
                },
                needle: {
                    gaps: scan.gaps.map(row => row.map(entry => triple(entry, at))),
                    intra: scan.intra.map(layer => layer.map(f => f.perCand.map(entry => triple(entry, at)))),
                },
            });
        }
    }
}

// ── The grid kernels ─────────────────────────────────────────────────────────
// A dispersive stack with a metal, an angle per wavelength and a wavelength where
// the angle is past the critical angle of the air gap.

const GRID = [450, 520, 580, 640, 700, 760];
const cauchy = (A, B, C, k) => lambda => [A + B / lambda ** 2 + C / lambda ** 4, k];
const hi = cauchy(2.25, 2.4e4, 1.1e9, 0.0005);
const lo = cauchy(1.44, 3.6e3, 2.0e8, 0);
const glass = cauchy(1.5, 4.2e3, 0, 0);
const metal = lambda => [0.05 + 2.5e-4 * lambda, 1.5 + 3.5e-3 * lambda];
const over = f => GRID.map(f);
const stackRows = [[hi, 88], [metal, 22], [lo, 140], [hi, 70], [lo, 95]];
const grid = {
    lambdas: GRID,
    theta_deg: [0, 15, 30, 45, 60, 20],
    n0List: over(() => [1, 0]),
    nsList: over(glass),
    layerNK: stackRows.map(([f]) => over(f)),
    thick: stackRows.map(([, d]) => d),
};
const needles = {
    candNK: [over(hi), over(lo)],
    fracs: [0, 0.25, 1],
};
const grids = [];
for (const pol of ['s', 'p']) {
    const jac = jacobianSpectrumKernel(grid, pol);
    const hess = hessianSpectrumKernel(grid, pol);
    const scan = needleScanSpectrumKernel(grid, pol, needles);
    grids.push({
        polarization: pol,
        wavelengths_nm: GRID,
        angles_deg: grid.theta_deg,
        incident: grid.n0List.map(pair),
        substrate: grid.nsList.map(pair),
        layers: stackRows.map(([f, d]) => ({ index: over(f).map(pair), thickness_nm: d })),
        candidates: needles.candNK.map(row => row.map(pair)),
        fractions: needles.fracs,
        jacobian: {
            R: numbers(jac.R, 'grid R'), T: numbers(jac.T, 'grid T'), A: numbers(jac.A, 'grid A'),
            dR: numbers(jac.dRdd, 'grid dR'), dT: numbers(jac.dTdd, 'grid dT'), dA: numbers(jac.dAdd, 'grid dA'),
        },
        hessian: {
            d2R: numbers(hess.d2Rdd, 'grid d2R'), d2T: numbers(hess.d2Tdd, 'grid d2T'),
            d2A: numbers(hess.d2Add, 'grid d2A'),
        },
        // The kernel's layout: base nLam x 3, gaps nLam x (N + 1) x nCand x 3,
        // intra nLam x N x nFrac x nCand x 3, the innermost triple [dR, dT, dA].
        needle: {
            base: numbers(scan.base, 'grid base'),
            gaps: numbers(scan.gaps, 'grid gaps'),
            intra: numbers(scan.intra, 'grid intra'),
        },
    });
}

const source = `tmmcore ${version}, tools/reference/derivatives.mjs`;
mkdirSync(OUT, { recursive: true });
writeFileSync(join(OUT, 'derivatives.json'), JSON.stringify({ source, points, grids }));
console.log(`${source}: ${points.length} points, ${grids.length} grids`);
