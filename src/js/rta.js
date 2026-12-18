/**
 * rta.js : reflectance, transmittance and absorptance of a stack, at one
 * wavelength and over a wavelength grid. Conventions are in primitives.js.
 */

import {
    cadd, csub, cmul, cdiv, cabs2, creal, matmul, cmatvec, rescaleMatrix, incidence, snellCosTheta,
    incidentCosTheta, layerLogScale, layerAdmittance, layerMatrix, substrateVector, transmittedFlux,
    layerAbsorptance, cmulInto, cdivInto, phaseInto, atCriticalAngle,
} from './primitives.js';
import { checkLayerKeys, thetaAt, layersAt, gridFromChecked } from './stack.js';
import { mixedPower } from './incoherent.js';

// ── Core TMM for one wavelength ───────────────────────────────────────────────

/**
 * @param {number}   lambda_nm  wavelength in nm
 * @param {number}   theta_deg  angle of incidence in degrees
 * @param {string}   pol        's' or 'p'
 * @param {[number,number]} n0  complex n of incident medium
 * @param {[number,number]} ns  complex n of substrate (exit medium)
 * @param {{ n:[number,number], d:number }[]} layers  each layer { n: [re,im], d: thickness_nm }
 * @returns {{ R:number, T:number, A:number }}
 */
export function tmm(lambda_nm, theta_deg, pol, n0, ns, layers) {
    checkLayerKeys(layers, 'n', 'd');
    return rtaKernel(lambda_nm, theta_deg, pol, { n0, ns, layers });
}

/** Power for a checked stack. Only the first block's reflection interferes with the incident wave. */
export function rtaKernel(lambda_nm, theta_deg, pol, stack) {
    const { sinTheta0, cosTheta0 } = incidence(theta_deg);
    const ray = { lambda_nm, pol, n0: stack.n0, sinTheta0, cosTheta0 };
    const result = stack.incoherent
        ? mixedPower(ray, stack, coherentBlock)
        : coherentBlock(ray, stack.n0, stack.ns, stack.layers);
    return powers(result);
}

function powers({ R, T, eta0, r }) {
    const A = Math.max(0, layerAbsorptance(R, T, eta0, r));
    return { R, T, A };
}

// Retain the attenuation removed from both individual layers and the
// matrix product so t keeps its phase even when the true amplitude underflows.
export function coefficientsKernel(lambda_nm, theta_deg, pol, { n0, ns, layers }) {
    const ray = { lambda_nm, pol, n0, ...incidence(theta_deg) };
    const block = coherentBlock(ray, n0, ns, layers);
    return {
        reflection: block.r,
        transmission: block.t,
        transmissionLogScale: block.logScale,
        incidentAdmittance: block.eta0,
        rta: powers(block),
    };
}

// Each block, even on a reverse pass, shares the original stack's real
// transverse wavevector Re(n0) sinθ0 (Macleod 5th ed., p. 339, Eq. 9.5).
function coherentBlock({ lambda_nm, pol, n0, sinTheta0, cosTheta0 }, incident, ns, layers, cosExit) {
    const cosIncident = incident === n0
        ? incidentCosTheta(n0, sinTheta0, cosTheta0)
        : snellCosTheta(n0, sinTheta0, incident, cosTheta0);
    const eta0 = layerAdmittance(incident, cosIncident, pol);

    // [1, ηs], or [0, 1] at the substrate's critical angle in p
    const substrate = substrateVector(ns, cosExit ?? snellCosTheta(n0, sinTheta0, ns, cosTheta0), pol);

    // Build total transfer matrix M = M1 × M2 × ... × MN
    let M = [[  [1, 0], [0, 0]  ], [  [0, 0], [1, 0]  ]]; // identity
    let logScale = 0;

    for (const { n, d } of layers) {
        // Not positive, NaN included: the layer is absent.
        if (!(d > 0)) continue;
        const cosThetaJ = snellCosTheta(n0, sinTheta0, n, cosTheta0);
        const Mj = layerMatrix(n, d, lambda_nm, cosThetaJ, pol);
        M = matmul(M, Mj);
        logScale += layerLogScale(n, d, lambda_nm, cosThetaJ) + rescaleMatrix(M);
    }

    return finish(M, logScale, eta0, substrate);
}

function finish(M, logScale, eta0, substrate) {
    // [B, C]^T = M × substrate
    const [B, C] = cmatvec(M, substrate);

    // r = (η0 B - C) / (η0 B + C)
    const eta0B = cmul(eta0, B);
    const r = cdiv(csub(eta0B, C), cadd(eta0B, C));

    // t = 2 η0 bs / (η0 B + C)
    const t = cmul(cdiv(cmul([2, 0], eta0), cadd(eta0B, C)), substrate[0]);

    const R = cabs2(r);

    // T = Re(etaS) / Re(eta0) * |t|²
    const T = Math.max(0, transmittedFlux(substrate) / creal(eta0) * cabs2(t) * Math.exp(-2 * logScale));

    return { R, T, eta0, r, t, logScale };
}

// ── Over a wavelength grid ───────────────────────────────────────────────────

// Macleod, 5th ed., p. 36, Eq. 2.96. The transverse wavevector is real
// even in a lossy ambient. Retain the operation order of snellCosTheta and
// csqrt, including atan2 on the negative real axis for evanescent waves.
function layerCosines(n0, sinTheta0, cosTheta0) {
    const transverse = cmul([n0[0], 0], sinTheta0);
    const nr2 = n0[0] * n0[0];
    const nc = n0[0] * cosTheta0[0];
    const room = nr2 - 2 * (nc * nc);
    const z = [0, 0];
    return n => {
        if (room > 0 && Math.abs(cabs2(n) - nr2) < room) {
            return snellCosTheta(n0, sinTheta0, n, cosTheta0);
        }
        cdivInto(z, transverse, n);
        cmulInto(z, z, z);
        const x = 1 - z[0], y = 0 - z[1];
        const r = Math.sqrt(Math.sqrt(x * x + y * y));
        if (x > 0 && y === 0) {
            z[0] = r;
            z[1] = y;
        } else {
            const arg = Math.atan2(y, x) / 2;
            z[0] = r * Math.cos(arg);
            z[1] = r * Math.sin(arg);
        }
        return z;
    };
}

function product(pol) {
    return { pol, M: [[[1, 0], [0, 0]], [[0, 0], [1, 0]]], logScale: 0 };
}

// Right-multiply a row by the film matrix [[a,b],[c,a]], with the same
// grouping as matmul. Macleod, 5th ed., p. 42, Eqs. 2.111 and 2.113.
function multiplyRow(row, a, b, c) {
    const left = row[0], right = row[1];
    const xr = left[0], xi = left[1], yr = right[0], yi = right[1];
    left[0] = (xr * a[0] - xi * a[1]) + (yr * c[0] - yi * c[1]);
    left[1] = (xr * a[1] + xi * a[0]) + (yr * c[1] + yi * c[0]);
    right[0] = (xr * b[0] - xi * b[1]) + (yr * a[0] - yi * a[1]);
    right[1] = (xr * b[1] + xi * b[0]) + (yr * a[1] + yi * a[0]);
}

const minusI = [0, -1];

// Each spectrum reuses six complex buffers. They hold one film at a time
// and never alias the stack or either polarization's accumulated product.
function filmBuffers() {
    return { delta: [0, 0], cosine: [0, 0], sine: [0, 0], eta: [0, 0], upper: [0, 0], lower: [0, 0] };
}

// The two polarizations share the phase thickness but have different
// admittances (Macleod, 5th ed., pp. 337-339, Eqs. 9.2, 9.5-9.7).
function appendLayer(ray, n, d, cosTheta) {
    const { products, lambda, k0, film } = ray;
    const { delta, cosine, sine, eta, upper, lower } = film;
    if (atCriticalAngle(cosTheta)) {
        for (const side of products) {
            side.M = matmul(side.M, layerMatrix(n, d, lambda, cosTheta, side.pol));
            side.logScale += rescaleMatrix(side.M);
        }
        return;
    }
    const excess = phaseInto(delta, n, k0 * d, cosTheta);
    const cos = Math.cos(delta[0]), sin = Math.sin(delta[0]);
    const ch = delta[1] === 0 ? 1 : Math.cosh(delta[1]);
    const sh = delta[1] === 0 ? delta[1] : Math.sinh(delta[1]);
    cosine[0] = cos * ch;
    cosine[1] = -sin * sh;
    sine[0] = sin * ch;
    sine[1] = cos * sh;
    for (const side of products) {
        if (side.pol === 's') cmulInto(eta, n, cosTheta);
        else cdivInto(eta, n, cosTheta);
        cdivInto(upper, sine, eta);
        cmulInto(upper, minusI, upper);
        cmulInto(lower, eta, sine);
        cmulInto(lower, minusI, lower);
        multiplyRow(side.M[0], cosine, upper, lower);
        multiplyRow(side.M[1], cosine, upper, lower);
        side.logScale += excess + rescaleMatrix(side.M);
    }
}

function scalarPoint(grid, i, theta, pol) {
    const stack = {
        n0: grid.n0List[i], ns: grid.nsList[i], layers: layersAt(grid, i), incoherent: grid.incoherent,
    };
    const first = rtaKernel(grid.lambdas[i], theta, pol ?? 's', stack);
    return [first, pol || theta === 0 ? first : rtaKernel(grid.lambdas[i], theta, 'p', stack)];
}

function spectrumPoint(grid, i, film, pol) {
    const theta = thetaAt(grid.theta_deg, i);
    if (grid.incoherent) return scalarPoint(grid, i, theta, pol);
    const n0 = grid.n0List[i], ns = grid.nsList[i];
    const { sinTheta0, cosTheta0 } = incidence(theta);
    const cosine = layerCosines(n0, sinTheta0, cosTheta0);
    const products = [product(pol ?? 's')];
    // At zero incidence both admittances are n (Macleod, 5th ed., p. 339, Eqs. 9.5-9.7).
    if (!pol && theta !== 0) products.push(product('p'));
    const lambda = grid.lambdas[i];
    const ray = { products, lambda, k0: 2 * Math.PI / lambda, film };
    for (let k = 0; k < grid.thick.length; k++) {
        const d = grid.thick[k];
        if (!(d > 0)) continue;
        const n = grid.layerNK[k][i];
        appendLayer(ray, n, d, cosine(n));
    }
    const cosIncident = incidentCosTheta(n0, sinTheta0, cosTheta0);
    const cosExit = snellCosTheta(n0, sinTheta0, ns, cosTheta0);
    const result = side => powers(finish(side.M, side.logScale,
        layerAdmittance(n0, cosIncident, side.pol), substrateVector(ns, cosExit, side.pol)));
    const one = result(products[0]);
    return [one, products.length === 2 ? result(products[1]) : one];
}

/** R, T and A for one polarization, with one solve per wavelength. */
export function rtaSpectrumPolarizedKernel(grid, pol) {
    const nLam = grid.lambdas.length;
    const film = filmBuffers();
    const R = new Float64Array(nLam), T = new Float64Array(nLam), A = new Float64Array(nLam);
    for (let i = 0; i < nLam; i++) {
        const [point] = spectrumPoint(grid, i, film, pol);
        R[i] = point.R; T[i] = point.T; A[i] = point.A;
    }
    return { R, T, A };
}

/** R, T and A in s and p at every wavelength: { Rs, Ts, As, Rp, Tp, Ap }. */
export function rtaSpectrumKernel(grid) {
    const nLam = grid.lambdas.length;
    const film = filmBuffers();
    const out = {};
    for (const key of ['Rs', 'Ts', 'As', 'Rp', 'Tp', 'Ap']) out[key] = new Float64Array(nLam);
    for (let i = 0; i < nLam; i++) {
        const [s, p] = spectrumPoint(grid, i, film);
        out.Rs[i] = s.R; out.Ts[i] = s.T; out.As[i] = s.A;
        out.Rp[i] = p.R; out.Tp[i] = p.T; out.Ap[i] = p.A;
    }
    return out;
}

// Keep all the flags in the snapshot. Only positive-thickness spacers
// split the film stack in a particular evaluation.
function activeMask(flags, thick) {
    if (!flags) return;
    let active;
    for (let i = 0; i < flags.length; ++i) {
        if (flags[i] && thick[i] > 0) {
            active ??= new Float64Array(flags.length);
            active[i] = 1;
        }
    }
    return active;
}

export function prepareRtaSpectrumKernel(grid) {
    const fixed = gridFromChecked(grid, grid.lambdas.length);
    const { lambdas, theta_deg } = grid;
    return {
        evaluate(thick) {
            const incoherent = activeMask(fixed.incoherent, thick);
            return rtaSpectrumKernel({ ...fixed, lambdas, theta_deg, thick, incoherent });
        },
    };
}
