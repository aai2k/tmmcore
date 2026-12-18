/**
 * rta.js : reflectance, transmittance and absorptance of a stack, at one
 * wavelength and over a wavelength grid. Conventions are in primitives.js.
 */

import {
    cadd, csub, cmul, cdiv, cabs2, creal, matmul, cmatvec, rescaleMatrix, incidence, snellCosTheta,
    incidentCosTheta, layerLogScale, layerAdmittance, layerMatrix, substrateVector, transmittedFlux,
    layerAbsorptance, layerPhase, matrixFromTrig, atCriticalAngle,
} from './primitives.js';
import { checkLayerKeys, thetaAt, layersAt } from './stack.js';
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

// Macleod, 5th ed., p. 36, Eq. 2.96. For a propagating wave in a transparent
// film, retain the order of cdiv and both roots of csqrt for point-call rounding.
// Leave the grazing correction and evanescent waves to snellCosTheta.
function layerCosines(n0, sinTheta0, cosTheta0) {
    const transverse = n0[0] * sinTheta0[0];
    const nr2 = n0[0] * n0[0];
    const nc = n0[0] * cosTheta0[0];
    const room = nr2 - 2 * (nc * nc);
    return n => {
        const n2 = n[0] * n[0];
        if (n[1] === 0 && Math.abs(n2 - nr2) >= room) {
            const sin = transverse * n[0] / n2;
            const x = 1 - sin * sin;
            if (x > 0) return [Math.sqrt(Math.sqrt(x * x)), 0];
        }
        return snellCosTheta(n0, sinTheta0, n, cosTheta0);
    };
}

function product(pol) {
    return { pol, M: [[[1, 0], [0, 0]], [[0, 0], [1, 0]]], logScale: 0 };
}

// The two polarizations share the phase thickness but have different
// admittances (Macleod, 5th ed., pp. 337-339, Eqs. 9.2, 9.5).
function appendLayer(products, n, d, lambda, cosTheta) {
    if (atCriticalAngle(cosTheta)) {
        for (const side of products) {
            side.M = matmul(side.M, layerMatrix(n, d, lambda, cosTheta, side.pol));
            side.logScale += rescaleMatrix(side.M);
        }
        return;
    }
    const { delta, excess } = layerPhase(n, d, lambda, cosTheta);
    const cos = Math.cos(delta[0]), sin = Math.sin(delta[0]);
    const ch = delta[1] === 0 ? 1 : Math.cosh(delta[1]);
    const sh = delta[1] === 0 ? delta[1] : Math.sinh(delta[1]);
    const cosD = [cos * ch, -sin * sh], sinD = [sin * ch, cos * sh];
    for (const side of products) {
        const eta = layerAdmittance(n, cosTheta, side.pol);
        side.M = matmul(side.M, matrixFromTrig(cosD, sinD, eta));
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

function spectrumPoint(grid, i, pol) {
    const theta = thetaAt(grid.theta_deg, i);
    if (grid.incoherent) return scalarPoint(grid, i, theta, pol);
    const n0 = grid.n0List[i], ns = grid.nsList[i];
    const { sinTheta0, cosTheta0 } = incidence(theta);
    const cosine = layerCosines(n0, sinTheta0, cosTheta0);
    const products = [product(pol ?? 's')];
    // At zero incidence both admittances are n (Macleod, 5th ed., p. 339, Eqs. 9.5-9.7).
    if (!pol && theta !== 0) products.push(product('p'));
    for (let k = 0; k < grid.thick.length; k++) {
        const d = grid.thick[k];
        if (!(d > 0)) continue;
        const n = grid.layerNK[k][i];
        const cosTheta = cosine(n);
        appendLayer(products, n, d, grid.lambdas[i], cosTheta);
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
    const R = new Float64Array(nLam), T = new Float64Array(nLam), A = new Float64Array(nLam);
    for (let i = 0; i < nLam; i++) {
        const [point] = spectrumPoint(grid, i, pol);
        R[i] = point.R; T[i] = point.T; A[i] = point.A;
    }
    return { R, T, A };
}

/** R, T and A in s and p at every wavelength: { Rs, Ts, As, Rp, Tp, Ap }. */
export function rtaSpectrumKernel(grid) {
    const nLam = grid.lambdas.length;
    const out = {};
    for (const key of ['Rs', 'Ts', 'As', 'Rp', 'Tp', 'Ap']) out[key] = new Float64Array(nLam);
    for (let i = 0; i < nLam; i++) {
        const [s, p] = spectrumPoint(grid, i);
        out.Rs[i] = s.R; out.Ts[i] = s.T; out.As[i] = s.A;
        out.Rp[i] = p.R; out.Tp[i] = p.T; out.Ap[i] = p.A;
    }
    return out;
}
