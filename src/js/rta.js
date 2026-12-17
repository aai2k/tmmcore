/**
 * rta.js : reflectance, transmittance and absorptance of a stack, at one
 * wavelength and over a wavelength grid. Conventions are in primitives.js.
 */

import {
    cadd, csub, cmul, cdiv, cabs2, creal, matmul, cmatvec, rescaleMatrix, incidence, snellCosTheta,
    incidentCosTheta, layerLogScale, layerAdmittance, layerMatrix, substrateVector, transmittedFlux,
    layerAbsorptance,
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

const stackAt = (grid, i) => ({
    n0: grid.n0List[i], ns: grid.nsList[i], layers: layersAt(grid, i), incoherent: grid.incoherent,
});

/** R, T and A for one polarization, with one solve per wavelength. */
export function rtaSpectrumPolarizedKernel(grid, pol) {
    const nLam = grid.lambdas.length;
    const R = new Float64Array(nLam), T = new Float64Array(nLam), A = new Float64Array(nLam);
    for (let i = 0; i < nLam; i++) {
        const point = rtaKernel(grid.lambdas[i], thetaAt(grid.theta_deg, i), pol, stackAt(grid, i));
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
        const theta = thetaAt(grid.theta_deg, i);
        const stack = stackAt(grid, i);
        const s = rtaKernel(grid.lambdas[i], theta, 's', stack);
        // At zero incidence both admittances are n (Macleod, 5th ed., p. 339, Eqs. 9.5-9.7).
        const p = theta === 0 ? s : rtaKernel(grid.lambdas[i], theta, 'p', stack);
        out.Rs[i] = s.R; out.Ts[i] = s.T; out.As[i] = s.A;
        out.Rp[i] = p.R; out.Tp[i] = p.T; out.Ap[i] = p.A;
    }
    return out;
}
