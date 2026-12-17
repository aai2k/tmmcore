/**
 * Coherent amplitudes, interface admittances and electric fields.
 * Macleod, Thin-Film Optical Filters, 5th ed., pp. 40-43, Eqs. 2.106,
 * 2.111-2.117. The matrices use the conjugate convention of primitives.js.
 */

import {
    cabs2, cadd, cdiv, cmatvec, cmul, cscale, incidence, incidentCosTheta,
    layerAdmittance, layerLogScale, layerMatrix, rescaleMatrix, snellCosTheta, substrateVector,
} from './primitives.js';

export { coefficientsKernel } from './rta.js';

// Propagate the tangential [E, H] from the back face through d nm of a
// layer. The common real factor cancels from H/E but affects the field.
function through({ n, cosine, lambda, pol }, d, back) {
    const eh = cmatvec(layerMatrix(n, d, lambda, cosine, pol), back.eh);
    const excess = layerLogScale(n, d, lambda, cosine);
    return { eh, logScale: back.logScale + excess + rescaleMatrix([eh]) };
}

function boundaryFields(lambda, theta, pol, { n0, ns, layers }) {
    const { sinTheta0, cosTheta0 } = incidence(theta);
    const cosine = n => snellCosTheta(n0, sinTheta0, n, cosTheta0);
    const cosIncident = incidentCosTheta(n0, sinTheta0, cosTheta0);
    const incident = layerAdmittance(n0, cosIncident, pol);
    const present = layers.filter(({ d }) => d > 0)
        .map(({ n, d }) => ({ n, d, cosine: cosine(n), lambda, pol }));
    const fields = new Array(present.length + 1);
    fields[present.length] = { eh: substrateVector(ns, cosine(ns), pol), logScale: 0 };
    for (let k = present.length - 1; k >= 0; k--) {
        fields[k] = through(present[k], present[k].d, fields[k + 1]);
    }
    return { incident, cosIncident, invariant: n0[0] * sinTheta0[0], present, fields };
}

/** Surface admittance at each interface and the full, unclamped layer phases in radians. */
export function interfaceAdmittancesKernel(lambda, theta, pol, stack) {
    const { incident, present, fields } = boundaryFields(lambda, theta, pol, stack);
    const interfaces = fields.map(({ eh: [E, H] }) => cdiv(H, E));
    const layers = present.map(({ n, d, cosine }) => ({
        admittance: layerAdmittance(n, cosine, pol),
        phase: cmul(cmul(n, [(2 * Math.PI / lambda) * d, 0]), cosine),
    }));
    return { incident, substrate: interfaces.at(-1).slice(), interfaces, layers };
}

// Normalize to the complete incident electric field. For p the tangential
// component carries cos θ₀ (Macleod pp. 24-26, Eqs. 2.55-2.61 and
// pp. 45-46, Eqs. 2.123-2.125 and the transmission amplitude).
function normalization({ incident, cosIncident, invariant, fields }, pol) {
    const { eh: [B, C], logScale } = fields[0];
    const amplitude = cdiv(cscale(incident, 2), cadd(cmul(incident, B), C));
    return {
        scale: cabs2(amplitude) * (pol === 'p' ? cabs2(cosIncident) : 1),
        invariant: pol === 'p' ? invariant : 0,
        logScale,
    };
}

function storeField(out, i, { eh, logScale }, n, reference) {
    // Scale amplitudes before squaring to retain small fields behind opaque films.
    const factor = Math.exp(logScale - reference.logScale);
    const tangential = cscale(eh[0], factor);
    const t = cabs2(tangential);
    out.e2Tangential[i] = t * reference.scale;
    out.e2[i] = out.e2Tangential[i];
    if (reference.invariant === 0) return;
    // In p, H = n E and sin θ = q/n (Macleod p. 35, Eq. 2.88 and p. 43, Eq. 2.114).
    const normal = cmul(cdiv([reference.invariant, 0], cmul(n, n)), cscale(eh[1], factor));
    const u = cabs2(normal);
    out.e2Normal[i] = u * reference.scale;
    if (u === 0) return;
    // The polarization ellipse has a² + b² = t + u and a² - b² = |Et² + En²|.
    const sum = cadd(cmul(tangential, tangential), cmul(normal, normal));
    out.e2[i] = (t + u + Math.hypot(...sum)) / 2 * reference.scale;
}

/** Electric intensity relative to the incident beam, with one sample per shared interface. */
export function fieldProfileKernel(lambda, theta, pol, stack, pointsPerLayer) {
    const boundaries = boundaryFields(lambda, theta, pol, stack);
    const { present, fields } = boundaries;
    const reference = normalization(boundaries, pol);
    const intervals = Math.max(2, pointsPerLayer);
    const size = 1 + present.length * intervals;
    const out = {
        zNm: new Float64Array(size),
        e2: new Float64Array(size),
        e2Tangential: new Float64Array(size),
        e2Normal: new Float64Array(size),
        layerBoundsNm: new Float64Array(present.length + 1),
        layerCount: present.length,
    };
    if (!present.length) storeField(out, 0, fields[0], stack.ns, reference);
    for (const [k, layer] of present.entries()) {
        const back = fields[k + 1];
        const start = out.layerBoundsNm[k];
        out.layerBoundsNm[k + 1] = start + layer.d;
        // The normal component can jump. Keep the incident-side layer's value at a boundary.
        for (let p = k === 0 ? 0 : 1; p <= intervals; p++) {
            const i = k * intervals + p;
            const into = (p / intervals) * layer.d;
            const remaining = layer.d - into;
            const sample = remaining < 1e-10 ? back : through(layer, remaining, back);
            out.zNm[i] = start + into;
            storeField(out, i, sample, layer.n, reference);
        }
    }
    return out;
}
