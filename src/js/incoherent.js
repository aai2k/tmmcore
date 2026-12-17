/**
 * Power addition for parallel thick layers. Macleod, Thin-Film Optical
 * Filters, 5th ed., §2.14, pp. 60-63, Eqs. 2.165, 2.168-2.169.
 * The two directions have their own transmittances for absorbing media
 * (Byrnes, arXiv:1603.02720, p. 12, Eqs. 25-30).
 */

import {
    cabs2, cadd, cmatvec, cmul, incidentCosTheta, layerLogScale, layerMatrix,
    snellCosTheta, substrateVector, transmittedFlux,
} from './primitives.js';

// Subtracting two numbers near one loses at least seven significant digits here.
const CANCELLATION_THRESHOLD = 1e-7;

// Compare the real invariant before rounding the cosine (Macleod p. 339,
// Eq. 9.5). At matched grazing incidence the direct cosine still carries
// the angle even when the sine has rounded to one. Allow the last bit of
// the invariant to round down at critical incidence, as for sin(30°).
function slabCosine({ n0, sinTheta0, cosTheta0 }, n) {
    const a = Math.abs(n0[0] * sinTheta0[0]);
    if (n[1] === 0 && n[0] !== n0[0]) {
        if (n[0] < a) return [0, Math.sqrt((a - n[0]) * (a + n[0])) / n[0]];
        if (n[0] - a <= Number.EPSILON * n[0]) return [0, 0];
    }
    return snellCosTheta(n0, sinTheta0, n, cosTheta0);
}

// Log of the single-pass irradiance fraction (Byrnes Eq. 26). An
// evanescent wave alone carries no normal power through a clear spacer.
function slabLogPass(lambda_nm, { n, d }, cos) {
    if (n[1] === 0) return cos[1] !== 0 || cos[0] === 0 ? -Infinity : 0;
    return -4 * Math.PI * cmul(n, cos)[1] * d / lambda_nm;
}

// Macleod p. 44, Eq. 2.120. Carry the normal flux through the clear films
// of a mirror. Recomputing it from the nearly cancelling field products
// at the entrance can lose all its significant digits.
function entranceFlux({ lambda_nm, pol, n0, sinTheta0, cosTheta0 }, right, films, { eta0, E }) {
    let field = substrateVector(right.n, right.cos, pol);
    let flux = transmittedFlux(field);
    for (let i = films.length - 1; i >= 0; i--) {
        const { n, d } = films[i];
        if (!(d > 0)) continue;
        const cos = snellCosTheta(n0, sinTheta0, n, cosTheta0);
        const [B, C] = cmatvec(layerMatrix(n, d, lambda_nm, cos, pol), field);
        const scale = Math.max(Math.abs(B[0]), Math.abs(B[1]), Math.abs(C[0]), Math.abs(C[1]));
        if (!(scale > 0 && Number.isFinite(scale))) return E;
        field = [[B[0] / scale, B[1] / scale], [C[0] / scale, C[1] / scale]];
        // A thick evanescent film can also have a scale removed by layerMatrix.
        flux = n[1] === 0
            ? flux * Math.exp(-2 * layerLogScale(n, d, lambda_nm, cos)) / (scale * scale)
            : transmittedFlux(field);
    }
    // 1 - R needs Re(eta0 B conj(C)), including the imaginary admittance
    // term when the incident medium absorbs.
    const [B, C] = field;
    const imaginary = B[1] * C[0] - B[0] * C[1];
    const admitted = 4 * (eta0[0] * flux - eta0[1] * imaginary) / cabs2(cadd(cmul(eta0, B), C));
    return Number.isFinite(admitted) ? admitted : E;
}

// Carry E = 1 - R separately when the reflection rounds to one. For a
// lossless coating illuminated from a transparent medium E = T, even when
// the exit medium absorbs (Macleod p. 61, Eq. 2.166).
function blockPower(ray, left, right, films, solve) {
    const power = solve(ray, left.n, right.n, films, right.cos);
    const clear = left.n[1] === 0;
    power.byTransmission = clear && films.every(({ n, d }) => !(d > 0) || n[1] === 0);
    power.E = power.byTransmission ? power.T : 1 - power.R;
    if (!power.byTransmission && Math.abs(power.E) < CANCELLATION_THRESHOLD) {
        power.E = entranceFlux(ray, right, films, power);
    }
    return power;
}

// The rear reflection crosses the spacer twice, the transmission once.
// Near perfect reflection use 1 - Rb R = (1 - Rb) + Rb E, where E
// includes the round-trip loss even if the pass rounded to one.
function prepend({ front, back, pass, logPass, transparent }, rear) {
    const roundTrip = pass * pass;
    const R = roundTrip * rear.R;
    const T = pass * rear.T;
    if (R === 0) {
        front.T *= T;
        return front;
    }
    let denominator = 1 - back.R * R;
    if (transparent || Math.abs(denominator) < CANCELLATION_THRESHOLD) {
        const E = transparent ? rear.E : -Math.expm1(2 * logPass) + roundTrip * rear.E;
        denominator = back.E + back.R * E;
    }
    if (denominator <= 0) {
        front.T = 0;
        return front;
    }
    const forward = front.T / denominator;
    const returned = forward * R * back.T;
    front.R += returned;
    front.T = forward * T;
    if (!front.byTransmission) front.E -= returned;
    else if (transparent) front.E = forward * rear.E;
    else front.E *= 1 - R * back.T / denominator;
    return front;
}

/** Split at positive-thickness incoherent layers and add power from the back. */
export function mixedPower(ray, { n0, ns, layers, incoherent }, solve) {
    const blocks = [];
    let left = { n: n0, cos: incidentCosTheta(n0, ray.sinTheta0, ray.cosTheta0) };
    let start = 0, rear;
    for (let i = 0; i < layers.length; i++) {
        if (!incoherent[i]) continue;
        const { n } = layers[i];
        const right = { n, cos: slabCosine(ray, n) };
        const films = layers.slice(start, i);
        const front = blockPower(ray, left, right, films, solve);
        const logPass = slabLogPass(ray.lambda_nm, layers[i], right.cos);
        const pass = Math.exp(logPass);
        if (front.T === 0 || pass === 0) {
            rear = front;
            rear.T = 0;
            break;
        }
        const back = blockPower(ray, right, left, films.reverse(), solve);
        blocks.push({ front, back, pass, logPass, transparent: n[1] === 0 });
        left = right;
        start = i + 1;
    }
    if (!rear) {
        const exit = { n: ns, cos: snellCosTheta(n0, ray.sinTheta0, ns, ray.cosTheta0) };
        rear = blockPower(ray, left, exit, layers.slice(start), solve);
    }
    while (blocks.length) rear = prepend(blocks.pop(), rear);
    return rear;
}
