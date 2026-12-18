/**
 * Macleod, Thin-Film Optical Filters, 5th ed., Eq. 14.17 (p. 554)
 * and Eq. 16.2 (p. 609). Our r is the tangential electric field ratio,
 * so the ellipsometric ratio is −rp/rs. Reversing the time convention
 * conjugates it, changing the sign of Δ and its derivatives.
 */
import { coefficientsKernel } from './rta.js';
import { reflectionJacobian } from './derivatives.js';
import { pointStack, gridStack, layersAt, thetaAt } from './stack.js';

const DEG = 180 / Math.PI;

function component({ reflection: [re, im], dr }) {
    return { re, im, magnitude: Math.hypot(re, im), dr };
}

function angles(S, P, sign) {
    const s = S.magnitude, p = P.magnitude;
    if (!Number.isFinite(s) || !Number.isFinite(p) || (s === 0 && p === 0)) {
        return { psiDeg: NaN, deltaDeg: NaN };
    }
    const psiDeg = Math.atan2(p, s) * DEG;
    if (s === 0 || p === 0) return { psiDeg, deltaDeg: NaN };
    const phase = Math.atan2(P.im, P.re) - Math.atan2(S.im, S.re);
    const deltaDeg = ((sign * (phase * DEG + 180)) % 360 + 360) % 360;
    return { psiDeg, deltaDeg };
}

function jacobian(N, count) {
    return { N, dPsiDd: new Float64Array(count * N), dDeltaDd: new Float64Array(count * N) };
}

// Project dr onto and perpendicular to r. These give d|r| and |r| d(arg r)
// without dividing by the squared amplitude near a reflection zero.
function slopes(out, offset, S, P, sign) {
    const s = S.magnitude, p = P.magnitude;
    const { N, dPsiDd, dDeltaDd } = out;
    const sr = S.re / s, si = S.im / s;
    const pr = P.re / p, pi = P.im / p;
    const size = Math.hypot(s, p);
    for (let k = 0; k < N; k++) {
        const [dsr, dsi] = S.dr[k], [dpr, dpi] = P.dr[k];
        const ds = sr * dsr + si * dsi, dp = pr * dpr + pi * dpi;
        dPsiDd[offset + k] = ((s / size) * dp - (p / size) * ds) / size * DEG;
        dDeltaDd[offset + k] = sign * ((pr * dpi - pi * dpr) / p - (sr * dsi - si * dsr) / s) * DEG;
    }
}

// Oblique admittances can differ by roundoff even in a uniform medium.
// Check the indices exactly so a genuinely weak reflection keeps its phase.
function homogeneous({ n0, ns, layers }) {
    if (n0[0] !== ns[0] || n0[1] !== ns[1]) return false;
    return layers.every(({ n, d }) => !(d > 0) || (n[0] === n0[0] && n[1] === n0[1]));
}

function undefinedSlopes(out, offset) {
    if (!out) return;
    out.dPsiDd.fill(NaN, offset, offset + out.N);
    out.dDeltaDd.fill(NaN, offset, offset + out.N);
}

function evaluate({ lambda, angle, convention, media }, out, offset) {
    if (homogeneous(media)) {
        undefinedSlopes(out, offset);
        return { psiDeg: NaN, deltaDeg: NaN };
    }
    const kernel = out ? reflectionJacobian : coefficientsKernel;
    const S = component(kernel(lambda, angle, 's', media));
    const P = component(kernel(lambda, angle, 'p', media));
    const sign = convention === 'azzam' ? -1 : 1;
    const values = angles(S, P, sign);
    if (!out) return values;
    if (Number.isNaN(values.deltaDeg)) {
        undefinedSlopes(out, offset);
    } else {
        slopes(out, offset, S, P, sign);
    }
    return values;
}

function point(input, derivatives) {
    const out = derivatives ? jacobian(input.media.layers.length, 1) : null;
    const values = evaluate(input, out, 0);
    return out ? { ...values, ...out } : values;
}

function spectrum(grid, convention, derivatives) {
    const { lambdas, theta_deg, n0List, nsList, thick } = grid;
    const n = lambdas.length;
    const psiDeg = new Float64Array(n), deltaDeg = new Float64Array(n);
    const out = derivatives ? jacobian(thick.length, n) : null;
    for (let i = 0; i < n; i++) {
        const media = { n0: n0List[i], ns: nsList[i], layers: layersAt(grid, i) };
        const input = { lambda: lambdas[i], angle: thetaAt(theta_deg, i), convention, media };
        const values = evaluate(input, out, i * thick.length);
        psiDeg[i] = values.psiDeg;
        deltaDeg[i] = values.deltaDeg;
    }
    return { psiDeg, deltaDeg, ...out };
}

export const ellipsometryKernels = { pointStack, gridStack, point, spectrum };
