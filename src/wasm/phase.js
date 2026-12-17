/**
 * phase.js : coefficient jets and their thickness derivatives at one
 * wavelength. Phase, GD, GDD, TOD and their derivatives are also available
 * over a wavelength grid.
 */

import { omegaFromLambdaNm } from '../js/phase.js';
import { onGrid, named, JETS } from './memory.js';
import { readJet, writeJet } from './jet.js';

const PHASE_KEYS = ['phaseRad', 'gd', 'gdd', 'tod', 'magnitudeSquared'];
const PHASE_DERIVATIVES = ['dPhaseDeg', 'dGd', 'dGdd', 'dTod', 'dLogMagnitudeSquared'];

// The kernel writes NaN where the coefficient is exactly zero and the phase is
// undefined; the JS reference returns null there, so agree with it.
function readPhase(buf, offset) {
    const magnitudeSquared = buf[offset + 4];
    if (Number.isNaN(magnitudeSquared)) return null;
    const phaseRad = buf[offset];
    return {
        phaseRad,
        phaseDeg: phaseRad * 180 / Math.PI,
        gd: buf[offset + 1],
        gdd: buf[offset + 2],
        tod: buf[offset + 3],
        magnitudeSquared,
    };
}

// The single-wavelength phase and coefficient exports take identical inputs.
// Arena in doubles: layer jets[8N], d[N], n0[8], ns[8], sine[8], values,
// then the optional thickness derivatives. Read a fresh view after the call
// because the export's own allocations can grow memory.
function runPoint(wasm, kernel, args, valueCount, derivativeWidth = 0) {
    const [lambda, theta, pol, { n0Jet, nsJet, layers }, sine] = args;
    const N = layers.length;
    const thick = 8 * N, n0 = thick + N, ns = n0 + 8, sin = ns + 8, values = sin + 8;
    const outputCount = valueCount + derivativeWidth * Math.max(1, N);
    const ptr = wasm._scratch(values + outputCount);
    const input = wasm._view(ptr, values);
    for (let i = 0; i < N; i++) {
        writeJet(input, 8 * i, layers[i].nJet);
        input[thick + i] = layers[i].d;
    }
    writeJet(input, n0, n0Jet);
    writeJet(input, ns, nsJet);
    if (sine) writeJet(input, sin, sine);
    const address = offset => ptr + offset * 8;
    const outputs = [address(values)];
    if (derivativeWidth) outputs.push(address(values + valueCount));
    kernel(lambda, theta, pol, address(n0), address(ns), ptr, address(thick), N,
        omegaFromLambdaNm(lambda), sine ? address(sin) : 0, ...outputs);
    return { out: wasm._view(outputs[0], outputCount), N };
}

// The two coefficient jets, the log scale of t and the two boundary
// admittance jets occupy 33 doubles. The derivative jets follow in two
// blocks, all layers for r first and then all layers for t.
function readCoefficients(out, count) {
    const result = {
        reflection: readJet(out, 0),
        transmission: readJet(out, 8),
        transmissionLogScale: out[16],
    };
    if (count !== undefined) {
        const jets = offset => Array.from({ length: count }, (_, i) => readJet(out, offset + 8 * i));
        result.reflectionThickness = jets(33);
        result.transmissionThickness = jets(33 + 8 * count);
    }
    result.incidentEta = readJet(out, 17);
    result.substrateEta = readJet(out, 25);
    return result;
}

export const phaseMethods = {
    /** True: every build since 0.5.0 carries the phase-dispersion kernel. */
    hasPhase() { return true; },

    /** Phase, group delay, GDD and TOD at one wavelength. */
    _phase(...args) {
        const { out } = runPoint(this, this._tmm_phase, args, 10);
        return { r: readPhase(out, 0), t: readPhase(out, 5) };
    },

    /** Phase quantities and their thickness derivatives in layer order. */
    _phaseJacobian(...args) {
        const { out, N } = runPoint(this, this._tmm_phase_jacobian, args, 10, 10);
        const side = offset => {
            const base = readPhase(out, offset);
            if (!base) return null;
            PHASE_DERIVATIVES.forEach((key, j) => {
                const start = 10 + (offset + j) * N;
                base[key] = out.slice(start, start + N);
            });
            return base;
        };
        return { r: side(0), t: side(5) };
    },

    _coefficientJets(...args) {
        const { out } = runPoint(this, this._tmm_coefficient_jets, args, 33);
        return readCoefficients(out);
    },

    _coefficientThicknessJets(...args) {
        const { out, N } = runPoint(this, this._tmm_coefficient_thickness_jets, args, 33, 16);
        return readCoefficients(out, N);
    },

    _coefficientPhaseDispersion(coefficientJet, logScale = 0) {
        const ptr = this._scratch(8 + 5);
        writeJet(this._view(ptr, 8), 0, coefficientJet);
        const out = ptr + 8 * 8;
        this._tmm_coefficient_phase_dispersion(ptr, logScale, out);
        return readPhase(this._view(out, 5), 0);
    },

    _coefficientPhaseThicknessDerivatives(coefficientJet, thicknessJets) {
        const N = thicknessJets.length;
        const inputs = 8 + 8 * N;
        const ptr = this._scratch(inputs + 5 * Math.max(1, N));
        const buf = this._view(ptr, inputs);
        writeJet(buf, 0, coefficientJet);
        for (let i = 0; i < N; i++) writeJet(buf, 8 + 8 * i, thicknessJets[i]);
        const out = ptr + inputs * 8;
        this._tmm_coefficient_phase_thickness_derivatives(ptr, ptr + 8 * 8, N, out);
        const values = this._view(out, 5 * N);
        const keys = ['phaseDeg', 'gd', 'gdd', 'tod', 'logMagnitudeSquared'];
        return named(keys, keys.map((_, j) => Array.from(values.subarray(j * N, (j + 1) * N))));
    },

    /** True: every build since 0.5.0 carries the batched phase Jacobian. */
    hasPhaseJacobianSpectrum() { return true; },
};

// The angular frequencies and incident sines that follow the stack in the
// phase exports, read by index; no sines means the angle's own.
function phaseTail(grid, put, putTable) {
    const nLam = grid.lambdas.length;
    return [
        put(Float64Array.from({ length: nLam },
            (_, i) => (grid.omegas ? grid.omegas[i] : omegaFromLambdaNm(grid.lambdas[i])))),
        grid.sinJets ? putTable([grid.sinJets], 1, JETS) : 0,
    ];
}

// One side of a phase grid. Per wavelength the kernel writes the five
// quantities of r, then those of t, and with the derivatives a
// [side][quantity][layer] block of 10 × N.
function phaseSide(values, derivatives, side, N) {
    const nLam = values.length / 10;
    const quantities = named(PHASE_KEYS, PHASE_KEYS.map((_, j) =>
        Float64Array.from({ length: nLam }, (__, i) => values[10 * i + 5 * side + j])));
    if (!derivatives) return quantities;
    PHASE_DERIVATIVES.forEach((key, j) => {
        quantities[key] = new Float64Array(nLam * N);
        for (let i = 0; i < nLam; i++) {
            const from = 10 * N * i + (5 * side + j) * N;
            quantities[key].set(derivatives.subarray(from, from + N), i * N);
        }
    });
    return quantities;
}

/** Phase, GD, GDD and TOD over the grid for one polarization, as phaseSpectrumKernel. */
export function phaseSpectrumWasm(wasm, grid, polCode) {
    const nLam = grid.lambdas.length;
    return onGrid(wasm, grid, JETS, ({ lead, put, putTable, out, read }) => {
        const values = out(10 * nLam);
        wasm._tmm_phase_spectrum(...lead(polCode), ...phaseTail(grid, put, putTable), values);
        const all = read(values, 10 * nLam);
        return { r: phaseSide(all, null, 0, 0), t: phaseSide(all, null, 1, 0) };
    });
}

/** The phase grid with its thickness derivatives, as phaseJacobianSpectrumKernel. */
export function phaseJacobianSpectrumWasm(wasm, grid, polCode) {
    const nLam = grid.lambdas.length;
    const N = grid.thick.length;
    return onGrid(wasm, grid, JETS, ({ lead, put, putTable, out, read }) => {
        const values = out(10 * nLam);
        const derivatives = out(10 * N * nLam);
        wasm._tmm_phase_jacobian_spectrum(...lead(polCode), ...phaseTail(grid, put, putTable), values, derivatives);
        const all = read(values, 10 * nLam);
        const allDerivatives = read(derivatives, 10 * N * nLam);
        return { r: phaseSide(all, allDerivatives, 0, N), t: phaseSide(all, allDerivatives, 1, N) };
    });
}
