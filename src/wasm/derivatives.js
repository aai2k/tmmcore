/**
 * derivatives.js : the thickness Jacobian, the thickness Hessian and the
 * needle scan on a WebAssembly instance, at one wavelength and over a
 * wavelength grid.
 */

import { onGrid, named, STACK, writeStackLayers } from './memory.js';

const FIRST = ['dRdd', 'dTdd', 'dAdd'];
const SECOND = ['d2Rdd', 'd2Tdd', 'd2Add'];

export const derivativeMethods = {
    /**
     * Analytic thickness Jacobian for one (λ, θ, pol), in layer order.
     * @returns {{R,T,A, dRdd:Float64Array, dTdd, dAdd, N}}
     */
    _jacobian(lambda_nm, theta_deg, polCode, { n0, ns, layers }) {
        const N = layers.length;
        const M = Math.max(1, N);
        // arena layout: layers[3N] | dRdd[M] | dTdd[M] | dAdd[M] | base[3]
        const oLay = 0, oDR = 3 * N, oDT = oDR + M, oDA = oDT + M, oBase = oDA + M;
        const need = oBase + 3;
        const ptr = this._scratch(need);
        const buf = this._view(ptr, need);
        writeStackLayers(buf, layers);
        const P = (off) => ptr + off * 8;
        this._tmm_jacobian(lambda_nm, theta_deg, polCode | 0,
            n0[0], n0[1], ns[0], ns[1], P(oLay), N, P(oDR), P(oDT), P(oDA), P(oBase));
        // Re-create the view AFTER the kernel call: under ALLOW_MEMORY_GROWTH
        // the kernel may grow wasm memory, which detaches the ArrayBuffer `buf`
        // was created over : reading the stale `buf` then yields garbage or
        // throws. `out` is a fresh view over the current buffer.
        const out = this._view(ptr, need);
        return {
            R: out[oBase], T: out[oBase + 1], A: out[oBase + 2], N,
            dRdd: out.slice(oDR, oDR + N),
            dTdd: out.slice(oDT, oDT + N),
            dAdd: out.slice(oDA, oDA + N),
        };
    },

    /** True: every build since 0.5.0 carries the Hessian kernel. */
    hasHessian() { return true; },

    /**
     * Analytic thickness Hessian for one (λ, θ, pol). The N×N second-derivative
     * blocks are full symmetric matrices with one Float64Array row per layer.
     * @returns {{R,T,A, dRdd, dTdd, dAdd, d2Rdd, d2Tdd, d2Add, N}}
     */
    _hessian(lambda_nm, theta_deg, polCode, { n0, ns, layers }) {
        const N = layers.length;
        const M = Math.max(1, N);
        const NN = Math.max(1, N * N);
        // arena: layers[3N] | dRdd[M] | dTdd[M] | dAdd[M] | d2R[NN] | d2T[NN] | d2A[NN] | base[3]
        const oLay = 0, oDR = 3 * N, oDT = oDR + M, oDA = oDT + M,
              oR2 = oDA + M, oT2 = oR2 + NN, oA2 = oT2 + NN, oBase = oA2 + NN;
        const need = oBase + 3;
        const ptr = this._scratch(need);
        const buf = this._view(ptr, need);
        writeStackLayers(buf, layers);
        const P = (off) => ptr + off * 8;
        this._tmm_hessian(lambda_nm, theta_deg, polCode | 0,
            n0[0], n0[1], ns[0], ns[1], P(oLay), N,
            P(oDR), P(oDT), P(oDA), P(oR2), P(oT2), P(oA2), P(oBase));
        // Fresh view after the call (memory may have grown → buf detached).
        const out = this._view(ptr, need);
        const reshape = (off) => {
            const rows = new Array(N);
            for (let i = 0; i < N; i++) rows[i] = out.slice(off + i * N, off + i * N + N);
            return rows;
        };
        return {
            R: out[oBase], T: out[oBase + 1], A: out[oBase + 2], N,
            dRdd: out.slice(oDR, oDR + N),
            dTdd: out.slice(oDT, oDT + N),
            dAdd: out.slice(oDA, oDA + N),
            d2Rdd: reshape(oR2), d2Tdd: reshape(oT2), d2Add: reshape(oA2),
        };
    },

    /**
     * Analytic needle P-function scan. `candidates` holds the candidate
     * indices as [re, im], `fractions` the intra-layer split fractions.
     * @returns {{R,T,A,N, gaps:Array, intra:Array}}
     *   gaps[pos][ci] = {dR,dT,dA}  (pos = 0..N)
     *   intra[k][fi]  = {frac, perCand:[{dR,dT,dA}]}
     */
    _needleScan(lambda_nm, theta_deg, polCode, { n0, ns, layers, candidates: candidateNs, fractions: intraFracs }) {
        const N = layers.length;
        const nCand = candidateNs.length;
        const nFrac = intraFracs.length;
        const nGap = (N + 1) * nCand * 3;
        const nIntra = Math.max(1, N * nFrac * nCand * 3);

        const layPtr = this._alloc(Math.max(1, 3 * N));
        const candPtr = this._alloc(Math.max(1, 2 * nCand));
        const fracPtr = this._alloc(Math.max(1, nFrac));
        const basePtr = this._alloc(3);
        const gapPtr = this._alloc(Math.max(1, nGap));
        const intraPtr = this._alloc(nIntra);

        writeStackLayers(this._view(layPtr, Math.max(1, 3 * N)), layers);
        const cand = this._view(candPtr, Math.max(1, 2 * nCand));
        for (let c = 0; c < nCand; c++) { cand[2 * c] = candidateNs[c][0]; cand[2 * c + 1] = candidateNs[c][1]; }
        const frac = this._view(fracPtr, Math.max(1, nFrac));
        for (let i = 0; i < nFrac; i++) frac[i] = intraFracs[i];

        this._tmm_needle_scan(lambda_nm, theta_deg, polCode | 0,
            n0[0], n0[1], ns[0], ns[1], layPtr, N, candPtr, nCand, fracPtr, nFrac,
            basePtr, gapPtr, intraPtr);

        // Copy outputs out before freeing, reshaping to the JS nested layout.
        const base = this._view(basePtr, 3);
        const R = base[0], T = base[1], A = base[2];
        const gapV = this._view(gapPtr, Math.max(1, nGap));
        const gaps = new Array(N + 1);
        for (let pos = 0; pos <= N; pos++) {
            const row = new Array(nCand);
            for (let c = 0; c < nCand; c++) {
                const o = (pos * nCand + c) * 3;
                row[c] = { dR: gapV[o], dT: gapV[o + 1], dA: gapV[o + 2] };
            }
            gaps[pos] = row;
        }
        const intra = [];
        if (nFrac > 0) {
            const intraV = this._view(intraPtr, nIntra);
            for (let k = 0; k < N; k++) {
                const rowK = [];
                for (let fi = 0; fi < nFrac; fi++) {
                    const perCand = new Array(nCand);
                    for (let c = 0; c < nCand; c++) {
                        const o = ((k * nFrac + fi) * nCand + c) * 3;
                        perCand[c] = { dR: intraV[o], dT: intraV[o + 1], dA: intraV[o + 2] };
                    }
                    rowK.push({ frac: intraFracs[fi], perCand });
                }
                intra.push(rowK);
            }
        }

        for (const p of [layPtr, candPtr, fracPtr, basePtr, gapPtr, intraPtr]) this.free(p);
        return { R, T, A, gaps, intra, N };
    },
};

// R, T and A per wavelength, from the kernel's [R, T, A] triple per wavelength.
function splitBase(values, nLam) {
    const [R, T, A] = [0, 1, 2].map(q => Float64Array.from({ length: nLam }, (_, i) => values[3 * i + q]));
    return { R, T, A };
}

// The Jacobian, or with `second` the Hessian, over the grid of a checked stack
// (memory.js, STACK).
function derivativesWasm(wasm, grid, polCode, second) {
    const nLam = grid.lambdas.length;
    const N = grid.thick.length;
    const keys = second ? [...FIRST, ...SECOND] : FIRST;
    const sizes = [...keys.map((_, q) => (q < 3 ? nLam * N : nLam * N * N)), 3 * nLam];
    const kernel = second ? wasm._tmm_hessian_spectrum : wasm._tmm_jacobian_spectrum;
    return onGrid(wasm, grid, STACK, ({ lead, out, read }) => {
        const outs = sizes.map(size => out(size));
        kernel(...lead(polCode), ...outs);
        const values = outs.map((ptr, i) => read(ptr, sizes[i]));
        return { ...splitBase(values.pop(), nLam), ...named(keys, values), N };
    });
}

/** The thickness Jacobian over a stack's grid for one polarization, results as jacobianSpectrumKernel's. */
export function jacobianSpectrumWasm(wasm, grid, polCode) {
    return derivativesWasm(wasm, grid, polCode, false);
}

/** The thickness Hessian over a stack's grid for one polarization, results as hessianSpectrumKernel's. */
export function hessianSpectrumWasm(wasm, grid, polCode) {
    return derivativesWasm(wasm, grid, polCode, true);
}

/**
 * The needle scan over the grid for one polarization, as
 * needleScanSpectrumKernel: { base, gaps, intra } in the kernel's layout.
 * candNK holds the checked candidate media, fracs the split fractions.
 */
export function needleScanSpectrumWasm(wasm, grid, polCode, { candNK, fracs }) {
    const nLam = grid.lambdas.length;
    const N = grid.thick.length;
    const nCand = candNK.length;
    const sizes = [3 * nLam, nLam * (N + 1) * nCand * 3, nLam * N * fracs.length * nCand * 3];
    return onGrid(wasm, grid, STACK, ({ lead, put, putTable, out, read }) => {
        const outs = sizes.map(size => out(size));
        wasm._tmm_needle_scan_spectrum(...lead(polCode), putTable(candNK, nCand, STACK), nCand,
            put(fracs), fracs.length, ...outs);
        return named(['base', 'gaps', 'intra'], outs.map((ptr, i) => read(ptr, sizes[i])));
    });
}
