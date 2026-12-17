/**
 * growing.js : a growing top layer on a WebAssembly instance: the monitoring
 * curve of one layer, the spectra after each deposited layer, and a growing
 * stack over a wavelength grid. The JavaScript ports of the same kernels
 * are in src/js/growing.js.
 */

import { onGrid, named, STACK, writeStackLayers } from './memory.js';

const GROWING_KEYS = ['Rs', 'Ts', 'Rp', 'Tp', 'Rrs', 'Rrp'];

export const growingMethods = {
    /** True: every build since 0.5.0 carries the growing-stack kernels. */
    hasGrowingKernels() { return true; },

    /** True: every build since 0.5.0 carries the persistent growing-layer evaluator. */
    hasGrowingEval() { return true; },
};

/**
 * The monitoring curve at one wavelength, as monitorCurveKernel: { Rs, Ts, Rp,
 * Tp, Rrs, Rrp }, one value per sample thickness. The checked layers in
 * `base` run outermost first. The media and growing layer `top` are [re, im].
 */
export function monitorCurveWasm(wasm, { lambda_nm, theta_deg, n0, ns, base, top, thicknesses }) {
    const NB = base.length;
    const nD = thicknesses.length;
    // arena: base[3NB] | d[nD] | Rs,Ts,Rp,Tp,Rrs,Rrp [6·nD]
    const oD = 3 * NB, oOut = oD + nD;
    const need = oOut + 6 * nD;
    const ptr = wasm._scratch(need);
    const buf = wasm._view(ptr, need);
    writeStackLayers(buf, base);
    for (let k = 0; k < nD; k++) buf[oD + k] = thicknesses[k];
    const P = (off) => ptr + off * 8;
    const outs = GROWING_KEYS.map((_, q) => oOut + q * nD);
    wasm._tmm_monitor_curve(lambda_nm, theta_deg, n0[0], n0[1], ns[0], ns[1], P(0), NB, top[0], top[1],
        P(oD), nD, ...outs.map(P));
    // Fresh view after the call: memory growth detaches the old buffer.
    const out = wasm._view(ptr, need);
    return named(GROWING_KEYS, outs.map(at => out.slice(at, at + nD)));
}

/**
 * The coated surface after each deposited layer, as depositionSpectraKernel:
 * { Rs, Ts, Rp, Tp, Rrs, Rrp }, each N × nLam, step-major. The layers arrive
 * in deposition order, first deposited first.
 */
export function depositionSpectraWasm(wasm, grid) {
    const size = grid.thick.length * grid.lambdas.length;
    return onGrid(wasm, grid, STACK, ({ lead, out, read }) => {
        const outs = GROWING_KEYS.map(() => out(size));
        if (!wasm._tmm_deposition_spectra(...lead(), ...outs)) {
            // The outputs were never written; returning them would hand the
            // caller uninitialized memory as spectra.
            throw new Error('tmmWasm: deposition-spectra state allocation failed');
        }
        return named(GROWING_KEYS, outs.map(ptr => read(ptr, size)));
    });
}

// Backstop for growing-stack handles that are dropped without free():
// reclaims their kernel memory when the JS handle is collected. Deterministic
// free() remains the contract; this only keeps a leak from being permanent.
const growingStackFinalizer = typeof FinalizationRegistry !== 'undefined'
    ? new FinalizationRegistry(({ wasm, ptr }) => {
        try { wasm._tmm_growing_stack_free(ptr); } catch (_) { /* instance gone */ }
    })
    : null;

/**
 * A growing top layer over the grid, as growingStackKernel: the finished
 * stack, outermost first, is folded once and kept in kernel memory.
 * setTop(ngList) declares the growing layer's ñ per wavelength as [re, im];
 * sample(d, out?) returns { Rs, Ts, Rp, Tp, Rrs, Rrp }, each
 * Float64Array(nLam), written into `out` when given; free() releases the
 * kernel memory.
 */
export function growingStackWasm(wasm, grid) {
    const nLam = grid.lambdas.length;
    const handlePtr = onGrid(wasm, grid, STACK, ({ lead }) => wasm._tmm_growing_stack_create(...lead()));
    if (!handlePtr) throw new Error('tmmWasm: growing-stack state allocation failed');

    const handle = {
        ptr: handlePtr,
        setTop(ngList) {
            if (!this.ptr) throw new Error('tmmcore: growing stack already freed');
            const p = wasm._scratch(2 * nLam);
            const buf = wasm._view(p, 2 * nLam);
            for (let i = 0; i < nLam; i++) {
                buf[2 * i] = ngList[i][0]; buf[2 * i + 1] = ngList[i][1];
            }
            wasm._tmm_growing_stack_set_top(this.ptr, p);
        },
        sample(d, out = null) {
            if (!this.ptr) throw new Error('tmmcore: growing stack already freed');
            const p = wasm._scratch(6 * nLam);
            const P = (block) => p + block * nLam * 8;
            const ok = wasm._tmm_growing_stack_sample(this.ptr, d,
                P(0), P(1), P(2), P(3), P(4), P(5));
            // The kernel writes nothing without a declared growing layer;
            // copying the arena anyway would hand back stale memory.
            if (!ok) throw new Error('tmmcore: growing stack sampled before setTop');
            // Fresh view AFTER the call (memory may have grown → detach).
            const buf = wasm._view(p, 6 * nLam);
            const result = out || named(GROWING_KEYS, GROWING_KEYS.map(() => new Float64Array(nLam)));
            GROWING_KEYS.forEach((key, q) => result[key].set(buf.subarray(q * nLam, (q + 1) * nLam)));
            return result;
        },
        free() {
            if (!this.ptr) return;
            growingStackFinalizer?.unregister(this);
            wasm._tmm_growing_stack_free(this.ptr);
            this.ptr = 0;
        },
    };
    growingStackFinalizer?.register(handle, { wasm, ptr: handlePtr }, handle);
    return handle;
}
