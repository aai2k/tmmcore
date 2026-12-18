/**
 * rta.js : R, T and A on a WebAssembly instance, at one wavelength and over a
 * wavelength grid.
 */

import { onGrid, named, STACK, writeStackLayers } from './memory.js';

const RTA_KEYS = ['Rs', 'Ts', 'As', 'Rp', 'Tp', 'Ap'];
const POLARIZED_KEYS = ['R', 'T', 'A'];

export const rtaMethods = {
    /**
     * R, T and A for a checked stack at one (λ, θ, pol), pol 0 for s and 1 for p.
     * @returns {{R:number,T:number,A:number}}
     */
    _rta(lambda_nm, theta_deg, polCode, { n0, ns, layers, incoherent }) {
        const N = layers.length;
        const out = (incoherent ? 4 : 3) * N;   // layer triples, optional mask, then R, T, A
        const need = out + 3;
        const ptr = this._scratch(need);         // may grow→detach; view created AFTER
        const buf = this._view(ptr, need);
        writeStackLayers(buf, layers);
        const outPtr = ptr + out * 8;
        if (incoherent) {
            buf.set(incoherent, 3 * N);
            this._tmm_rta_mixed(lambda_nm, theta_deg, polCode | 0,
                n0[0], n0[1], ns[0], ns[1], ptr, N, ptr + 3 * N * 8, outPtr);
        } else {
            this._tmm_rta(lambda_nm, theta_deg, polCode | 0,
                n0[0], n0[1], ns[0], ns[1], ptr, N, outPtr);
        }
        return { R: buf[out], T: buf[out + 1], A: buf[out + 2] };
    },
};

/**
 * The full grid returns { Rs, Ts, As, Rp, Tp, Ap }. For a coherent grid
 * with pol 0 or 1 only that polarization is computed, as { R, T, A }.
 */
export function rtaSpectrumWasm(wasm, grid, pol) {
    const nLam = grid.lambdas.length;
    const keys = pol === undefined ? RTA_KEYS : POLARIZED_KEYS;
    return onGrid(wasm, grid, STACK, ({ lead, put, out, read }) => {
        const outs = keys.map(() => out(nLam));
        if (pol !== undefined) wasm._tmm_rta_spectrum_polarized(...lead(pol), ...outs);
        else if (grid.incoherent) wasm._tmm_rta_spectrum_mixed(...lead(), put(grid.incoherent), ...outs);
        else wasm._tmm_rta_spectrum(...lead(), ...outs);
        return named(keys, outs.map(ptr => read(ptr, nLam)));
    });
}

// Read the entire grid before malloc can detach caller-supplied views of
// the instance's memory. The C handle copies the packed data once.
function prepareGrid(wasm, grid) {
    const angles = typeof grid.theta_deg === 'number' ? [grid.theta_deg] : grid.theta_deg;
    const nLam = grid.lambdas.length, count = grid.layers.length;
    const first = nLam + angles.length;
    const row = 2 * nLam;
    const mask = first + row * (count + 2);
    const inputs = new Float64Array(mask + (grid.incoherent ? count : 0));
    inputs.set(grid.lambdas);
    inputs.set(angles, nLam);
    for (let j = 0; j < count + 2; j++) {
        const index = j === 0 ? grid.incident : j === 1 ? grid.substrate : grid.layers[j - 2];
        for (let i = 0; i < nLam; i++) STACK.write(inputs, first + j * row + i * 2, index, i);
    }
    if (grid.incoherent) inputs.set(grid.incoherent, mask);
    const ptr = wasm._alloc(Math.max(1, inputs.length));
    try {
        wasm._view(ptr, inputs.length).set(inputs);
        const media = ptr + first * 8;
        return wasm._tmm_prepare_rta_spectrum(ptr, nLam, ptr + nLam * 8, angles.length,
            media, media + row * 8, media + 2 * row * 8, count, grid.incoherent ? ptr + mask * 8 : 0);
    } finally {
        wasm.free(ptr);
    }
}

const preparedFinalizer = typeof FinalizationRegistry !== 'undefined'
    ? new FinalizationRegistry(({ wasm, ptr }) => wasm._tmm_prepared_rta_spectrum_free(ptr))
    : null;

export function prepareRtaSpectrumWasm(wasm, grid) {
    const nLam = grid.lambdas.length;
    const ptr = prepareGrid(wasm, grid);
    if (!ptr) throw new Error('tmmWasm: prepared spectrum allocation failed');
    const handle = {
        evaluate(thick) {
            const count = thick.length;
            const start = wasm._scratch(Math.max(1, count + RTA_KEYS.length * nLam));
            wasm._view(start, count).set(thick);
            const outputs = RTA_KEYS.map((_, q) => start + (count + q * nLam) * 8);
            const ok = wasm._tmm_prepared_rta_spectrum_evaluate(ptr, start, count, 1, ...outputs);
            if (!ok) throw new Error('tmmWasm: prepared spectrum evaluation failed');
            return named(RTA_KEYS, outputs.map(p => wasm._view(p, nLam).slice()));
        },
        free() {
            preparedFinalizer?.unregister(this);
            wasm._tmm_prepared_rta_spectrum_free(ptr);
        },
    };
    preparedFinalizer?.register(handle, { wasm, ptr }, handle);
    return handle;
}
