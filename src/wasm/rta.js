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
