/** C returns interleaved (Ψ, Δ) pairs and two wavelength-major Jacobians. */
import { onGrid, STACK, writeStackLayers } from './memory.js';

const code = convention => convention === 'azzam' ? 1 : 0;

function point(wasm, { lambda, angle, convention, media }, derivatives) {
    const { n0, ns, layers } = media;
    const N = layers.length;
    const ptr = wasm._scratch(3 * N + 2 + (derivatives ? 2 * N : 0));
    writeStackLayers(wasm._view(ptr, 3 * N), layers);
    const args = [lambda, angle, code(convention), ...n0, ...ns, ptr, N];
    const base = ptr + 8 * 3 * N;
    const psi = base + 16, delta = psi + 8 * N;
    if (derivatives) wasm._tmm_ellipsometry_jacobian(...args, psi, delta, base);
    else wasm._tmm_ellipsometry(...args, base);

    const [psiDeg, deltaDeg] = wasm._view(base, 2);
    if (!derivatives) return { psiDeg, deltaDeg };
    return { psiDeg, deltaDeg, N, dPsiDd: wasm._view(psi, N).slice(), dDeltaDd: wasm._view(delta, N).slice() };
}

function spectrum(wasm, grid, convention, derivatives) {
    const n = grid.lambdas.length, N = grid.thick.length;
    return onGrid(wasm, grid, STACK, ({ lead, out, read }) => {
        const args = lead(code(convention));
        const base = out(2 * n);
        const psi = derivatives && out(n * N);
        const delta = derivatives && out(n * N);
        if (derivatives) wasm._tmm_ellipsometry_jacobian_spectrum(...args, psi, delta, base);
        else wasm._tmm_ellipsometry_spectrum(...args, base);

        const pairs = wasm._view(base, 2 * n);
        const psiDeg = new Float64Array(n), deltaDeg = new Float64Array(n);
        for (let i = 0; i < n; i++) {
            psiDeg[i] = pairs[2 * i];
            deltaDeg[i] = pairs[2 * i + 1];
        }
        if (!derivatives) return { psiDeg, deltaDeg };
        return { psiDeg, deltaDeg, N, dPsiDd: read(psi, n * N), dDeltaDd: read(delta, n * N) };
    });
}

export function ellipsometryWasm(wasm, pointStack, gridStack) {
    return {
        pointStack, gridStack,
        point: (...args) => point(wasm, ...args),
        spectrum: (...args) => spectrum(wasm, ...args),
    };
}
