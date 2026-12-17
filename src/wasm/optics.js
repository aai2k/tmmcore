/** Coherent point results from the C buffers described in tmmcore.h. */
const pair = (a, i) => [a[i], a[i + 1]];

// The optical calls work on a snapshot containing only active layers. Each
// one writes to the arena after the N triples. Never return an arena view.
function evaluate(wasm, kernel, [lambda, angle, pol, { n0, ns, layers }, points], size) {
    const n = layers.length;
    const ptr = wasm._scratch(3 * n + size);
    const input = wasm._view(ptr, 3 * n);
    for (const [i, layer] of layers.entries()) {
        input.set(layer.n, 3 * i);
        input[3 * i + 2] = layer.d;
    }
    const out = ptr + 24 * n;
    const tail = points === undefined ? [out] : [points, out];
    const count = kernel(lambda, angle, pol === 's' ? 0 : 1, ...n0, ...ns, ptr, n, ...tail);
    if (count !== undefined && count !== n) throw new Error('tmmWasm: unexpected optical layer count');
    return wasm._view(out, size);
}

export function opticsKernels(wasm) {
    return {
        coefficients(...args) {
            const out = evaluate(wasm, wasm._tmm_coefficients, args, 10);
            return {
                reflection: pair(out, 0), transmission: pair(out, 2), transmissionLogScale: out[4],
                incidentAdmittance: pair(out, 5), rta: { R: out[7], T: out[8], A: out[9] },
            };
        },
        interfaceAdmittances(...args) {
            const n = args[3].layers.length;
            const out = evaluate(wasm, wasm._tmm_interface_admittances, args, 6 + 6 * n);
            const first = 6 + 2 * n;
            return {
                incident: pair(out, 0), substrate: pair(out, 2),
                interfaces: Array.from({ length: n + 1 }, (_, i) => pair(out, 4 + 2 * i)),
                layers: Array.from({ length: n }, (_, i) => ({
                    admittance: pair(out, first + 4 * i), phase: pair(out, first + 4 * i + 2),
                })),
            };
        },
        fieldProfile(...args) {
            const n = args[3].layers.length;
            const size = 1 + n * args[4];
            const out = evaluate(wasm, wasm._tmm_field_profile, args, 4 * size + n + 1);
            const row = i => out.slice(i * size, (i + 1) * size);
            return {
                zNm: row(0), e2: row(1), e2Tangential: row(2), e2Normal: row(3),
                layerBoundsNm: out.slice(4 * size), layerCount: n,
            };
        },
    };
}
