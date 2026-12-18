/** Layer checks shared by the JavaScript and WebAssembly calls. */

/**
 * Every call that takes a layer list reads one index key and one thickness key
 * from each layer: { n, d } for tmm() and its derivative and needle calls,
 * { nJet, d } for the phase calls, { indexJet, thicknessNm } for the
 * coefficient jets. A layer without either key throws here. Read as it stands
 * it would give an undefined thickness, which fails the d > 0 test and drops
 * the layer, so the result would be that of the stack without it.
 *
 * A thickness that is present but zero, negative or NaN passes, and keeps its
 * meaning in each call: an absent layer, and in the derivative calls a zero
 * column (zero thickness keeps its derivative there).
 */
export function checkLayerKeys(layers, indexKey, thicknessKey, allowIncoherent = false) {
    for (let i = 0; i < layers.length; i++) {
        const layer = layers[i];
        if (layer == null || layer[indexKey] === undefined || layer[thicknessKey] === undefined) {
            throw new TypeError(`layer ${i} needs {${indexKey}, ${thicknessKey}}`);
        }
        if (!allowIncoherent && 'incoherent' in layer) {
            throw new TypeError(`layer ${i} has 'incoherent'; use rta, rtaSpectrum or prepareRtaSpectrum for incoherent layers`);
        }
    }
}

// A layer that passes every stack check: an object whose keys are n, d and, if
// given, k, each a number. A number is a valid n or k at one wavelength and
// over a grid alike.
function numberLayer(layer) {
    if (layer === null || typeof layer !== 'object' || 'incoherent' in layer) return false;
    for (const key in layer) if (key !== 'n' && key !== 'k' && key !== 'd') return false;
    return typeof layer.n === 'number' && typeof layer.d === 'number'
        && (layer.k === undefined || typeof layer.k === 'number');
}

// Every entry of `layers` a numberLayer. A hole in a sparse list is not one.
export function numberLayers(layers) {
    for (let i = 0; i < layers.length; i++) if (!numberLayer(layers[i])) return false;
    return true;
}

export function stackLayers(stack) {
    if (stack === null || typeof stack !== 'object' || !Array.isArray(stack.layers)) {
        throw new TypeError('stack must be { incident, substrate, layers: [{ n, k, d }] }');
    }
    return stack.layers;
}

// Read the original stack so getters and inherited properties go through
// the same checks as in rta. Only the kernel's private copy gets the mask.
export function withIncoherentMask(readStack, keepInactive = false) {
    return ({ stack, incoherent }, nLam) => {
        const media = readStack(stack, nLam);
        const { layers } = stack;
        const message = `incoherent must be a list of ${layers.length} booleans, one per layer`;
        if (!Array.isArray(incoherent) || incoherent.length !== layers.length) throw new TypeError(message);
        layers.forEach((layer, i) => {
            if (typeof incoherent[i] !== 'boolean') throw new TypeError(message);
            if ('incoherent' in layer) {
                throw new TypeError(`layer ${i} has 'incoherent'; use either layer flags or a separate mask`);
            }
            if (incoherent[i] && (keepInactive || layer.d > 0)) {
                media.incoherent ??= new Float64Array(layers.length);
                media.incoherent[i] = 1;
            }
        });
        return media;
    };
}
