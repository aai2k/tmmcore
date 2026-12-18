# API reference

The first example uses the same two films on glass in JavaScript, Python, C and Rust. WebAssembly has the JavaScript interface. Choose a language on any tab to switch all the examples on this page.

Pass one wavelength in nm for a point calculation, or an array of wavelengths for a spectrum. A spectrum call handles the whole band. Use [`rtaSpectrum`](#rtaspectrum) for both polarizations, [`rtaSpectrumPolarized`](#rtaspectrumpolarized) for just s or p, and [`rtaSpectrumMixed`](#incoherent-layers) for a stack with thick layers.

=== "JavaScript"

    ```js
    import { rta, rtaSpectrum } from 'tmmcore';

    const stack = {
        incident: 1,
        substrate: 1.52,
        layers: [
            { n: 2.35, d: 58.5 },   // d in nm
            { n: 1.46, d: 94.2 },
        ],
    };
    const wavelengths = [450, 500, 550, 600, 650];

    rta(stack, 550).R;                                            // natural light, normal incidence
    rtaSpectrum(stack, wavelengths, { angle: 45, pol: 's' }).R;   // one value per wavelength
    ```

=== "Python"

    ```python
    import numpy as np
    import tmmcore

    stack = {
        "incident": 1.0,
        "substrate": 1.52,
        "layers": [
            {"n": 2.35, "d": 58.5},   # d in nm
            {"n": 1.46, "d": 94.2},
        ],
    }
    wavelengths = np.array([450.0, 500.0, 550.0, 600.0, 650.0])

    tmmcore.rta(stack, 550)["R"]                                       # natural light, normal incidence
    tmmcore.rta_spectrum(stack, wavelengths, angle=45, pol="s")["R"]   # one value per wavelength
    ```

=== "C"

    ```c
    #include "tmmcore.h"

    /* n, k and d in nm of each layer, incident side first */
    const double layers[] = {
        2.35, 0, 58.5,
        1.46, 0, 94.2,
    };
    double s[3], p[3];

    tmm_rta(550, 0, 0, 1, 0, 1.52, 0, layers, 2, s);   /* R, T and A in s */
    tmm_rta(550, 0, 1, 1, 0, 1.52, 0, layers, 2, p);   /* and in p */
    double R = (s[0] + p[0]) / 2;                       /* natural light */
    ```

=== "Rust"

    ```rust
    --8<-- "rust/examples/band.rs"
    ```

| JavaScript | Python | C | Rust | Returns |
|---|---|---|---|---|
| [`rta`, `rtaSpectrum`](#r-t-and-a) | `rta`, `rta_spectrum` | `tmm_rta`, `tmm_rta_spectrum` | `rta`, `rta_spectrum` | R, T and A |
| [`rtaSpectrumPolarized`](#rtaspectrumpolarized) | `rta_spectrum_polarized` | `tmm_rta_spectrum_polarized` | `rta_spectrum_polarized` | R, T and A for just s or p |
| [`rtaMixed`, `rtaSpectrumMixed`](#incoherent-layers) | `rta_mixed`, `rta_spectrum_mixed` | `tmm_rta_mixed`, `tmm_rta_spectrum_mixed` | `rta_mixed`, `rta_spectrum_mixed` | R, T and A with incoherent layers |
| [`prepareRtaSpectrum`, `prepareRtaSpectrumMixed`](#trying-different-thicknesses) | `prepare_rta_spectrum`, `prepare_rta_spectrum_mixed` | `tmm_prepare_rta_spectrum` | `prepare_rta_spectrum`, `prepare_rta_spectrum_mixed` | Reusable spectrum for varying layer thicknesses |
| [`coefficients`](#amplitudes-and-fields) | `coefficients` | `tmm_coefficients` | `coefficients` | Complex r and t, R, T and A |
| [`ellipsometry`, `ellipsometrySpectrum`](#ellipsometry) | `ellipsometry`, `ellipsometry_spectrum` | `tmm_ellipsometry`, `tmm_ellipsometry_spectrum` | `ellipsometry`, `ellipsometry_spectrum` | Reflection Ψ and Δ |
| [`ellipsometryJacobian`, `ellipsometryJacobianSpectrum`](#ellipsometry) | `ellipsometry_jacobian`, `ellipsometry_jacobian_spectrum` | `tmm_ellipsometry_jacobian`, `tmm_ellipsometry_jacobian_spectrum` | `ellipsometry_jacobian`, `ellipsometry_jacobian_spectrum` | Both angles and their thickness derivatives |
| [`interfaceAdmittances`](#amplitudes-and-fields) | `interface_admittances` | `tmm_interface_admittances` | `interface_admittances` | Surface admittance at every interface |
| [`fieldProfile`](#amplitudes-and-fields) | `field_profile` | `tmm_field_profile` | `field_profile` | Electric field intensity through the coating |
| [`jacobian`, `jacobianSpectrum`](#thickness-derivatives) | `jacobian`, `jacobian_spectrum` | `tmm_jacobian`, `tmm_jacobian_spectrum` | `jacobian`, `jacobian_spectrum` | R, T and A, and their derivatives in each layer's thickness |
| [`hessian`, `hessianSpectrum`](#thickness-derivatives) | `hessian`, `hessian_spectrum` | `tmm_hessian`, `tmm_hessian_spectrum` | `hessian`, `hessian_spectrum` | the same, and the second derivatives |
| [`needleScan`, `needleScanSpectrum`](#needle-scan) | `needle_scan`, `needle_scan_spectrum` | `tmm_needle_scan`, `tmm_needle_scan_spectrum` | `needle_scan`, `needle_scan_spectrum` | the derivatives of R, T and A for inserting a thin layer anywhere in the stack |
| [`phase`, `phaseSpectrum`](#phase-gd-gdd-and-tod) | `phase`, `phase_spectrum` | `tmm_phase`, `tmm_phase_spectrum` | `phase`, `phase_spectrum` | phase, GD, GDD and TOD of r and t |
| [`phaseJacobian`, `phaseJacobianSpectrum`](#phase-gd-gdd-and-tod) | `phase_jacobian`, `phase_jacobian_spectrum` | `tmm_phase_jacobian`, `tmm_phase_jacobian_spectrum` | `phase_jacobian`, `phase_jacobian_spectrum` | the same, and their thickness derivatives |
| [`coefficientJets`, `coefficientThicknessJets`](#coefficient-jets) | `coefficient_jets`, `coefficient_thickness_jets` | `tmm_coefficient_jets`, `tmm_coefficient_thickness_jets` | `coefficient_jets`, `coefficient_thickness_jets` | Complex r and t jets and optional thickness derivatives |
| [`coefficientPhaseDispersion`, `coefficientPhaseThicknessDerivatives`](#coefficient-jets) | `coefficient_phase_dispersion`, `coefficient_phase_thickness_derivatives` | `tmm_coefficient_phase_dispersion`, `tmm_coefficient_phase_thickness_derivatives` | `coefficient_phase_dispersion`, `coefficient_phase_thickness_derivatives` | Phase quantities and thickness derivatives from one coefficient |
| [`jetConstant` … `jetIsFinite`](#jet-arithmetic) | `jet_constant` … `jet_is_finite` | `tmm_jet_constant` … `tmm_jet_is_finite` | `Jet` methods and operators | Taylor-jet arithmetic, which builds the dispersive indices the phase calls take |
| [`monitorCurve`, `depositionSpectra`, `growingStack`](#monitoring-and-deposition) | `monitor_curve`, `deposition_spectra`, `growing_stack` | `tmm_monitor_curve`, `tmm_deposition_spectra`, `tmm_growing_stack_create` | `monitor_curve`, `deposition_spectra`, `growing_stack` | R and T in s and p while the layers are deposited |

For setup instructions, see the guides for [JavaScript and WebAssembly](getting-started.md), [Python](python.md), [Rust](rust.md) and [C](c.md).

## Arguments

In Rust, a `Stack` borrows its layers. Its indices are `Complex64` for point power calls or `Jet` for phase. For grid calls, wrap each index in `GridValues::Constant` or `GridValues::Samples`. Power options use `RtaOptions`; phase options use `PhaseOptions` and `PhaseIncidence::Angle` or `PhaseIncidence::Sine`. Calls return a `Result` with a `TmmError` identifying a malformed numerical input.

### The stack

The incident medium, the substrate, and the layers between them, ordered from the incident medium toward the substrate.

=== "JavaScript"

    `{ incident, substrate, layers }`:

    | | |
    |---|---|
    | `layers` | `{ n, k, d }[]`, with `d` the thickness in nm |
    | `incident`, `substrate` | a number `n`, or `{ n, k }` |
    | `n`, `k` | a number, or in a grid call a list with one value per wavelength |

    A medium given as a bare list is refused, since an `[re, im]` pair would read as two wavelengths.

=== "Python"

    A dict with the keys of the JavaScript object, `{"incident", "substrate", "layers"}`, and each layer `{"n", "k", "d"}` with `d` the thickness in nm. A medium is a number or `{"n", "k"}`. In a grid call `n` and `k` may be arrays with one value per wavelength, and `n` may be [complex](python.md#the-stack) in place of `k`.

=== "C"

    A call at one wavelength takes the incident medium and the substrate as `n0_re, n0_im, ns_re, ns_im`, and the layers as `N` triples:

    ```c
    const double layers[] = {
        2.35, 0, 58.5,   /* n, k, d in nm */
        1.46, 0, 94.2,
    };
    ```

    A grid call takes every index at every wavelength:

    | | |
    |---|---|
    | `lambdas` | the `nLam` wavelengths, in nm |
    | `n0arr`, `nsarr` | the incident medium and the substrate, `nLam` × 2: `[n, k]` at each wavelength |
    | `matNK` | the layers, `N` × `nLam` × 2: `[layer][wavelength][n, k]` |
    | `thick` | the `N` thicknesses, in nm |

$\tilde n = n + ik$, with $k \ge 0$ for absorbing media. In JavaScript and Python `k` may be left out and is then 0. A layer of zero, negative or NaN thickness adds nothing to the spectrum.

In the phase calls an index is a number, which is a constant index with no dispersion, or a [jet](#indices-as-jets) with `k` inside it: one jet at one wavelength, one jet per wavelength in a grid call. A list of plain numbers per wavelength is refused there, since the group delay computed from it would leave out the material's dispersion. In C every index of a phase call is a jet of 8 doubles, and the thicknesses are in `thick`. At one wavelength the indices are `n0jet`, `nsjet` and `layerJets` (N × 8); over a grid they are `n0jets` and `nsjets` (nLam × 8 each) and `matJets` (N × nLam × 8).

### Options

| JavaScript, Python | | C |
|---|---|---|
| `angle` | Angle of incidence in degrees from the normal, 0 when left out. A grid call also takes one angle per wavelength. | `theta_deg`; in a grid call `nTheta` of them, 1 or `nLam` |
| `deltaConvention`, `delta_convention` | [Ellipsometry](#ellipsometry) only. Use `reversed` (default) or `azzam` for the sign of Δ. | `convention`, 0 or 1 respectively |
| `sine` | Phase calls only, in place of `angle`: the sine of the angle of incidence as a [jet](#indices-as-jets), one jet per wavelength in a grid call. For [an angle fixed outside the incident medium](#an-angle-fixed-outside-the-incident-medium). | `sinJet`, in a grid call `sinJets`, `nLam` × 8; `NULL` to use the angle |
| `pol` | In the R/T, power derivative and needle calls `'s'`, `'p'` or `'avg'`, the mean of the two, which is the default. `rtaSpectrumPolarized` requires `'s'` or `'p'`. In the amplitude, field, admittance and phase calls use `'s'` or `'p'`. It may be left out at normal incidence, where the two are the same. The monitoring calls take none and return both. | `pol`, 0 for s and 1 for p. For `'avg'`, call with each and take the mean of the results. |
| `candidates` | Needle calls only, and required there: the materials that could be inserted, a list of indices, each a number or `{ n, k }` as a medium is. | `candNs`, `nCand` × 2, `[n, k]` of each; in a grid call `candNK`, `nCand` × `nLam` × 2 |
| `fractions` | Needle calls only: positions inside each layer, as fractions of its thickness from the incident side, where the needle is also tried. None when left out. | `fracs`, `nFrac` of them |
| `top` | `monitorCurve` only, and required there: the index of the growing layer, a number or `{ n, k }` as a medium is. | `ng_re`, `ng_im` |
| `thicknesses` | `monitorCurve` only, and required there: the thicknesses of the growing layer to sample, in nm. | `dArr`, `nD` of them |

=== "JavaScript"

    An object after the wavelength: `rta(stack, 550, { angle: 45, pol: 's' })`.

=== "Python"

    Keyword arguments: `tmmcore.rta(stack, 550, angle=45, pol="s")`.

=== "C"

    Arguments in one order in every call: the wavelength or the grid, the angle, `pol`, the incident medium, the substrate, the layers, any further inputs, then the outputs.

### Results

Each call below gives the layout of what it returns. `N`, where a result has it, is the number of layers.

=== "JavaScript"

    An object. Over a grid a value such as `R` or `gd` is a `Float64Array` with one entry per wavelength, and a first derivative is flat and wavelength-major: wavelength `i`, layer `k` at `[i * N + k]`.

=== "Python"

    A dict with the keys of the JavaScript object, except that the phase keys are in snake_case. A value such as `R` or `gd` is a number at one wavelength and an array over a grid. Derivatives, needle scans and monitoring results are numpy arrays with an axis for each index: a first derivative over a grid has the shape (nLam, N), wavelength `i` and layer `k` at `[i, k]`.

=== "C"

    The call writes into output arrays the caller allocates, in the order its prototype gives them. Each call below gives their sizes and layouts.

### Errors

=== "JavaScript"

    A wrong argument throws a `TypeError` that names it, such as `layer 0 needs {n, d}`, `pol must be 's', 'p' or 'avg'` or `unknown option 'polarization'; the options are angle and pol`. So does a key the stack, a layer or a medium does not take, so a misspelled `k` cannot pass as a lossless layer: `layer 0 has 'kappa'; a layer takes n, k and d`.

=== "Python"

    A wrong argument raises a `TypeError` that names it, such as `layer 0 needs {n, d}`, and so does a key the stack, a layer or a medium does not take: `layer 0 has 'kappa'; a layer takes n, k and d`. An unknown keyword, or a needle scan without `candidates`, raises Python's own `TypeError`.

=== "C"

    Each count must match its array. The mixed power calls check flag values, but C cannot check buffer lengths. A call that cannot allocate its working memory writes NaN to its outputs; `tmm_deposition_spectra` returns 0 instead, and `tmm_growing_stack_create` returns `NULL`.

## R, T and A

### `rta`

For a thick plate, see [Incoherent layers](#incoherent-layers).

=== "JavaScript"

    `rta(stack, wavelength, options?)`

    ```js
    const { R, T, A } = rta(stack, 550, { pol: 's' });
    ```

=== "Python"

    `rta(stack, wavelength, *, angle=0.0, pol="avg")`

    ```python
    result = tmmcore.rta(stack, 550, pol="s")   # result["R"], result["T"], result["A"]
    ```

=== "C"

    ```c
    void tmm_rta(double lambda_nm, double theta_deg, int pol,
                 double n0_re, double n0_im, double ns_re, double ns_im,
                 const double *layers, int N, double *out);
    ```

    `out` takes R, T and A.

=== "Rust"

    `rta(&stack, wavelength_nm, options)` returns `Rta` with `reflectance`, `transmittance` and `absorptance`. Use `RtaOptions::default()` for normal incidence and the s/p mean.

**Returns** `R`, `T` and `A`: reflectance, transmittance into the substrate, and the absorptance of the layers, each a fraction of the incident irradiance.

$A$ is the net irradiance entering the front of the stack less the irradiance leaving it into the substrate (Macleod, Eq. 2.120), so it is what the layers absorb. For a passive coherent stack in a transparent incident medium, $R + T + A = 1$ to rounding. This identity alone cannot establish the accuracy of R and T.

With an absorbing incident medium they need not sum to one. The incident and reflected waves interfere in the irradiance of the incident medium, and

$$R + T + A = 1 + 2\,\frac{\mathrm{Im}\,\eta_0}{\mathrm{Re}\,\eta_0}\,\mathrm{Im}(r)$$

in tmmcore's sign convention. $T$ can then exceed one: Macleod finds $T = 1 + k_0^2/n_0^2$ for a surface whose admittance is the complex conjugate of the incident one (Eq. 2.84). See [Accuracy checks](validation.md#an-absorbing-incident-medium).

### `rtaSpectrum`

R, T and A over a wavelength grid, s and p in one pass.

=== "JavaScript"

    `rtaSpectrum(stack, wavelengths, options?)`

    ```js
    const { R, Rs, Rp } = rtaSpectrum(stack, wavelengths, { angle: 45 });
    ```

=== "Python"

    `rta_spectrum(stack, wavelengths, *, angle=0.0, pol="avg", threads=1)`

    The optional [`threads` keyword](python.md#threads-for-one-spectrum) limits native workers for this spectrum, including the caller. It takes a positive integer and also works on `rta_spectrum_polarized` and `rta_spectrum_mixed`.

    ```python
    spectrum = tmmcore.rta_spectrum(stack, wavelengths, angle=45)   # spectrum["Rs"], spectrum["Rp"]
    ```

=== "C"

    ```c
    void tmm_rta_spectrum(const double *lambdas, int nLam,
                          const double *theta_deg, int nTheta,
                          const double *n0arr, const double *nsarr,
                          const double *matNK, const double *thick, int N,
                          double *outRs, double *outTs, double *outAs,
                          double *outRp, double *outTp, double *outAp);
    ```

    It takes no `pol` and writes s and p, `nLam` values to each output.

    Native builds also offer a [threaded call](c.md#threads-for-one-spectrum).

    ```c
    int tmm_rta_spectrum_threaded(const double *lambdas, int nLam,
                                  const double *theta_deg, int nTheta, int pol,
                                  const double *n0arr, const double *nsarr,
                                  const double *matNK, const double *thick, int N,
                                  const double *incoherent, int threads,
                                  double *outR, double *outT, double *outA,
                                  double *outRp, double *outTp, double *outAp);
    ```

    Pass `pol = -1` for s followed by p. For s alone (`0`) or p alone (`1`), use the first three outputs and pass `NULL` for the last three. Use `NULL` for a coherent stack or pass the [layer mask](#incoherent-layers). Each output needs its own buffer, separate from the inputs. The return value counts wavelength ranges. An invalid thread limit, polarization or mask, or failure to allocate scratch space, gives 0 and fills the requested outputs with NaN.

=== "Rust"

    `rta_spectrum(&stack, wavelengths_nm, options)` returns `RtaSpectrum`. Its `rta` field holds the requested channels, and `s` and `p` hold the individual polarizations. Use `GridValues` for the indices and the angle.

**Returns** `R`, `T` and `A` for the `pol` asked, and the s and p values they come from: `Rs`, `Ts`, `As`, `Rp`, `Tp` and `Ap`.

### Trying different thicknesses

For one spectrum use [`rtaSpectrum`](#rtaspectrum) directly. When an optimizer or a tolerance study changes only the thicknesses, you can prepare the grid and indices once. Preparation copies the wavelengths, angles, media, layer indices and any [incoherent layer flags](#incoherent-layers). Later edits to the inputs leave this copy unchanged.

Each evaluation takes a **complete set of thicknesses in nm**, one per layer starting at the incident side. These replace the original thicknesses for that call. A marked layer at zero thickness becomes incoherent again when you give it a positive thickness. Results have the same channels and wavelength order as the ordinary spectrum call. Later evaluations leave earlier results intact when you use separate output buffers.

The examples use a stack with two layers and try different thicknesses of the first layer.

=== "JavaScript and WebAssembly"

    ```js
    import { prepareRtaSpectrum } from 'tmmcore';

    const band = prepareRtaSpectrum(stack, wavelengths, { angle: 45 });
    try {
        for (const d of [55, 58.5, 62]) {
            const { R, T, A } = band.evaluate([d, 94.2]);
            console.log(d, R, T, A);
        }
    } finally {
        band.free();
    }
    ```

    On a WebAssembly instance call `kernel.prepareRtaSpectrum(stack, wavelengths, options)`. For a separate mask use `prepareRtaSpectrumMixed(stack, incoherent, wavelengths, options)`. Options are the same as for `rtaSpectrum`.

=== "Python"

    ```python
    with tmmcore.prepare_rta_spectrum(stack, wavelengths, angle=45) as band:
        for d in [55, 58.5, 62]:
            result = band.evaluate([d, 94.2])
            print(d, result["R"], result["T"], result["A"])
    ```

    `prepare_rta_spectrum(stack, wavelengths, *, angle=0.0, pol="avg")` returns a `PreparedRtaSpectrum`. For a separate mask use `prepare_rta_spectrum_mixed(stack, incoherent, wavelengths, *, angle=0.0, pol="avg")`. A `with` block calls `close()` on exit.

    `evaluate(thicknesses, *, threads=1)` accepts a list or a one-dimensional NumPy array. A contiguous float64 array avoids conversion. Set [`threads`](python.md#threads-for-one-spectrum) for each evaluation independently.

=== "Rust"

    ```rust
    use tmmcore::{GridValues, RtaOptions, prepare_rta_spectrum};

    let options = RtaOptions { angle_deg: GridValues::Constant(45.0), ..Default::default() };
    let band = prepare_rta_spectrum(&stack, &wavelengths_nm, options)?;
    for d in [55.0, 58.5, 62.0] {
        let result = band.evaluate(&[d, 94.2])?;
        println!("{d} nm, R = {:?}", result.rta.reflectance);
    }
    ```

    `prepare_rta_spectrum_mixed(&stack, &incoherent, &wavelengths_nm, options)?` accepts a boolean mask. Both constructors return an owned `PreparedRtaSpectrum` on success. Its `evaluate` method takes `&[f64]` and returns `Result<RtaSpectrum, TmmError>`.

=== "C"

    ```c
    tmm_prepared_rta_spectrum *tmm_prepare_rta_spectrum(
        const double *lambdas, int nLam, const double *theta_deg, int nTheta,
        const double *n0arr, const double *nsarr, const double *matNK, int N,
        const double *incoherent);
    int tmm_prepared_rta_spectrum_evaluate(
        const tmm_prepared_rta_spectrum *handle, const double *thick, int N, int threads,
        double *outRs, double *outTs, double *outAs,
        double *outRp, double *outTp, double *outAp);
    void tmm_prepared_rta_spectrum_free(tmm_prepared_rta_spectrum *handle);
    ```

    Use the [ordinary spectrum layout](c.md#a-spectrum). Pass `NULL` for a coherent stack or an array of `N` mask values. Creation returns `NULL` for invalid dimensions, an invalid mask or allocation failure. Supply `N` thicknesses, a positive [thread limit](c.md#threads-for-one-spectrum) and six separate buffers of `nLam` doubles. Evaluation returns the number of wavelength ranges used, or zero on failure. Free the handle after the last call.

### `rtaSpectrumPolarized`

For a coherent stack, compute just one linear polarization over the whole band. Specify s or p even at normal incidence. The result contains three arrays in wavelength order. For natural light or both polarizations, use [`rtaSpectrum`](#rtaspectrum).

=== "JavaScript"

    ```js
    import { rtaSpectrumPolarized } from 'tmmcore';

    const { R, T, A } = rtaSpectrumPolarized(stack, wavelengths, { angle: 45, pol: 'p' });
    ```

    A WebAssembly instance exposes the same method.

=== "Python"

    ```python
    result = tmmcore.rta_spectrum_polarized(stack, wavelengths, angle=45, pol="p")
    R, T, A = result["R"], result["T"], result["A"]
    ```

=== "C"

    ```c
    void tmm_rta_spectrum_polarized(const double *lambdas, int nLam,
                                    const double *theta_deg, int nTheta, int pol,
                                    const double *n0arr, const double *nsarr,
                                    const double *matNK, const double *thick, int N,
                                    double *outR, double *outT, double *outA);
    ```

    Set `pol` to 0 for s or 1 for p. Allocate `nLam` doubles per output.

=== "Rust"

    ```rust
    let p = rta_spectrum_polarized(&stack, &wavelengths, angle, Polarization::P)?;
    ```

    The [complete example](https://github.com/aai2k/tmmcore/blob/main/rust/examples/band.rs) builds a `SpectralStack` with `GridValues` indices and sets `angle` to `GridValues::Constant(45.0)`. The returned `PolarizedSpectrum` contains `reflectance`, `transmittance` and `absorptance`.

### Incoherent layers

Use a mixed stack when light returning from a back face reaches the detector but its interference fringes are unresolved. Put the glass in the layer list, with its thickness in nm. The medium after the last coating is the `substrate`.

The point and spectrum calls take the same mask. Supply one flag per layer, starting at the illuminated face. Mark each thick layer `true` and leave the thin films coherent. A mask of all `false` gives the ordinary coherent result.

=== "JavaScript"

    ```js
    import { rtaMixed, rtaSpectrumMixed } from 'tmmcore';

    const plate = { incident: 1, substrate: 1,
        layers: [{ n: 1.38, d: 99.64 }, { n: 1.52, d: 1e6 }] };
    const mask = [false, true];
    const point = rtaMixed(plate, mask, 550, { angle: 45 });
    const grid = rtaSpectrumMixed(plate, mask, [450, 550, 650], { angle: 45 });
    ```

    Both calls are also available on the WebAssembly instance. Alternatively, mark the glass layer with `incoherent: true` and call `rta` or `rtaSpectrum` without a mask.

=== "Python"

    ```python
    import tmmcore

    plate = {"incident": 1, "substrate": 1,
             "layers": [{"n": 1.38, "d": 99.64}, {"n": 1.52, "d": 1e6}]}
    mask = [False, True]
    point = tmmcore.rta_mixed(plate, mask, 550, angle=45)
    grid = tmmcore.rta_spectrum_mixed(plate, mask, [450, 550, 650], angle=45)
    ```

    Alternatively, set `"incoherent": True` on the glass layer and call `rta` or `rta_spectrum` without a mask.

=== "C"

    The mixed functions add one argument after the layer count `N`. Pass `N` doubles, `0.0` for a film and `1.0` for a thick layer. A null mask treats every layer as coherent. Other flag values produce NaN.

    ```c
    void tmm_rta_mixed(double lambda_nm, double theta_deg, int pol,
                       double n0_re, double n0_im, double ns_re, double ns_im,
                       const double *layers, int N, const double *incoherent,
                       double *out);

    void tmm_rta_spectrum_mixed(const double *lambdas, int nLam,
                                const double *theta_deg, int nTheta,
                                const double *n0arr, const double *nsarr,
                                const double *matNK, const double *thick, int N,
                                const double *incoherent,
                                double *outRs, double *outTs, double *outAs,
                                double *outRp, double *outTp, double *outAp);
    ```

    See the [complete C example](c-examples.md#a-coated-plate-with-a-bare-back-face).

=== "Rust"

    Use `rta_mixed(&stack, &mask, wavelength_nm, options)` or `rta_spectrum_mixed(&stack, &mask, wavelengths_nm, options)`. The mask is a slice of `bool`. A length mismatch returns `TmmError::GridLength`.

    ```rust
    let mask = [false, true];
    let point = rta_mixed(&plate, &mask, 550.0, options)?;
    ```

    The [Rust example](rust-examples.md#a-coated-plate-at-45) builds a spectral stack with both faces coated.

**Results** have the same fields as the corresponding coherent calls. The kernel sums the returns in s and p separately, then averages for natural light. Each coherent group retains phase internally. The single-pass loss uses the imaginary part of the normal wavevector, including at oblique incidence. At or beyond total internal reflection a lossless incoherent layer passes no normal power.

With an absorbing incident medium, only the reflection from the first coherent group interferes with the incident beam. The correction to the incident power uses that group’s amplitude.

Use either a mask or flags on the layers. Only power calls support incoherent layers. For the single-polarization spectrum, phase, derivatives, needle scans and monitoring, supply a coherent stack. Partial coherence and wedged plates are outside this model. The sum assumes that power decreases on each round trip. It cannot describe lasing or saturation. Absorptance is clamped at zero.

!!! note "When to keep a gap coherent"

    A layer is incoherent only if the measurement averages out its round-trip phase. Thickness alone does not guarantee this. Keep a gap coherent for evanescent coupling near total internal reflection. Treating a weakly absorbing gap there as independent beams can give an unphysical sum of R and T above one.

See Macleod, *Thin-Film Optical Filters*, 5th ed., §2.14, pp. 60-63, and [Byrnes, Eqs. 25-30](https://arxiv.org/pdf/1603.02720#page=12) for the irradiance sum and the attenuation on one pass.

## Amplitudes and fields

For one **coherent** stack, choose s or p at one wavelength. JavaScript and Python default to s at normal incidence. The following examples use the two films on glass from the [start of the page](#api-reference). The depth profile has 121 samples, with one sample at the interface between the films.

=== "JavaScript"

    ```js
    import { coefficients, interfaceAdmittances, fieldProfile } from 'tmmcore';

    const options = { angle: 45, pol: 'p' };
    const c = coefficients(stack, 550, options);
    const y = interfaceAdmittances(stack, 550, options);
    const field = fieldProfile(stack, 550, { ...options, pointsPerLayer: 60 });
    console.log(c.reflection, c.rta.R, y.interfaces[0], field.e2[0]);
    ```

    WebAssembly uses the same method names. Each complex value is a `[re, im]` pair. The profile returns `zNm`, `e2`, `e2Tangential`, `e2Normal`, `layerBoundsNm` and `layerCount`.

=== "Python"

    ```python
    options = dict(angle=45, pol="p")
    c = tmmcore.coefficients(stack, 550, **options)
    y = tmmcore.interface_admittances(stack, 550, **options)
    field = tmmcore.field_profile(stack, 550, points_per_layer=60, **options)
    print(c["reflection"], c["rta"]["R"], y["interfaces"][0], field["e2"][0])
    ```

    The field dictionary contains `z_nm`, `e2`, `e2_tangential`, `e2_normal`, `layer_bounds_nm` and `layer_count`.

=== "C"

    ```c
    double c[10], y[6 + 6 * 2], field[4 * 121 + 3];
    tmm_coefficients(550, 45, 1, 1, 0, 1.52, 0, layers, 2, c);
    int ny = tmm_interface_admittances(550, 45, 1, 1, 0, 1.52, 0, layers, 2, y);
    int nf = tmm_field_profile(550, 45, 1, 1, 0, 1.52, 0, layers, 2, 60, field);
    ```

    `c` contains two doubles each for r and t, one log scale, two for the incident admittance, then R, T and A. The other functions return the number of active layers $M$ or $-1$ on failure. Allocate for all $N$ input layers unless you have already counted positive thicknesses.

    * `y` holds the incident and substrate admittances, $M+1$ interface values, then the admittance and phase thickness of each active layer. All are complex pairs, for $6+6M$ doubles.
    * `field` holds four rows of $S$ doubles for depth, resultant intensity, tangential intensity and normal intensity, then $M+1$ boundary depths.

=== "Rust"

    Use a point `Stack` with complex indices for this calculation.

    ```rust
    use tmmcore::{Complex64, Layer, Polarization, Stack, coefficients,
        field_profile, interface_admittances};

    let film = |n, d| Layer { index: Complex64::new(n, 0.0), thickness_nm: d };
    let stack = Stack {
        incident: Complex64::new(1.0, 0.0),
        substrate: Complex64::new(1.52, 0.0),
        layers: &[film(2.35, 58.5), film(1.46, 94.2)],
    };
    let c = coefficients(550.0, 45.0, Polarization::P, &stack)?;
    let y = interface_admittances(550.0, 45.0, Polarization::P, &stack)?;
    let field = field_profile(550.0, 45.0, Polarization::P, &stack, 60)?;
    println!("{} {} {} {}", c.reflection, c.rta.reflectance, y.interfaces[0], field.e2[0]);
    ```

**Complex amplitudes.** The result contains `reflection`, `transmission`, the transmission log scale, incident admittance and `rta`. For [opaque stacks](#opaque-layers), multiply the stored amplitude by the exponential of the negative log scale to recover the physical $t$. The stored amplitude retains its phase even when the physical magnitude underflows. Use [coefficient jets](#coefficient-jets) for frequency derivatives.

**Admittance.** `interfaces[0]` looks into the coating from the incident side. The last entry is the substrate admittance. Each active layer also has a tilted admittance and its full complex phase thickness in radians. A p admittance can have a pole at the exact critical angle.

**Depth.** Only layers of positive thickness count. For $M$ such layers and $P$ subdivisions per layer, $S=1+M\max(2,P)$. JavaScript and Python default to 100 subdivisions. Depth starts at the front surface in nm. At a shared boundary the normal component belongs to the preceding layer. A bare substrate gives one sample. For natural light with a transparent incident medium, add the tangential and normal squared components for each polarization and take the mean of those two sums. This gives the mean-square electric field relative to the incident beam. Averaging the two `e2` values instead gives the mean of the squared semimajor axes.

**Field normalization.** The incident wave has unit scalar amplitude. Its tangential electric field is 1 for s and $\cos\theta_0$ for p. The resultant `e2` is the squared semimajor axis of the local field ellipse. In a transparent incident medium the incident value is one. In an absorbing incident medium the p wave can itself be elliptical, so even a perfectly matched interface can give `e2` different from one.

## Ellipsometry

Use `ellipsometry` for reflection Ψ and Δ at one wavelength. The spectrum call evaluates the whole band at once. For a thickness fit, the Jacobian calls return both angles and both sets of analytic derivatives in the same pass.

These calls take a **coherent** stack with the same indices and thicknesses as [R, T and A](#r-t-and-a). Supply one angle from the normal in degrees (default 0°) or, for a spectrum, one per wavelength. Both polarizations are computed internally. You can use sampled $n$ and $k$ directly, without frequency derivatives.

=== "JavaScript"

    ```js
    import {
        ellipsometry, ellipsometrySpectrum,
        ellipsometryJacobian, ellipsometryJacobianSpectrum,
    } from 'tmmcore';

    const options = { angle: 70, deltaConvention: 'azzam' };
    const { psiDeg, deltaDeg } = ellipsometry(stack, 632.8, options);
    const angles = ellipsometrySpectrum(stack, wavelengths, options);
    const point = ellipsometryJacobian(stack, 632.8, options);
    const fit = ellipsometryJacobianSpectrum(stack, wavelengths, options);
    ```

    Each method also works on a WebAssembly instance. `psiDeg` and `deltaDeg` are numbers at one wavelength or `Float64Array`s for a spectrum. The Jacobian adds the layer count `N` and two `Float64Array`s, `dPsiDd` and `dDeltaDd`. Read layer `j` at index `j` for one wavelength or `i * fit.N + j` for wavelength `i`.

=== "Python"

    ```python
    import tmmcore

    options = dict(angle=70, delta_convention="azzam")
    angles = tmmcore.ellipsometry(stack, 632.8, **options)
    band = tmmcore.ellipsometry_spectrum(stack, wavelengths, **options)
    point = tmmcore.ellipsometry_jacobian(stack, 632.8, **options)
    fit = tmmcore.ellipsometry_jacobian_spectrum(stack, wavelengths, **options)
    ```

    Each dictionary contains `psi_deg` and `delta_deg` as floats or one-dimensional NumPy arrays. The Jacobian adds the layer count `N` and two arrays, `d_psi_dd` and `d_delta_dd`, of shape `(N,)` or `(n_wavelengths, N)`. For example, `fit["d_psi_dd"][:, 0]` gives the effect of the first layer on Ψ across the band.

=== "Rust"

    ```rust
    use tmmcore::{
        DeltaConvention, EllipsometryOptions, GridValues,
        ellipsometry, ellipsometry_spectrum,
        ellipsometry_jacobian, ellipsometry_jacobian_spectrum,
    };

    let point = EllipsometryOptions {
        angle_deg: 70.0, delta_convention: DeltaConvention::Azzam,
    };
    let grid = EllipsometryOptions {
        angle_deg: GridValues::Constant(70.0), delta_convention: DeltaConvention::Azzam,
    };
    let angles = ellipsometry(&stack, 632.8, point)?;
    let slopes = ellipsometry_jacobian(&stack, 632.8, point)?;
    let band = ellipsometry_spectrum(&spectral_stack, &wavelengths_nm, grid)?;
    let fit = ellipsometry_jacobian_spectrum(&spectral_stack, &wavelengths_nm, grid)?;
    ```

    The point calls take a `Stack` and return `Ellipsometry` or `EllipsometryJacobian` on success. Grid calls take a `SpectralStack` and return `EllipsometrySpectrum` or `EllipsometryJacobianSpectrum`. The fields `psi_deg` and `delta_deg` are `f64` or `Vec<f64>`. The Jacobian adds `n_layers`, `d_psi_dd` and `d_delta_dd`. Index each derivative vector by layer or by `i * fit.n_layers + j` for wavelength `i` and layer `j`.

=== "C"

    ```c
    void tmm_ellipsometry(double lambda_nm, double theta_deg, int convention,
        double n0_re, double n0_im, double ns_re, double ns_im,
        const double *layers, int N, double *base);
    void tmm_ellipsometry_spectrum(const double *lambdas, int nLam,
        const double *theta_deg, int nTheta, int convention,
        const double *n0arr, const double *nsarr,
        const double *matNK, const double *thick, int N, double *base);
    void tmm_ellipsometry_jacobian(double lambda_nm, double theta_deg, int convention,
        double n0_re, double n0_im, double ns_re, double ns_im,
        const double *layers, int N, double *dPsiDd, double *dDeltaDd, double *base);
    void tmm_ellipsometry_jacobian_spectrum(const double *lambdas, int nLam,
        const double *theta_deg, int nTheta, int convention,
        const double *n0arr, const double *nsarr,
        const double *matNK, const double *thick, int N,
        double *dPsiDd, double *dDeltaDd, double *base);
    ```

    Use the [usual C input arrays](c.md#a-spectrum). Allocate two doubles per wavelength in `base`, in the order `[Ψ, Δ]`. Allocate `N` doubles per wavelength in each derivative array. Wavelength `i`, layer `j` is at `i * N + j`.

### Choosing a Δ convention

Ψ is $\operatorname{atan2}(|r_p|, |r_s|)$ in degrees, between 0° and 90°. The [amplitudes](#amplitudes-and-fields) use the tangential electric field, so the ellipsometric ratio includes a minus sign. See Macleod, *Thin-Film Optical Filters*, 5th ed., Eqs. 14.17 and 16.2.

| JavaScript and Python | Rust | C | Δ in degrees, wrapped into $[0°,360°)$ |
|---|---|---|---|
| `reversed` (default) | `DeltaConvention::Reversed` | `0` | $\arg r_p - \arg r_s + 180°$ |
| `azzam` | `DeltaConvention::Azzam` | `1` | $\arg r_s - \arg r_p + 180°$ |

The [oxide on silicon example](examples.md#ellipsometry-of-an-oxide-on-silicon) uses `azzam`. At normal incidence with nonzero reflection, both conventions give Ψ = 45° and Δ = 180°.

Thickness derivatives are in **degrees per nm**. Changing convention reverses the Δ slope and leaves the Ψ slope unchanged. The Δ derivative follows the continuous phase through 360°. When fitting measurements, wrap the difference into $[-180°,180°)$ before using it as a residual.

A zero-thickness layer keeps the derivative for growth from zero. A negative or NaN thickness contributes zero slope. If either reflection amplitude vanishes exactly, Δ and both sets of derivatives are NaN. Ψ is 0° for zero p reflection, 90° for zero s reflection and NaN if both vanish. The kernel recognizes an exactly uniform medium even at oblique incidence. Near a reflection zero, small changes can produce large Δ slopes.

## Thickness derivatives

For coherent stacks the derivatives come directly from the characteristic-matrix product. They are the derivatives of what `rta` computes, [opaque layers](#opaque-layers) included, and [Accuracy checks](validation.md#derivatives-against-finite-differences) checks them against finite differences.

They line up with the layers as given. A layer of zero thickness keeps its derivative, the rate at which the spectrum moves as that layer starts to grow. A layer of negative or NaN thickness is absent, and its derivatives are zero. With `pol: 'avg'` the derivatives are the mean of the s and p ones.

### `jacobian`

=== "JavaScript"

    `jacobian(stack, wavelength, options?)`

    ```js
    import { jacobian } from 'tmmcore';

    const { R, dRdd } = jacobian(stack, 550, { pol: 's' });   // dRdd[j] = ∂R/∂d_j, in 1/nm
    ```

=== "Python"

    `jacobian(stack, wavelength, *, angle=0.0, pol="avg")`

    ```python
    dRdd = tmmcore.jacobian(stack, 550, pol="s")["dRdd"]   # dRdd[j] = ∂R/∂d_j, in 1/nm
    ```

=== "C"

    ```c
    void tmm_jacobian(double lambda_nm, double theta_deg, int pol,
                      double n0_re, double n0_im, double ns_re, double ns_im,
                      const double *layers, int N,
                      double *dRdd, double *dTdd, double *dAdd, double *base);
    ```

    `base` takes R, T and A.

=== "Rust"

    `jacobian(&stack, wavelength_nm, options)` returns `Jacobian`. Its `rta` field holds the powers, and `d_reflectance`, `d_transmittance` and `d_absorptance` have one derivative per layer.

**Returns** `R`, `T`, `A` and `N`, and `dRdd`, `dTdd` and `dAdd`, the derivatives in each layer's thickness, `N` values each.

The spectrum comes with its derivatives, so a Gauss-Newton or Levenberg-Marquardt step costs one evaluation rather than $N + 1$. See the [refinement example](examples.md#refinement-with-the-analytic-jacobian).

### `jacobianSpectrum`

The Jacobian at every wavelength of a grid.

=== "JavaScript"

    `jacobianSpectrum(stack, wavelengths, options?)`

    The derivatives are flat: wavelength `i`, layer `k` at `[i * N + k]`.

=== "Python"

    `jacobian_spectrum(stack, wavelengths, *, angle=0.0, pol="avg")`

    The derivatives have the shape (nLam, N): wavelength `i`, layer `k` at `[i, k]`.

=== "C"

    ```c
    void tmm_jacobian_spectrum(const double *lambdas, int nLam,
                               const double *theta_deg, int nTheta, int pol,
                               const double *n0arr, const double *nsarr,
                               const double *matNK, const double *thick, int N,
                               double *dRdd, double *dTdd, double *dAdd, double *base);
    ```

    The derivatives are nLam × N, `[wavelength][layer]`, and `base` takes R, T and A at each wavelength, nLam × 3.

=== "Rust"

    `jacobian_spectrum(&stack, wavelengths_nm, options)` returns `JacobianSpectrum`. Its derivative arrays use wavelength-major order, with layer `k` at wavelength `i` at `i * n_layers + k`.

**Returns** R, T and A over the grid, `dRdd`, `dTdd` and `dAdd` with nLam × N values each, and `N`.

### `hessian`

=== "JavaScript"

    `hessian(stack, wavelength, options?)`

    ```js
    import { hessian } from 'tmmcore';

    const { d2Rdd } = hessian(stack, 550, { pol: 's' });   // d2Rdd[i][j] = ∂²R/∂d_i∂d_j
    ```

    The second derivatives are `N` rows of `N`.

=== "Python"

    `hessian(stack, wavelength, *, angle=0.0, pol="avg")`

    ```python
    d2Rdd = tmmcore.hessian(stack, 550, pol="s")["d2Rdd"]   # d2Rdd[i, j] = ∂²R/∂d_i∂d_j
    ```

=== "C"

    ```c
    void tmm_hessian(double lambda_nm, double theta_deg, int pol,
                     double n0_re, double n0_im, double ns_re, double ns_im,
                     const double *layers, int N,
                     double *dRdd, double *dTdd, double *dAdd,
                     double *d2Rdd, double *d2Tdd, double *d2Add, double *base);
    ```

    The second derivatives are `N` × `N`, row-major.

=== "Rust"

    `hessian(&stack, wavelength_nm, options)` returns `Hessian` with a `jacobian` and `d2_reflectance`, `d2_transmittance` and `d2_absorptance`. Each second-derivative array is a row-major square matrix.

**Returns** the fields of `jacobian`, and the second derivatives `d2Rdd`, `d2Tdd` and `d2Add`, N × N each and symmetric. The cost is $O(N^2)$ small-matrix operations. See the [tolerance example](examples.md#what-thickness-errors-cost-from-the-exact-hessian).

### `hessianSpectrum`

The Hessian at every wavelength of a grid.

=== "JavaScript"

    `hessianSpectrum(stack, wavelengths, options?)`

    The second derivatives are flat: wavelength `i` and layers `j`, `k` at `[(i * N + j) * N + k]`.

=== "Python"

    `hessian_spectrum(stack, wavelengths, *, angle=0.0, pol="avg")`

    The second derivatives have the shape (nLam, N, N): wavelength `i` and layers `j`, `k` at `[i, j, k]`.

=== "C"

    ```c
    void tmm_hessian_spectrum(const double *lambdas, int nLam,
                              const double *theta_deg, int nTheta, int pol,
                              const double *n0arr, const double *nsarr,
                              const double *matNK, const double *thick, int N,
                              double *dRdd, double *dTdd, double *dAdd,
                              double *d2Rdd, double *d2Tdd, double *d2Add, double *base);
    ```

    The second derivatives are nLam × N × N, `[wavelength][layer][layer]`.

=== "Rust"

    `hessian_spectrum(&stack, wavelengths_nm, options)` returns `HessianSpectrum`. Its `jacobian` is in wavelength order and each second-derivative array is wavelength-major, with a row-major matrix per wavelength.

**Returns** the fields of `jacobianSpectrum`, and `d2Rdd`, `d2Tdd` and `d2Add` with nLam × N × N values each.

## Needle scan

The derivatives of R, T and A for inserting a layer of zero thickness of a candidate material, at every interface of the stack at once and, if asked, inside its layers. This is the analytic P-function of Tikhonravov et al. (*Appl. Opt.* **35**, 5493, 1996), the $d \to 0$ limit of the numerical method of Sullivan and Dobrowolski (*Appl. Opt.* **35**, 5484, 1996), so it needs no trial thickness and no second evaluation.

### `needleScan`

=== "JavaScript"

    `needleScan(stack, wavelength, options)`

    ```js
    import { needleScan } from 'tmmcore';

    const scan = needleScan(stack, 550, { pol: 's', candidates: [2.35, 1.46] });
    // scan.gaps[position][candidate] = { dR, dT, dA }
    ```

    `intra[k][i]` is `{ frac, perCand }` for a needle inside layer `k` at fraction `fractions[i]`, with `perCand` shaped like an entry of `gaps`.

=== "Python"

    `needle_scan(stack, wavelength, *, candidates, fractions=(), angle=0.0, pol="avg")`

    ```python
    scan = tmmcore.needle_scan(stack, 550, pol="s", candidates=[2.35, 1.46])
    # scan["gaps"]["dR"][position, candidate]
    ```

    `gaps` and `intra` are each a dict of `dR`, `dT` and `dA`, arrays of shape (N + 1, nCand) in `gaps` and (N, nFrac, nCand) in `intra`.

=== "C"

    ```c
    void tmm_needle_scan(double lambda_nm, double theta_deg, int pol,
                         double n0_re, double n0_im, double ns_re, double ns_im,
                         const double *layers, int N,
                         const double *candNs, int nCand,
                         const double *fracs, int nFrac,
                         double *base, double *gaps, double *intra);
    ```

    `base` takes R, T and A. `gaps` is (N + 1) × nCand × 3, `[position][candidate][dR, dT, dA]`. `intra` is N × nFrac × nCand × 3, `[layer][fraction][candidate][dR, dT, dA]`, and is not written when `nFrac` is 0.

=== "Rust"

    `needle_scan(&stack, wavelength_nm, options)` takes `NeedleOptions`. Use `NeedleOptions::new(&candidates)` for the interfaces, or also set `fractions` to scan inside layers. The result holds `rta`, `gaps[interface][candidate]` and `intra[layer][fraction][candidate]`.

**Returns** `R`, `T`, `A`, `gaps`, `intra` and `N`.

- `gaps` holds `dR`, `dT` and `dA`, per nm of needle, for each candidate at each of the $N + 1$ interfaces: 0 is in front of the first layer and `N` against the substrate. Insert where the derivative of your merit function is negative.
- `intra` holds the same for a needle inside each layer at each of `fractions`. Fractions 0 and 1 give the interfaces either side of the layer.

The positions count the layers as given, zero-thickness ones included. A needle of a layer's own material at its boundary is that layer made thicker, so `dR` in `gaps` at interface 0 for a candidate with layer 0's index equals `dRdd[0]` from `jacobian`; the two are computed independently. With `pol: 'avg'` the derivatives are the mean of the s and p ones. See the [needle example](examples.md#the-needle-p-function-where-the-next-layer-goes).

### `needleScanSpectrum`

The needle scan at every wavelength of a grid, where a candidate's `n` and `k` may also be one value per wavelength.

=== "JavaScript"

    `needleScanSpectrum(stack, wavelengths, options)`

    `gaps` and `intra` are each `{ dR, dT, dA }` of flat, wavelength-major lists: wavelength `i`, interface `p` and candidate `c` at `[(i * (N + 1) + p) * nCand + c]` in `gaps`, and wavelength `i`, layer `k`, fraction `f` and candidate `c` at `[((i * N + k) * nFrac + f) * nCand + c]` in `intra`.

=== "Python"

    `needle_scan_spectrum(stack, wavelengths, *, candidates, fractions=(), angle=0.0, pol="avg")`

    `gaps` and `intra` hold arrays of shape (nLam, N + 1, nCand) and (nLam, N, nFrac, nCand).

=== "C"

    ```c
    void tmm_needle_scan_spectrum(const double *lambdas, int nLam,
                                  const double *theta_deg, int nTheta, int pol,
                                  const double *n0arr, const double *nsarr,
                                  const double *matNK, const double *thick, int N,
                                  const double *candNK, int nCand,
                                  const double *fracs, int nFrac,
                                  double *base, double *gaps, double *intra);
    ```

    The outputs are those of `tmm_needle_scan` at each wavelength in turn: `base` nLam × 3, `gaps` nLam × (N + 1) × nCand × 3 and `intra` nLam × N × nFrac × nCand × 3.

=== "Rust"

    `needle_scan_spectrum(&stack, wavelengths_nm, options)` returns one `NeedleScan` per wavelength. Candidate indices use `GridValues::Constant` or `GridValues::Samples`.

**Returns** R, T and A over the grid, `gaps`, `intra` and `N`.

## Phase, GD, GDD and TOD

Phase, group delay, group delay dispersion and third-order dispersion of r and t. They depend on how each index changes with frequency, so these calls take an index as a number, which has no dispersion, or as a [jet](#indices-as-jets) that carries it.

GD, GDD and TOD are exact frequency derivatives at the wavelength asked, from the frequency derivatives of the characteristic matrix. No phase unwrapping and no wavelength stencil is involved, so a value does not depend on the grid around it.

### `phase`

=== "JavaScript"

    `phase(stack, wavelength, options?)`

    ```js
    import { phase } from 'tmmcore';

    const { r, t } = phase(stack, 800, { pol: 's' });   // r.gdd: GDD on reflection, in fs²
    ```

    `r` and `t` are each `{ phaseRad, phaseDeg, gd, gdd, tod, magnitudeSquared }`, or `null`.

=== "Python"

    `phase(stack, wavelength, *, pol=None, angle=None, sine=None)`

    ```python
    r = tmmcore.phase(stack, 800, pol="s")["r"]   # r["gdd"]: GDD on reflection, in fs²
    ```

    `r` and `t` are each a dict of `phase_rad`, `phase_deg`, `gd`, `gdd`, `tod` and `magnitude_squared`, or `None`.

=== "C"

    ```c
    void tmm_phase(double lambda, double theta_deg, int pol,
                   const double *n0jet, const double *nsjet,
                   const double *layerJets, const double *thick, int N,
                   double omega, const double *sinJet, double *out);
    ```

    `omega` is the angular frequency at `lambda`, from `tmm_omega_from_lambda_nm`. `out` takes 10 values: the phase in radians, GD, GDD, TOD and the squared magnitude of r, then the same of t, all five NaN for a side that is `null`.

=== "Rust"

    `phase(&stack, wavelength_nm, options)` takes a `Stack<Jet>` and `PhaseOptions`. It returns `PhaseDispersion` with `r` and `t`. A side whose phase is undefined is `None`.

**Returns** the phase, GD, GDD, TOD and squared magnitude of `r` and of `t`, in the units of [Units and signs](#units-and-signs). A side is `null`, `None` in Python, where that coefficient is exactly zero and has no phase.

Both are also `null` at the exact critical angle of a layer, and at the substrate's critical angle in p. At the substrate's critical angle in s the phase and the squared magnitude come back, and GD, GDD and TOD are NaN.

### `phaseSpectrum`

`phase` at every wavelength of a grid.

=== "JavaScript"

    `phaseSpectrum(stack, wavelengths, options?)`

    `r` and `t` are each `{ phaseRad, gd, gdd, tod, magnitudeSquared }`.

=== "Python"

    `phase_spectrum(stack, wavelengths, *, pol=None, angle=None, sine=None)`

    `r` and `t` are each a dict of `phase_rad`, `gd`, `gdd`, `tod` and `magnitude_squared`.

=== "C"

    ```c
    void tmm_phase_spectrum(const double *lambdas, int nLam,
                            const double *theta_deg, int nTheta, int pol,
                            const double *n0jets, const double *nsjets,
                            const double *matJets, const double *thick, int N,
                            const double *omegas, const double *sinJets, double *out);
    ```

    `omegas` is the angular frequency at each wavelength, and `out` takes the 10 values of `tmm_phase` at each, nLam × 10.

=== "Rust"

    `phase_spectrum(&stack, wavelengths_nm, options)` takes a `SpectralStack<Jet>` and `PhaseGridOptions`. It returns one `PhaseDispersion` per wavelength, with `None` for an undefined side.

**Returns** `r` and `t`, each value with one entry per wavelength, NaN where the coefficient vanishes.

### `phaseJacobian`

The phase quantities and their exact derivatives in every layer's thickness.

=== "JavaScript"

    `phaseJacobian(stack, wavelength, options?)`

    ```js
    import { phaseJacobian } from 'tmmcore';

    const { r } = phaseJacobian(stack, 800, { pol: 's' });   // r.dGdd[j] = ∂GDD/∂d_j, in fs²/nm
    ```

    `r` and `t` each add `dPhaseDeg`, `dGd`, `dGdd`, `dTod` and `dLogMagnitudeSquared` to the fields of `phase`.

=== "Python"

    `phase_jacobian(stack, wavelength, *, pol=None, angle=None, sine=None)`

    ```python
    r = tmmcore.phase_jacobian(stack, 800, pol="s")["r"]   # r["d_gdd"][j] = ∂GDD/∂d_j, in fs²/nm
    ```

    `r` and `t` each add `d_phase_deg`, `d_gd`, `d_gdd`, `d_tod` and `d_log_magnitude_squared` to the fields of `phase`.

=== "C"

    ```c
    void tmm_phase_jacobian(double lambda, double theta_deg, int pol,
                            const double *n0jet, const double *nsjet,
                            const double *layerJets, const double *thick, int N,
                            double omega, const double *sinJet, double *out, double *deriv);
    ```

    `out` is that of `tmm_phase`. `deriv` is 2 × 5 × N, `[side][quantity][layer]`: r, then t, and for each the derivatives of the phase in degrees, GD, GDD, TOD and the log of the squared magnitude.

=== "Rust"

    `phase_jacobian(&stack, wavelength_nm, options)` returns `PhaseJacobian`. Each defined side holds its phase quantities and a `derivatives` value with one entry per layer for each quantity.

**Returns** the fields of `phase`, and the derivatives of the phase in degrees, GD, GDD and TOD, and of ln |r|² or ln |t|², the relative change in intensity, `N` values each. The derivatives line up with the layers as in the [thickness derivatives](#thickness-derivatives), and a GDD fit costs one evaluation per step rather than $N + 1$.

### `phaseJacobianSpectrum`

`phaseJacobian` at every wavelength of a grid, for fitting measured phase quantities such as group delay. For reflection Ψ and Δ, [ellipsometry](#ellipsometry) takes ordinary indices and calculates both polarizations directly.

=== "JavaScript"

    `phaseJacobianSpectrum(stack, wavelengths, options?)`

    The derivatives are flat: wavelength `i`, layer `k` at `[i * N + k]`.

=== "Python"

    `phase_jacobian_spectrum(stack, wavelengths, *, pol=None, angle=None, sine=None)`

    The derivatives have the shape (nLam, N): wavelength `i`, layer `k` at `[i, k]`.

=== "C"

    ```c
    void tmm_phase_jacobian_spectrum(const double *lambdas, int nLam,
                                     const double *theta_deg, int nTheta, int pol,
                                     const double *n0jets, const double *nsjets,
                                     const double *matJets, const double *thick, int N,
                                     const double *omegas, const double *sinJets,
                                     double *out, double *deriv);
    ```

    `out` is that of `tmm_phase_spectrum`, and `deriv` takes the `deriv` of `tmm_phase_jacobian` at each wavelength, nLam × 2 × 5 × N.

=== "Rust"

    `phase_jacobian_spectrum(&stack, wavelengths_nm, options)` returns one `PhaseJacobian` per wavelength. Each defined side has derivative arrays in layer order.

**Returns** `r` and `t`, each the five values of `phaseSpectrum` and the five derivatives with nLam × N values each.

### Coefficient jets

Use [`phase`](#phase) or [`phaseJacobian`](#phasejacobian) for phase, GD, GDD and TOD. Use a coefficient jet when you need the **complex amplitudes** $r$ and $t$ and their first three frequency derivatives, or want to combine coefficients before calculating phase. The inputs describe a coherent stack at one wavelength, with the same polarization and [material jets](#indices-as-jets) as the phase calls.

=== "JavaScript"

    ```js
    import { coefficientJets, coefficientThicknessJets,
             coefficientPhaseDispersion, coefficientPhaseThicknessDerivatives } from 'tmmcore';

    const c = coefficientJets(stack, 550, { angle: 30, pol: 's' });
    const t = coefficientPhaseDispersion(c.transmission, c.transmissionLogScale);
    const j = coefficientThicknessJets(stack, 550, { angle: 30, pol: 's' });
    const dr = coefficientPhaseThicknessDerivatives(j.reflection, j.reflectionThickness);
    ```

    The same four methods run on a WebAssembly instance. The module also keeps the options-based `tmmCoefficientJets` and `tmmCoefficientThicknessJets` for callers that supply their own `wavelengthJet`.

=== "Python"

    ```python
    import tmmcore as tmm

    c = tmm.coefficient_jets(stack, 550, angle=30, pol="s")
    t = tmm.coefficient_phase_dispersion(c["transmission"], c["transmission_log_scale"])
    j = tmm.coefficient_thickness_jets(stack, 550, angle=30, pol="s")
    dr = tmm.coefficient_phase_thickness_derivatives(j["reflection"], j["reflection_thickness"])
    ```

    A jet has four complex entries. The thickness arrays have shape `(N, 4)`.

=== "C"

    The first two calls take the inputs of `tmm_phase`. Each jet uses eight doubles, a real and imaginary pair at each order.

    ```c
    double c[33], phase[5], thickness[16 * N], dr[5 * N]; /* N > 0 */
    tmm_coefficient_jets(550, 30, 0, n0jet, nsjet, layerJets, thick, N, omega, NULL, c);
    tmm_coefficient_phase_dispersion(c + 8, c[16], phase);
    tmm_coefficient_thickness_jets(550, 30, 0, n0jet, nsjet, layerJets, thick, N,
                                   omega, NULL, c, thickness);
    tmm_coefficient_phase_thickness_derivatives(c, thickness, N, dr);
    ```

    Offsets 0, 8, 16, 17 and 25 in `c` hold $r$, $t$, the scalar log scale, and the incident and substrate admittance jets. `thickness` holds all N reflection jets then all N transmission jets. The phase output follows one side of `tmm_phase`, and `dr` holds five rows of N derivatives in the order of `tmm_phase_jacobian`.

=== "Rust"

    ```rust
    use tmmcore::{coefficient_jets, coefficient_thickness_jets,
        coefficient_phase_dispersion, coefficient_phase_thickness_derivatives, Polarization};

    let c = coefficient_jets(550.0, 30.0, Polarization::S, None, &stack)?;
    let t = coefficient_phase_dispersion(&c.transmission, c.transmission_log_scale);
    let j = coefficient_thickness_jets(550.0, 30.0, Polarization::S, None, &stack)?;
    let dr = coefficient_phase_thickness_derivatives(
        &j.coefficients.reflection, &j.reflection_thickness);
    ```

    `stack` is a `JetStack`. `None` selects rad/fs. The shorter name `coefficient_phase` also remains available.

The results include the incident and substrate admittance jets. For an [opaque film](#opaque-layers), the transmission jet can carry a real scale factor. Multiply its magnitude by $e^{-\mathrm{transmissionLogScale}}$ or pass that log scale to the phase helper. Reflection uses zero. At an exact amplitude zero the phase is undefined. Check the phase result before using its derivatives.

### Indices as jets

A jet is a truncated Taylor series in angular frequency, $[f,\ f',\ f''/2!,\ f'''/3!]$, each entry a complex number. An index jet is $[\tilde n,\ d\tilde n/d\omega,\ (d^2\tilde n/d\omega^2)/2,\ (d^3\tilde n/d\omega^3)/6]$.

tmmcore has no material models. You build the jet from your own dispersion formula with the [jet arithmetic](#jet-arithmetic). A Cauchy index:

=== "JavaScript"

    ```js
    import { phaseSpectrum, wavelengthOmegaJet, jetReciprocal, jetMultiply,
             jetScale, jetAdd, jetConstant, omegaFromLambdaNm } from 'tmmcore';

    // n(λ) = A + B/λ² + C/λ⁴ with a constant k, λ in nm
    function cauchyJet(lambda_nm, A, B, C, k) {
        const lambda = wavelengthOmegaJet(lambda_nm, omegaFromLambdaNm(lambda_nm));   // λ(ω)
        const inverseSquare = jetReciprocal(jetMultiply(lambda, lambda));
        return jetAdd(jetConstant(A, k),
            jetAdd(jetScale(inverseSquare, B),
                   jetScale(jetMultiply(inverseSquare, inverseSquare), C)));
    }

    const grid = [700, 750, 800, 850, 900];
    const glass = { n: grid.map(l => cauchyJet(l, 1.5, 4200, 0, 0)) };
    const layers = [{ n: grid.map(l => cauchyJet(l, 2.21, 2.4e4, 0, 0)), d: 85 }];
    const { r } = phaseSpectrum({ incident: 1, substrate: glass, layers }, grid, { pol: 's' });
    ```

=== "Python"

    ```python
    def cauchy_jet(lam, a, b, c, k):
        """n(λ) = a + b/λ² + c/λ⁴ with a constant k, λ in nm, as a jet at each wavelength."""
        lam_jet = tmmcore.wavelength_omega_jet(lam, tmmcore.omega_from_lambda_nm(lam))   # λ(ω)
        inverse_square = tmmcore.jet_reciprocal(tmmcore.jet_multiply(lam_jet, lam_jet))
        return tmmcore.jet_add(tmmcore.jet_constant(a, k),
                               tmmcore.jet_add(tmmcore.jet_scale(inverse_square, b),
                                               tmmcore.jet_scale(tmmcore.jet_multiply(inverse_square, inverse_square), c)))

    grid = np.array([700.0, 750.0, 800.0, 850.0, 900.0])
    glass = {"n": cauchy_jet(grid, 1.5, 4200, 0, 0)}
    layers = [{"n": cauchy_jet(grid, 2.21, 2.4e4, 0, 0), "d": 85}]
    r = tmmcore.phase_spectrum({"incident": 1.0, "substrate": glass, "layers": layers}, grid, pol="s")["r"]
    ```

=== "C"

    ```c
    #define NLAM 5
    static const double grid[NLAM] = { 700, 750, 800, 850, 900 };

    /* n(λ) = a + b/λ² + c/λ⁴ with a constant k, λ in nm, one jet per wavelength */
    static void cauchy_jet(double a, double b, double c, double k, double *jets)
    {
        double omega[NLAM], av[NLAM], kv[NLAM], bv[NLAM], cv[NLAM];
        double inverse_square[8 * NLAM], term[8 * NLAM];
        for (int i = 0; i < NLAM; i++) { av[i] = a; kv[i] = k; bv[i] = b; cv[i] = c; }
        tmm_omega_from_lambda_nm(grid, NLAM, omega);
        tmm_wavelength_omega_jet(grid, omega, NLAM, inverse_square);              /* λ(ω) */
        tmm_jet_multiply(inverse_square, inverse_square, NLAM, inverse_square);
        tmm_jet_reciprocal(inverse_square, NLAM, inverse_square);                /* 1/λ² */
        tmm_jet_multiply(inverse_square, inverse_square, NLAM, term);
        tmm_jet_scale(term, cv, NLAM, term);                                     /* c/λ⁴ */
        tmm_jet_scale(inverse_square, bv, NLAM, inverse_square);                 /* b/λ² */
        tmm_jet_add(inverse_square, term, NLAM, term);
        tmm_jet_constant(av, kv, NLAM, jets);
        tmm_jet_add(jets, term, NLAM, jets);
    }
    ```

    The phase calls take every index as a jet, so a constant index is a jet with only its value set:

    ```c
    double air[8 * NLAM] = { 0 }, glass[8 * NLAM], layer[8 * NLAM], omegas[NLAM], out[10 * NLAM];
    const double theta[1] = { 0 }, thick[1] = { 85 };
    for (int i = 0; i < NLAM; i++) air[8 * i] = 1;
    cauchy_jet(1.5, 4200, 0, 0, glass);
    cauchy_jet(2.21, 2.4e4, 0, 0, layer);
    tmm_omega_from_lambda_nm(grid, NLAM, omegas);
    tmm_phase_spectrum(grid, NLAM, theta, 1, 0, air, glass, layer, thick, 1, omegas, NULL, out);
    ```

Nothing there is differentiated by hand: the wavelength jet carries the derivatives of λ(ω), and every operation after it carries them on. Sellmeier and Lorentz formulas work the same way.

For tabulated data, interpolate with something at least three times differentiable and pass the value and its first three derivatives to `jetCompose`. A PCHIP interpolant is only $C^1$, and its GDD and TOD jump at every knot.

### An angle fixed outside the incident medium

Light that reaches a coating through its own substrate, at an angle fixed in air, meets the coating at an angle that changes with frequency: by Snell's law $\sin\theta_0 = \sin\theta_{\text{air}}/n_0(\omega)$ in the glass, $n_0$ the real part of its index. An `angle` set to the inside angle at each wavelength gets the phase right, but GD, GDD and TOD then leave out how that angle moves. Give the sine as a jet instead, with the Cauchy jet from above:

=== "JavaScript"

    ```js
    import { jetDivide } from 'tmmcore';

    // The two-layer coating seen from inside the glass, air beyond it, 45° in air.
    const lams = [700, 750, 800, 850, 900];
    const n0 = lams.map(l => cauchyJet(l, 1.5, 4000, 0, 0));
    const sine = n0.map(n => jetDivide(jetConstant(Math.sin(Math.PI / 4)), n));
    const back = {
        incident: { n: n0 },
        substrate: 1,
        layers: [
            { n: 1.46, d: 94.2 },
            { n: 2.35, d: 58.5 },
        ],
    };
    const reflected = phaseSpectrum(back, lams, { pol: 'p', sine }).r;
    ```

=== "Python"

    ```python
    # The two-layer coating seen from inside the glass, air beyond it, 45° in air.
    n0 = cauchy_jet(grid, 1.5, 4000, 0, 0)
    sine = tmmcore.jet_divide(tmmcore.jet_constant(np.sin(np.pi / 4)), n0)
    back = {
        "incident": {"n": n0},
        "substrate": 1.0,
        "layers": [
            {"n": 1.46, "d": 94.2},
            {"n": 2.35, "d": 58.5},
        ],
    }
    reflected = tmmcore.phase_spectrum(back, grid, pol="p", sine=sine)["r"]
    ```

=== "C"

    ```c
    /* The two-layer coating seen from inside the glass, air beyond it, 45° in air. */
    double n0[8 * NLAM], sine[8 * NLAM], air[8 * NLAM] = { 0 }, layers[2 * 8 * NLAM] = { 0 };
    double sin45[NLAM], zero[NLAM] = { 0 }, omegas[NLAM], reflected[10 * NLAM];
    const double theta[1] = { 0 }, index[2] = { 1.46, 2.35 }, thick[2] = { 94.2, 58.5 };
    cauchy_jet(1.5, 4000, 0, 0, n0);
    for (int i = 0; i < NLAM; i++) {
        sin45[i] = 0.7071067811865475;
        air[8 * i] = 1;
        for (int j = 0; j < 2; j++) layers[(j * NLAM + i) * 8] = index[j];
    }
    tmm_jet_constant(sin45, zero, NLAM, sine);
    tmm_jet_divide(sine, n0, NLAM, sine);
    tmm_omega_from_lambda_nm(grid, NLAM, omegas);
    tmm_phase_spectrum(grid, NLAM, theta, 1, 1, n0, air, layers, thick, 2, omegas, sine, reflected);
    ```

At 800 nm this gives a GD of 1.3265 fs and a GDD of −0.132 fs² on reflection. The inside angle held at its 800 nm value gives 1.3247 fs and −0.136 fs².

### Units and signs

The phase calls differentiate with respect to the angular frequency $\omega = 2\pi c/\lambda$ in rad/fs, with wavelengths in nm, so GD is in fs, GDD in fs² and TOD in fs³. In C the phase calls take ω as `omega` or `omegas`, and GD, GDD and TOD come out in its time unit: in fs with ω from `tmm_omega_from_lambda_nm`.

| | |
|---|---|
| `omegaFromLambdaNm(lambda_nm)` | angular frequency in rad/fs; `omega_from_lambda_nm` in Rust and Python, and `tmm_omega_from_lambda_nm(lambda_nm, count, out)` in C. Python and C also take arrays. |
| `C_NM_PER_FS` | the speed of light in vacuum, 299.792458 nm/fs, exported in JavaScript and Rust |

tmmcore uses $\tilde n = n + ik$ with $e^{-i\omega t}$, the complex conjugate of Macleod's convention. The phase is $\phi$ in Macleod's convention, the negative of the argument of $r$ or $t$ as tmmcore computes them, and GD, GDD and TOD are $-d\phi/d\omega$, $-d^2\phi/d\omega^2$ and $-d^3\phi/d\omega^3$, as he defines them. So all of them equal his. Positive GDD means the red end of a pulse arrives first.

$r_p$ has the sign of thin-film practice, $r_p = r_s$ at normal incidence. [Conventions](conventions.md) explains the 180° this puts into an ellipsometric $\Delta$, and the [ellipsometry example](examples.md#ellipsometry-of-an-oxide-on-silicon) computes one.

## Jet arithmetic

A jet is four complex numbers: in JavaScript four `[re, im]` pairs, in Python a complex array of shape (4,), and in C 8 doubles. These calls are lower level than the ones above and may change between versions.

| | JavaScript | Python | C | Rust |
|---|---|---|---|---|
| a constant: the value, with zero derivatives | `jetConstant(value, imaginary?)` | `jet_constant(value, imaginary=0.0)` | `tmm_jet_constant(value, imaginary, count, out)` | `Jet::constant(value)` |
| a jet from plain derivatives, applying the factorials | `jetFromDerivatives(value, first?, second?, third?)` | `jet_from_derivatives(value, first=0.0, second=0.0, third=0.0)` | `tmm_jet_from_derivatives(derivatives, count, out)`, `derivatives` `count` × 8 | `Jet::from_derivatives(value, first, second, third)` |
| the plain derivatives `[f, f', f'', f''']` back | `jetDerivatives(jet)` | `jet_derivatives(jet)` | `tmm_jet_derivatives(jets, count, out)` | `jet.derivatives()` |
| arithmetic | `jetAdd`, `jetSubtract`, `jetMultiply`, `jetDivide`, `jetReciprocal` | `jet_add`, `jet_subtract`, `jet_multiply`, `jet_divide`, `jet_reciprocal` | `tmm_jet_add`, `tmm_jet_subtract`, `tmm_jet_multiply`, `tmm_jet_divide`, `tmm_jet_reciprocal` | `+`, `-`, `*`, `/`, `jet.reciprocal()` |
| every order times a real number | `jetScale(jet, scalar)` | `jet_scale(jet, scalar)` | `tmm_jet_scale(jets, scalar, count, out)` | `jet.scale(scalar)` |
| elementary functions | `jetSqrt`, `jetExp`, `jetLog`, `jetPower`, `jetSin`, `jetCos`, `jetSinCos` | `jet_sqrt`, `jet_exp`, `jet_log`, `jet_power`, `jet_sin`, `jet_cos`, `jet_sin_cos` | `tmm_jet_sqrt`, `tmm_jet_exp`, `tmm_jet_log`, `tmm_jet_power`, `tmm_jet_sin`, `tmm_jet_cos`, `tmm_jet_sin_cos` | `sqrt`, `exp`, `ln`, `powf`, `sin`, `cos`, `sin_cos` |
| the chain rule, for a function known through its derivatives | `jetCompose(value, [f', f'', f'''], xJet)` | `jet_compose(value, derivatives, x)` | `tmm_jet_compose(value, derivatives, x, count, out)`, `derivatives` `count` × 3 | `Jet::compose(value, [first, second, third], &x)` |
| λ as a jet in ω, the usual starting point | `wavelengthOmegaJet(wavelength, omega)` | `wavelength_omega_jet(wavelength, omega)` | `tmm_wavelength_omega_jet(wavelength, omega, count, out)` | `Jet::wavelength_of_omega(wavelength, omega)` |
| the real part, order by order | `jetRealPart(jet)` | `jet_real_part(jet)` | `tmm_jet_real_part(jets, count, out)` | `jet.real_part()` |
| a real jet and an imaginary jet combined into one complex jet | `jetWithImaginaryPart(realJet, imaginaryJet)` | `jet_with_imaginary_part(real_jet, imaginary_jet)` | `tmm_jet_with_imaginary_part(realJets, imaginaryJets, count, out)` | `Jet::with_imaginary_part(&real, &imaginary)` |
| guards | `jetClampImaginary`, `jetClampRealMinimum`, `jetIsFinite` | `jet_clamp_imaginary`, `jet_clamp_real_minimum`, `jet_is_finite` | `tmm_jet_clamp_imaginary`, `tmm_jet_clamp_real_minimum`, `tmm_jet_is_finite` | `clamp_imaginary`, `clamp_real_minimum`, `is_finite` |
| the highest order, 3 | `JET_ORDER` | | | `JET_ORDER` |

`jetSinCos` returns `{ sine, cosine }`, `jet_sin_cos` a dict of the same, and `tmm_jet_sin_cos` writes two arrays. A Python call takes arrays of jets and of real numbers and [broadcasts](python.md#jets) them. A C call applies its operation to `count` jets laid end to end, and a real argument that goes with each jet, such as the factor of `tmm_jet_scale`, is an array of `count`; an output may be the same array as an input of its shape. `tmm_jet_is_finite` writes an `int` per jet.

`wavelengthOmegaJet` needs no value of $c$: given λ and ω, every derivative follows from $\lambda' = -\lambda/\omega$, in the unit λ was given in.

## Monitoring and deposition

What an optical monitor reads while a coating is deposited. These calls take `angle` and no `pol`, and return s and p together: `Rs`, `Ts`, `Rp` and `Tp`, the reflectance and transmittance of the coated surface, and `Rrs` and `Rrp`, its reflectance seen from the substrate side. A caller that treats the substrate as a thick slab combines all three itself; for a semi-infinite substrate, $A = 1 - R - T$.

### `monitorCurve`

The signal of one layer growing on a finished stack, at one wavelength, for each thickness of it in `thicknesses`. `stack` is what is already deposited, and `top` the index of the growing layer.

=== "JavaScript"

    `monitorCurve(stack, wavelength, options)`

    ```js
    import { monitorCurve } from 'tmmcore';

    const finished = { incident: 1, substrate: 1.52, layers: [{ n: 1.46, d: 94.2 }] };
    const { Rs } = monitorCurve(finished, 550, { top: 2.35, thicknesses: [0, 20, 40, 58.5] });
    ```

=== "Python"

    `monitor_curve(stack, wavelength, *, top, thicknesses, angle=0.0)`

    ```python
    finished = {"incident": 1.0, "substrate": 1.52, "layers": [{"n": 1.46, "d": 94.2}]}
    Rs = tmmcore.monitor_curve(finished, 550, top=2.35, thicknesses=[0, 20, 40, 58.5])["Rs"]
    ```

=== "C"

    ```c
    void tmm_monitor_curve(double lambda_nm, double theta_deg,
                           double n0_re, double n0_im, double ns_re, double ns_im,
                           const double *base, int NB,
                           double ng_re, double ng_im,
                           const double *dArr, int nD,
                           double *outRs, double *outTs,
                           double *outRp, double *outTp,
                           double *outRrs, double *outRrp);
    ```

    `base` holds the `NB` layers of the finished stack as `layers` does in `tmm_rta`.

=== "Rust"

    `monitor_curve(&stack, wavelength_nm, options)` takes `MonitorOptions { angle_deg, top, thicknesses_nm }`. It returns a `MonitorSample` for each thickness, in input order. Each sample has `s` and `p`, each with `reflectance`, `transmittance` and `reverse_reflectance`.

The finished stack's matrix is built once, and each thickness then costs one 2×2 product, so a whole monitoring curve is one call: the incremental control algorithm of Tikhonravov and Trubetskov, *Appl. Opt.* **44**, 6877 (2005).

**Returns** `Rs`, `Ts`, `Rp`, `Tp`, `Rrs` and `Rrp`, each with one value per thickness.

### `depositionSpectra`

The spectrum after each layer of a deposition run, in one call. The layers are deposited from the substrate outward, the last one listed first. Each is added to the running product and the grid evaluated after it, so all N spectra together cost about what the last one costs alone. `n`, `k` and `angle` may be one per wavelength, as in any grid call.

=== "JavaScript"

    `depositionSpectra(stack, wavelengths, options?)`

    Each output is flat, wavelength `i` after `k + 1` layers at `[k * nLam + i]`.

=== "Python"

    `deposition_spectra(stack, wavelengths, *, angle=0.0)`

    Each output has the shape (N, nLam), wavelength `i` after `k + 1` layers at `[k, i]`. It raises `MemoryError` if the kernel cannot allocate its working memory.

=== "C"

    ```c
    int tmm_deposition_spectra(const double *lambdas, int nLam,
                               const double *theta_deg, int nTheta,
                               const double *n0arr, const double *nsarr,
                               const double *matNK, const double *thick, int N,
                               double *outRs, double *outTs,
                               double *outRp, double *outTp,
                               double *outRrs, double *outRrp);
    ```

    It takes the layers in the order they are deposited, the one against the substrate first: `matNK` and `thick` hold the layers of the stack in reverse. Each output is N × nLam, `[step][wavelength]`. It returns 1, or 0 with the outputs untouched when it could not allocate its working memory.

=== "Rust"

    `deposition_spectra(&stack, wavelengths_nm, angle_deg)` takes a constant or sampled angle as `GridValues<f64>`. It returns `Vec<Vec<MonitorSample>>` indexed by deposition step, then wavelength.

**Returns** `Rs`, `Ts`, `Rp`, `Tp`, `Rrs` and `Rrp` with N × nLam values each: after `k + 1` layers, the last `k + 1` of the stack's layers. A layer of zero thickness repeats the spectrum before it.

### `growingStack`

A layer growing on a finished stack over a whole wavelength grid, one thickness per call: what a broadband monitor reads at each scan. The finished stack is multiplied out once for every wavelength and polarization and kept, so each sample costs one layer matrix and one 2×2 product per wavelength and polarization. `n`, `k` and `angle` may be one per wavelength, as in any grid call.

It returns a handle with three calls. One sets the growing layer's index, given as a medium is, `n` and `k` each a number or one per wavelength; it comes before the first sample with `d > 0`, and again to change the material. One samples the grid with the growing layer at thickness `d` nm, giving `Rs`, `Ts`, `Rp`, `Tp`, `Rrs` and `Rrp` with one value per wavelength, and `d <= 0` gives the finished stack. One releases what the handle holds.

=== "JavaScript"

    `growingStack(stack, wavelengths, options?)`

    | | |
    |---|---|
    | `setTop(top)` | sets the growing layer's index |
    | `sample(d, out?)` | samples the grid. Pass the previous result as `out` to reuse its arrays. Throws if called with `d > 0` before `setTop` |
    | `free()` | releases what the handle holds. On the WebAssembly instance that is kernel memory: a dropped handle is reclaimed by a finalizer in time, but calling `free()` keeps a long run's memory flat. `setTop` and `sample` throw after it |

=== "Python"

    `growing_stack(stack, wavelengths, *, angle=0.0)` returns a `GrowingStack`, with `set_top(top)`, `sample(d)` and `close()`. It is a context manager that closes it, and `sample` returns new arrays each time:

    ```python
    with tmmcore.growing_stack(finished, np.linspace(400, 800, 401), angle=45) as growing:
        growing.set_top(2.35)
        scans = [growing.sample(d)["Rs"] for d in np.arange(0, 60, 5)]
    ```

    `sample` with `d > 0` before `set_top`, or any call after `close()`, raises `ValueError`, and `growing_stack` raises `MemoryError` if the kernel cannot allocate the handle's memory.

=== "C"

    ```c
    tmm_growing_stack *tmm_growing_stack_create(const double *lambdas, int nLam,
                                                const double *theta_deg, int nTheta,
                                                const double *n0arr, const double *nsarr,
                                                const double *matNK, const double *thick,
                                                int NB);
    void tmm_growing_stack_set_top(tmm_growing_stack *h, const double *ngNK);
    int tmm_growing_stack_sample(tmm_growing_stack *h, double d,
                                 double *outRs, double *outTs,
                                 double *outRp, double *outTp,
                                 double *outRrs, double *outRrp);
    void tmm_growing_stack_free(tmm_growing_stack *h);
    ```

    `tmm_growing_stack_create` takes the finished stack as `tmm_rta_spectrum` takes a stack, with `NB` the number of its layers. It copies what it keeps, and returns `NULL` if it cannot allocate. `ngNK` is the growing layer's index at each wavelength, `nLam` × 2. `tmm_growing_stack_sample` writes `nLam` values to each output and returns 1, or 0 with nothing written when `d > 0` comes before `tmm_growing_stack_set_top`.

=== "Rust"

    `growing_stack(&stack, wavelengths_nm, angle_deg)` returns a `GrowingStack`. Call `set_top` with the growing index as `GridValues<Complex64>` before sampling a positive thickness.

    `sample(thickness_nm)` returns one `MonitorSample` per wavelength. `sample_into(thickness_nm, &mut out)` reuses the output vector. Dropping the handle releases its storage.

## C

The [C guide](c.md) covers compiling, linking, array layouts and memory ownership. The [C examples](c-examples.md) include complete programs for a single surface and a glass plate. Each C tab above gives the signature and the output sizes.

## WebAssembly

WebAssembly exposes the same stack calculations and jet arithmetic as JavaScript. Pass the bytes of `tmm_kernel.wasm` for the scalar kernel or `tmm_kernel_simd.wasm` for engines with SIMD128. [The JavaScript guide](getting-started.md#turning-on-webassembly) shows how to select a kernel in Node and in a browser.

```js
import { instantiateTmmWasm } from 'tmmcore';

const wasm = await instantiateTmmWasm(bytes);
const { R } = wasm.rtaSpectrum(stack, wavelengths);
```

Each grid call transfers all wavelengths to WebAssembly at once. The loader is also available on its own at `tmmcore/wasm`.

An instance is not shared between threads, since there is no shared memory. Each worker instantiates its own from the same bytes.

### The instance

| Method | |
|---|---|
| `rta`, `rtaSpectrum`, `rtaSpectrumPolarized`, `rtaMixed`, `rtaSpectrumMixed`, `jacobian`, `jacobianSpectrum`, `hessian`, `hessianSpectrum`, `needleScan`, `needleScanSpectrum`, `phase`, `phaseSpectrum`, `phaseJacobian`, `phaseJacobianSpectrum`, `monitorCurve`, `depositionSpectra`, `growingStack` | the calls above, with the same arguments and results |
| `coefficients`, `interfaceAdmittances`, `fieldProfile` | [amplitudes and fields](#amplitudes-and-fields) |
| `ellipsometry`, `ellipsometrySpectrum`, `ellipsometryJacobian`, `ellipsometryJacobianSpectrum` | [reflection Ψ and Δ](#ellipsometry) |
| `prepareRtaSpectrum`, `prepareRtaSpectrumMixed` | [reusable R, T and A spectra](#trying-different-thicknesses) |
| `coefficientJets`, `coefficientThicknessJets`, `coefficientPhaseDispersion`, `coefficientPhaseThicknessDerivatives` | [coefficient jets](#coefficient-jets) |
| `jetConstant` … `jetIsFinite`, `wavelengthOmegaJet`, `omegaFromLambdaNm` | the jet arithmetic |
| `hasHessian()`, `hasPhase()`, `hasPhaseJacobianSpectrum()`, `hasGrowingKernels()`, `hasGrowingEval()` | always `true`: a module missing a kernel is refused when it loads |

If the WebAssembly heap is exhausted, a call that cannot allocate memory for its arguments and results throws `Error('tmmWasm: malloc failed')`. The one-wavelength calls reuse their buffers and need more memory only for a larger stack. If the kernel runs out of working memory, most calls return `NaN` for every output. The exceptions are `phase` and `phaseJacobian`, which return `null` for both coefficients, and `depositionSpectra`, `growingStack`, prepared spectrum creation and `evaluate`, which throw.

### Loading

| | |
|---|---|
| `instantiateTmmWasm(bytes)` | instantiates from an `ArrayBuffer` or `Uint8Array`, and resolves to the instance |
| `initTmmWasmFromUrl(url)` | fetches and instantiates. Resolves `true` or `false` and does not throw; a second call returns the first call's promise |
| `getTmmWasm()` | the last instance loaded, or `null`. A failed `initTmmWasmFromUrl` also leaves it `null` |
| `isTmmWasmReady()` | whether an instance is loaded |
| `setTmmWasmEnabled(on)`, `isTmmWasmEnabled()` | a flag for whether to use the instance, off at first |
| `tmmWasmActive()` | whether the flag is on and an instance is loaded |
| `TmmWasmInstance` | the class of the instance |

For workers that cannot fetch the file themselves, the main thread hands them its bytes:

| | |
|---|---|
| `initTmmWasmMainThread(bytes, enabled)` | main thread: keeps the bytes for workers, then instantiates and turns the flag on if `enabled`, or turns it off if not. Resolves `true` when the flag is on |
| `getTmmWasmBytesForWorker()` | main thread: the bytes to send a worker, or `null` while the flag is off |
| `noteTmmWasmBytes(bytes)` | worker: starts instantiating from the bytes it was sent and turns its flag on; does nothing once an instance is loaded |
| `awaitTmmWasmReady()` | worker: resolves when that instantiation ends, `true` if an instance is loaded |

## Edge cases

### Grazing incidence and critical angles

The angle of incidence runs up to and including 90°. $\cos\theta_0$ is taken directly rather than as $\sqrt{1 - \sin^2\theta_0}$, which keeps nothing of it near 90°, and a layer of the incident index keeps that cosine too. At 90° exactly $R$ is one and $T$ zero to rounding.

At a medium's critical angle to the last bit, $\cos\theta$ in it is exactly zero and the layer matrix as written is $0/0$. Its limit is finite and tmmcore uses it: the layer's matrix becomes linear in its thickness, and a substrate at its critical angle reflects everything. The derivative calls take the same limit. The phase calls do not; see [`phase`](#phase-gd-gdd-and-tod).

### Opaque layers

The imaginary part of a layer's phase thickness grows with its thickness, and $\cosh$ of it overflows, which would turn the whole matrix product into `NaN`. So the imaginary phase is held at 50 when the matrix is built. Past that point the held matrix is the true one divided by a real factor, $e^{|\mathrm{Im}\,\delta| - 50}$, to within $e^{-100}$ relative. The factor cancels from $r$ and from every phase, and tmmcore carries it as a log scale for $t$, so $T$ is right however opaque the layer, until it falls below about $10^{-308}$, the range of a double, and reads 0.

The hold depends on the phase, not on $k$. A thick absorbing layer reaches it, and so does a lossless one beyond the critical angle, where the wave in it is evanescent: an air gap of 10 µm under a glass prism at 70° is well past it.

The derivatives include the factor, so $T$ falls with an opaque layer's thickness at the true rate, and $R$ does not move. In a deep stack the partial products outgrow the range of a double; each carries a power-of-two scale that cancels exactly from every derivative, so no wavelength drops to zero. A needle inside an opaque layer sees the field that is there: near the surface its derivatives are those of an ordinary layer, and deep inside $dR$ is zero while $dT$ keeps its value relative to $T$.

## The names of 0.4

JavaScript and WebAssembly 0.6.0 remove the calls below after warnings in 0.5.x. The replacements work in both 0.5 and 0.6. Keep your import paths and switch to the stack form.

```js
// Through 0.5.x
tmm(550, 30, 's', [1, 0], [1.52, 0], [{ n: [2.1, 0.01], d: 60 }]);

// From 0.5.0
const stack = { incident: 1, substrate: 1.52, layers: [{ n: 2.1, k: 0.01, d: 60 }] };
rta(stack, 550, { angle: 30, pol: 's' });
```

| 0.4, module | 0.4, WebAssembly instance | Replacement |
|---|---|---|
| `tmm` | `tmmOne` | `rta` |
| | `tmmSpectrum` | `rtaSpectrum` |
| `tmmThicknessJacobian` | `tmmJacobian` | `jacobian` |
| `tmmThicknessHessian` | `tmmHessian` | `hessian` |
| `tmmNeedleScan` | `tmmNeedleScan` | `needleScan` |
| `tmmPhaseDispersion` | `tmmPhaseOne` | `phase` |
| | `tmmPhaseSpectrum` | `phaseSpectrum` |
| `tmmPhaseThicknessJacobian` | `tmmPhaseJacobian` | `phaseJacobian` |
| | `tmmPhaseJacobianSpectrum` | `phaseJacobianSpectrum` |
| | `monitorCurve`, `depositionSpectra`, with the arguments of 0.4 | `monitorCurve`, `depositionSpectra` |
| | `growingEval` | `growingStack` |

- Convert `[re, im]` to `{ n: re, k: im }`. The WebAssembly polarization codes 0 and 1 become `'s'` and `'p'`. Put needle candidates and fractions in the options.
- Pass the stack first to `monitorCurve` and `depositionSpectra`. Reverse the old deposition list so that the layer facing the incident medium comes first.
- Pass the incident sine as `sine` instead of `sinTheta0Jet` or `sinJets`. The phase calls use rad/fs. Convert material jets if you supplied a different unit through `omega`.
- Four [coefficient helpers](#coefficient-jets) remain available without warnings. Existing JavaScript code can keep calling `tmmCoefficientJets`, `tmmCoefficientThicknessJets`, `coefficientPhaseDispersion` and `coefficientPhaseThicknessDerivatives`.

The [0.4.2 API reference](https://github.com/aai2k/tmmcore/blob/0a432b7/docs/api.md) lists the original arguments.

## Low-level primitives

JavaScript only. Exported for building transfer-matrix variants on the same conventions. These are lower level than the calls above and may change between versions. Complex numbers are `[re, im]` pairs.

| | |
|---|---|
| `cadd`, `csub`, `cmul`, `cdiv` | complex arithmetic |
| `cabs2`, `cconj`, `csqrt`, `ccos`, `csin` | modulus squared, conjugate, square root, cosine and sine |
| `creal`, `cimag` | the parts |
| `matmul(A, B)` | 2×2 complex matrix product |
| `cmatvec(M, v)` | 2×2 matrix times a 2-vector |
| `snellCosTheta(n0, sinTheta0, nj, cosTheta0?)` | complex $\cos\theta$ in a medium, from the real invariant $\mathrm{Re}(n_0)\sin\theta_0$. Pass `cosTheta0` as `[cos θ0, 0]`, as `rta` does, and a medium with an index close to the incident one keeps its cosine at grazing incidence |
| `incidentCosTheta(n0, sinTheta0, cosTheta0?)` | $\cos\theta_0$ of the incident medium itself: its own cosine when it is transparent, from the same invariant when it absorbs |
| `layerMatrix(nj, dj_nm, lambda_nm, cosTheta_j, pol)` | the characteristic matrix of one layer; its limit where `cosTheta_j` is exactly zero, and past the [opaque-layer hold](#opaque-layers) the held matrix |
| `layerLogScale(nj, dj_nm, lambda_nm, cosTheta_j)` | the log of the factor `layerMatrix` leaves out past the hold, 0 short of it |
| `rescaleMatrix(M)` | rescales in place past an overflow threshold and returns the log scale it took out |

`layerLogScale` and `rescaleMatrix` keep opaque stacks finite and their transmittance right. Both are real factors that cancel from reflectance but not from transmittance, so a caller building its own product adds both to one log scale and multiplies T by $e^{-2\,\text{logScale}}$, as `rta` does. A field computed from a partial product carries its own log scale the same way.
