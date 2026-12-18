use tmmcore::{
    Complex64,
    GridValues::{self, Constant, Samples},
    Layer, Location,
    PowerPolarization::{Average, P, S},
    RtaOptions, RtaSpectrum, SpectralStack, Stack, TmmError, prepare_rta_spectrum,
    prepare_rta_spectrum_mixed, rta_spectrum, rta_spectrum_mixed,
};

const WL: [f64; 7] = [410., 430., 460., 510., 550., 650., 780.];
const AIR: Complex64 = Complex64::new(1.0, 0.0);

fn film<I>(index: I, thickness_nm: f64) -> Layer<I> {
    Layer {
        index,
        thickness_nm,
    }
}

fn stack<'a>(layers: &'a [Layer<GridValues<'a, Complex64>>]) -> SpectralStack<'a> {
    Stack {
        incident: Constant(AIR),
        substrate: Constant(Complex64::new(1.52, 1e-6)),
        layers,
    }
}

fn same(a: &RtaSpectrum, b: &RtaSpectrum) {
    for (got, want) in [(&a.rta, &b.rta), (&a.s, &b.s), (&a.p, &b.p)] {
        for (x, y) in [
            (&got.reflectance, &want.reflectance),
            (&got.transmittance, &want.transmittance),
            (&got.absorptance, &want.absorptance),
        ] {
            assert_eq!(x.len(), y.len());
            assert!(x.iter().zip(y).all(|(v, w)| v.to_bits() == w.to_bits()));
        }
    }
}

#[test]
fn changed_thicknesses_match_fresh_spectra() {
    // Seven points exercise the four-lane and two-lane kernels and the scalar tail.
    let angles = [0., 23., 58., 90., 23., 60., 45.];
    let indices = WL.map(|w| Complex64::new(2.1 + 100. / w, 0.0005));
    let mut layers = [
        film(Samples(&indices), 70.0),
        film(Constant(Complex64::new(0.9, 0.0)), 120.0),
        film(Constant(Complex64::new(0.15, 3.9)), 0.0),
    ];
    for angle_deg in [Constant(0.), Constant(45.), Samples(&angles)] {
        for polarization in [Average, S, P] {
            let options = RtaOptions {
                angle_deg,
                polarization,
            };
            let band = prepare_rta_spectrum(&stack(&layers), &WL, options).unwrap();
            for d in [[82., 105., 20.], [0., -1., f64::NAN], [54., 84., 5_000.]] {
                for (layer, value) in layers.iter_mut().zip(d) {
                    layer.thickness_nm = value;
                }
                let expected = rta_spectrum(&stack(&layers), &WL, options).unwrap();
                same(&band.evaluate(&d).unwrap(), &expected);
            }
        }
    }
}

#[test]
fn mixed_mask_survives_absent_layers_and_input_changes() {
    let glass = Constant(Complex64::new(1.52, 1e-6));
    let mut layers = [film(glass, 0.0), film(Constant(AIR), 10.0)];
    let mut flags = [true, false];
    let options = RtaOptions {
        angle_deg: Constant(45.),
        polarization: P,
    };
    let band = prepare_rta_spectrum_mixed(&stack(&layers), &flags, &WL, options).unwrap();
    flags[0] = false;
    for d in [1e6, 0., -1., f64::NAN, 1e5] {
        layers[0].thickness_nm = d;
        let expected = rta_spectrum_mixed(&stack(&layers), &[true, false], &WL, options).unwrap();
        same(&band.evaluate(&[d, 10.]).unwrap(), &expected);
    }
    let clear = prepare_rta_spectrum_mixed(&stack(&layers), &flags, &WL, options).unwrap();
    let expected = rta_spectrum(&stack(&layers), &WL, options).unwrap();
    same(&clear.evaluate(&[1e5, 10.]).unwrap(), &expected);
}

#[test]
fn owns_inputs_and_can_be_shared() {
    let band = {
        let mut wl = WL;
        let mut angles = [35.; 7];
        let mut indices = [Complex64::new(1.38, 0.); 7];
        let layers = [film(Samples(&indices), 100.)];
        let options = RtaOptions {
            angle_deg: Samples(&angles),
            ..Default::default()
        };
        let band = prepare_rta_spectrum(&stack(&layers), &wl, options).unwrap();
        wl.fill(f64::NAN);
        angles.fill(f64::NAN);
        indices.fill(AIR);
        band
    };
    let run = |d| {
        let layers = [film(Constant(Complex64::new(1.38, 0.)), d)];
        let options = RtaOptions {
            angle_deg: Constant(35.),
            ..Default::default()
        };
        let fresh = rta_spectrum(&stack(&layers), &WL, options).unwrap();
        same(&band.evaluate(&[d]).unwrap(), &fresh);
    };
    std::thread::scope(|scope| {
        scope.spawn(|| run(90.));
        scope.spawn(|| run(120.));
        run(200.);
    });
    let mut old = band.evaluate(&[90.]).unwrap();
    old.s.reflectance.fill(f64::NAN);
    run(90.);
}

#[test]
fn checks_fixed_inputs_then_each_thickness_set() {
    let layers = [film(Constant(AIR), 0.)];
    let stack = stack(&layers);
    let options = RtaOptions::default();
    let band = prepare_rta_spectrum(&stack, &WL, options).unwrap();
    for d in [&[][..], &[1., 2.]] {
        assert_eq!(
            band.evaluate(d),
            Err(TmmError::GridLength {
                what: "thicknesses",
                expected: 1,
                found: d.len(),
            })
        );
    }
    assert_eq!(
        band.evaluate(&[f64::INFINITY]),
        Err(TmmError::InvalidThickness(0))
    );
    assert!(band.evaluate(&[24.]).is_ok());
    assert_eq!(
        prepare_rta_spectrum_mixed(&stack, &[], &WL, options).unwrap_err(),
        TmmError::GridLength {
            what: "incoherent mask",
            expected: 1,
            found: 0
        }
    );
    assert_eq!(
        prepare_rta_spectrum(&stack, &[0.], options).unwrap_err(),
        TmmError::InvalidWavelength(0.)
    );
    let bad = Stack {
        incident: Constant(Complex64::new(f64::NAN, 0.)),
        ..stack
    };
    assert_eq!(
        prepare_rta_spectrum(&bad, &WL, options).unwrap_err(),
        TmmError::InvalidIndex(Location::Incident)
    );
    let short = Stack {
        substrate: Samples(&[AIR]),
        ..stack
    };
    assert_eq!(
        prepare_rta_spectrum(&short, &WL, options).unwrap_err(),
        rta_spectrum(&short, &WL, options).unwrap_err()
    );
}

#[test]
fn no_layers_or_wavelengths() {
    for wavelengths in [&WL[..], &[]] {
        let options = RtaOptions::default();
        let band = prepare_rta_spectrum(&stack(&[]), wavelengths, options).unwrap();
        let expected = rta_spectrum(&stack(&[]), wavelengths, options).unwrap();
        same(&band.evaluate(&[]).unwrap(), &expected);
    }
}
