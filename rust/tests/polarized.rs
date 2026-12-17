use tmmcore::{
    Complex64,
    GridValues::{Constant, Samples},
    Layer, Polarization, RtaOptions, Stack, TmmError, rta_spectrum, rta_spectrum_polarized,
};

#[test]
fn each_linear_polarization_matches_its_full_spectrum_bits() {
    let wavelengths = [400., 440., 510., 540., 590., 630., 710.];
    let mut film = [Complex64::new(1.38, 0.0); 7];
    film[1] = Complex64::new(0.2, 3.2);
    film[3] = Complex64::new(1.38, -0.0);
    // At 30 degrees the incident medium puts this layer at its critical angle.
    film[5] = Complex64::new(2.0 * (30.0 * std::f64::consts::PI / 180.0).sin(), 0.0);
    let stack = Stack {
        incident: Constant(Complex64::new(2.0, 0.0)),
        substrate: Constant(Complex64::new(1.5, 0.01)),
        layers: &[Layer {
            index: Samples(&film),
            thickness_nm: 5000.0,
        }],
    };
    let angles = [0., 10., 20., -0., 45., 30., 80.];
    for angle_deg in [Constant(0.), Constant(45.), Samples(&angles)] {
        let options = RtaOptions {
            angle_deg,
            ..Default::default()
        };
        let both = rta_spectrum(&stack, &wavelengths, options).unwrap();
        for (pol, reference) in [(Polarization::S, both.s), (Polarization::P, both.p)] {
            let single = rta_spectrum_polarized(&stack, &wavelengths, angle_deg, pol).unwrap();
            for (values, want) in [
                (single.reflectance, reference.reflectance),
                (single.transmittance, reference.transmittance),
                (single.absorptance, reference.absorptance),
            ] {
                assert!(
                    values
                        .into_iter()
                        .map(f64::to_bits)
                        .eq(want.into_iter().map(f64::to_bits))
                );
            }
        }
    }
}

#[test]
fn one_polarization_keeps_grid_checks() {
    let stack = Stack {
        incident: Constant(Complex64::new(1.0, 0.0)),
        substrate: Constant(Complex64::new(1.5, 0.0)),
        layers: &[],
    };
    let run = |w: &[f64], angles| rta_spectrum_polarized(&stack, w, angles, Polarization::P);
    assert!(run(&[], Samples(&[])).unwrap().reflectance.is_empty());
    assert!(matches!(
        run(&[400., 500.], Samples(&[0.])),
        Err(TmmError::GridLength { what: "angles", .. })
    ));
    assert_eq!(
        run(&[450., 0.], Constant(0.)),
        Err(TmmError::InvalidWavelength(0.))
    );
    assert_eq!(
        run(&[450.], Constant(f64::INFINITY)),
        Err(TmmError::InvalidAngle(f64::INFINITY))
    );
}
