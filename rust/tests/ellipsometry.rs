use tmmcore::{
    Complex64 as C, DeltaConvention, EllipsometryOptions,
    GridValues::{Constant, Samples},
    Layer, Stack, TmmError, ellipsometry, ellipsometry_jacobian, ellipsometry_jacobian_spectrum,
    ellipsometry_spectrum,
};

const AIR: C = C::new(1.0, 0.0);
const GLASS: C = C::new(1.5, 0.0);
const METAL: C = C::new(0.23, 3.2);
const NM: f64 = 632.8;

fn at(angle_deg: f64) -> EllipsometryOptions {
    EllipsometryOptions {
        angle_deg,
        ..Default::default()
    }
}

fn layer<I>(index: I, thickness_nm: f64) -> Layer<I> {
    Layer {
        index,
        thickness_nm,
    }
}

fn close(got: f64, expected: f64, tolerance: f64) {
    assert!((got - expected).abs() <= tolerance, "{got} vs {expected}");
}

fn difference(a: f64, b: f64) -> f64 {
    (a - b + 180.0).rem_euclid(360.0) - 180.0
}

#[test]
fn bare_interfaces_fix_the_phase_offset_and_sign() {
    let stack = Stack {
        incident: AIR,
        substrate: GLASS,
        layers: &[],
    };
    let normal = ellipsometry(&stack, NM, Default::default()).unwrap();
    close(normal.psi_deg, 45.0, 1e-12);
    close(normal.delta_deg, 180.0, 1e-12);
    for (angle, delta) in [(45.0, 180.0), (70.0, 0.0)] {
        assert_eq!(
            ellipsometry(&stack, NM, at(angle)).unwrap().delta_deg,
            delta
        );
    }

    // Fresnel p uses the reflected ray's own basis, giving the ellipsometric ratio directly.
    let theta = 70_f64.to_radians();
    let z = (METAL * METAL - theta.sin().powi(2)).sqrt();
    let c = theta.cos();
    let rs = (c - z) / (c + z);
    let rp = (METAL * METAL * c - z) / (METAL * METAL * c + z);
    let rho = rp / rs;
    let metal = Stack {
        substrate: METAL,
        ..stack
    };
    let point = ellipsometry_jacobian(&metal, NM, at(70.0)).unwrap();
    close(point.psi_deg, rho.norm().atan().to_degrees(), 1e-12);
    close(
        point.delta_deg,
        rho.arg().to_degrees().rem_euclid(360.0),
        1e-12,
    );
    assert_eq!(point.n_layers, 0);
    assert!(point.d_psi_dd.is_empty() && point.d_delta_dd.is_empty());
}

fn check_derivatives(stack: Stack<'_>, angle: f64) {
    let point = ellipsometry(&stack, NM, at(angle)).unwrap();
    let j = ellipsometry_jacobian(&stack, NM, at(angle)).unwrap();
    close(j.psi_deg, point.psi_deg, 1e-11);
    close(difference(j.delta_deg, point.delta_deg), 0.0, 1e-11);
    assert_eq!(j.n_layers, stack.layers.len());
    let azzam = EllipsometryOptions {
        angle_deg: angle,
        delta_convention: DeltaConvention::Azzam,
    };
    let a = ellipsometry_jacobian(&stack, NM, azzam).unwrap();
    assert_eq!(a.psi_deg, j.psi_deg);
    close(difference(a.delta_deg, -j.delta_deg), 0.0, 1e-12);
    assert_eq!(a.d_psi_dd, j.d_psi_dd);
    for k in 0..j.n_layers {
        assert_eq!(a.d_delta_dd[k], -j.d_delta_dd[k]);
        let sample = |step: f64| {
            let mut layers = stack.layers.to_vec();
            layers[k].thickness_nm += step;
            ellipsometry(
                &Stack {
                    layers: &layers,
                    ..stack
                },
                NM,
                at(angle),
            )
            .unwrap()
        };
        let h = 1e-4;
        let (lo, hi) = (sample(-h), sample(h));
        close(j.d_psi_dd[k], (hi.psi_deg - lo.psi_deg) / (2.0 * h), 1e-8);
        close(
            j.d_delta_dd[k],
            difference(hi.delta_deg, lo.delta_deg) / (2.0 * h),
            1e-8,
        );
    }
}

#[test]
fn exact_slopes_match_differences_in_absorbing_critical_and_opaque_stacks() {
    let dense = C::new(2.0, 0.0);
    let critical = C::new(dense.re * (30.0 * std::f64::consts::PI / 180.0).sin(), 0.0);
    for (incident, angle, film) in [
        (C::new(1.1, 0.02), 68.0, layer(METAL, 11.0)),
        (dense, 30.0, layer(critical, 55.0)),
        (dense, 49.0, layer(AIR, 147.0)),
        (AIR, 45.0, layer(METAL, 20_000.0)),
    ] {
        let stack = Stack {
            incident,
            substrate: C::new(1.7, 0.05),
            layers: &[layer(GLASS, 65.0), film, layer(dense, 122.0)],
        };
        check_derivatives(stack, angle);
    }
}

#[test]
fn right_hand_slope_at_a_zero_thickness_across_the_delta_wrap() {
    let layers = [
        layer(METAL, 0.0),
        layer(GLASS, -5.0),
        layer(GLASS, f64::NAN),
    ];
    let stack = Stack {
        incident: AIR,
        substrate: GLASS,
        layers: &layers,
    };
    let j = ellipsometry_jacobian(&stack, NM, at(70.0)).unwrap();
    assert_eq!(j.delta_deg, 0.0);
    let h = 1e-6;
    let added = Stack {
        layers: &[layer(METAL, h)],
        ..stack
    };
    let plus = ellipsometry(&added, NM, at(70.0)).unwrap();
    close(j.d_psi_dd[0], (plus.psi_deg - j.psi_deg) / h, 1e-4);
    close(
        j.d_delta_dd[0],
        difference(plus.delta_deg, j.delta_deg) / h,
        1e-4,
    );
    assert_eq!(j.d_psi_dd[1..], [0.0, 0.0]);
    assert_eq!(j.d_delta_dd[1..], [0.0, 0.0]);
}

#[test]
fn exact_reflection_zero_preserves_the_undefined_derivatives() {
    let stack = Stack {
        incident: AIR,
        substrate: AIR,
        layers: &[layer(GLASS, 0.0)],
    };
    let j = ellipsometry_jacobian(&stack, NM, Default::default()).unwrap();
    assert!(j.psi_deg.is_nan() && j.delta_deg.is_nan());
    assert!(j.d_psi_dd[0].is_nan() && j.d_delta_dd[0].is_nan());
}

#[test]
fn oblique_homogeneous_stacks_have_no_reflected_phase() {
    for medium in [GLASS, C::new(1.5, 0.02)] {
        let layers = [
            layer(medium, 40.0),
            layer(AIR, 0.0),
            layer(METAL, -1.0),
            layer(AIR, f64::NAN),
        ];
        for count in [0, 1, layers.len()] {
            let stack = Stack {
                incident: medium,
                substrate: medium,
                layers: &layers[..count],
            };
            let point = ellipsometry(&stack, NM, at(70.0)).unwrap();
            let j = ellipsometry_jacobian(&stack, NM, at(70.0)).unwrap();
            assert!(point.psi_deg.is_nan() && point.delta_deg.is_nan());
            assert!(j.psi_deg.is_nan() && j.delta_deg.is_nan());
            for slopes in [j.d_psi_dd, j.d_delta_dd] {
                assert_eq!(slopes.len(), count);
                assert!(slopes.into_iter().all(f64::is_nan));
            }
        }
    }
}

#[test]
fn a_weak_bare_interface_still_has_a_phase() {
    let stack = Stack {
        incident: GLASS,
        substrate: C::new(GLASS.re, 1e-20),
        layers: &[],
    };
    let point = ellipsometry(&stack, NM, at(0.0)).unwrap();
    let j = ellipsometry_jacobian(&stack, NM, at(0.0)).unwrap();
    for (psi, delta) in [(point.psi_deg, point.delta_deg), (j.psi_deg, j.delta_deg)] {
        close(psi, 45.0, 1e-12);
        close(delta, 180.0, 1e-12);
    }
}

#[test]
fn homogeneous_samples_do_not_hide_weak_reflections_on_the_same_grid() {
    let weak = C::new(GLASS.re, 1e-14);
    let substrate = [GLASS, GLASS, weak, GLASS, GLASS];
    let film = [GLASS, AIR, GLASS, GLASS, C::new(1.5, 0.02)];
    let stack = Stack {
        incident: Constant(GLASS),
        substrate: Samples(&substrate),
        layers: &[layer(Samples(&film), 40.0), layer(Constant(AIR), 0.0)],
    };
    let angles = [70.0, 70.0, 0.0, 70.0, 70.0];
    let opts = EllipsometryOptions {
        angle_deg: Samples(&angles),
        ..Default::default()
    };
    let band = ellipsometry_spectrum(&stack, &[NM; 5], opts).unwrap();
    let j = ellipsometry_jacobian_spectrum(&stack, &[NM; 5], opts).unwrap();
    for i in 0..5 {
        let undefined = i == 0 || i == 3;
        let row = 2 * i..2 * i + 2;
        let values = [
            band.psi_deg[i],
            band.delta_deg[i],
            j.psi_deg[i],
            j.delta_deg[i],
        ];
        for sample in [&values[..], &j.d_psi_dd[row.clone()], &j.d_delta_dd[row]] {
            for &value in sample {
                assert!(
                    if undefined {
                        value.is_nan()
                    } else {
                        value.is_finite()
                    },
                    "sample {i} gave {value}"
                );
            }
        }
    }
}

#[test]
fn sampled_spectra_keep_input_order_and_layer_slots() {
    let wavelengths = [650., 500., 810., 560., 600.];
    let angles = [62., 64., 0., 70., 42.];
    let indices = [METAL, GLASS, METAL, AIR, GLASS];
    let stack = Stack {
        incident: Constant(AIR),
        substrate: Constant(GLASS),
        layers: &[layer(Samples(&indices), 35.0), layer(Constant(METAL), 10.0)],
    };
    let opts = EllipsometryOptions {
        angle_deg: Samples(&angles),
        delta_convention: DeltaConvention::Azzam,
    };
    let band = ellipsometry_spectrum(&stack, &wavelengths, opts).unwrap();
    let grid = ellipsometry_jacobian_spectrum(&stack, &wavelengths, opts).unwrap();
    assert_eq!(grid.n_layers, 2);
    assert_eq!(grid.d_psi_dd.len(), 2 * wavelengths.len());
    assert_eq!(grid.d_delta_dd.len(), 2 * wavelengths.len());
    for (i, &nm) in wavelengths.iter().enumerate() {
        let single = Stack {
            incident: AIR,
            substrate: GLASS,
            layers: &[layer(indices[i], 35.0), layer(METAL, 10.0)],
        };
        let options = EllipsometryOptions {
            angle_deg: angles[i],
            delta_convention: opts.delta_convention,
        };
        let point = ellipsometry(&single, nm, options).unwrap();
        let jac = ellipsometry_jacobian(&single, nm, options).unwrap();
        assert_eq!(band.psi_deg[i], point.psi_deg);
        assert_eq!(band.delta_deg[i], point.delta_deg);
        assert_eq!(grid.psi_deg[i], jac.psi_deg);
        assert_eq!(grid.delta_deg[i], jac.delta_deg);
        let row = 2 * i..2 * i + 2;
        assert_eq!(grid.d_psi_dd[row.clone()], jac.d_psi_dd);
        assert_eq!(grid.d_delta_dd[row], jac.d_delta_dd);
    }
}

#[test]
fn spectral_and_point_inputs_use_the_power_checks() {
    let stack = Stack {
        incident: Constant(AIR),
        substrate: Constant(GLASS),
        layers: &[],
    };
    let options = EllipsometryOptions {
        angle_deg: Samples(&[1.]),
        ..Default::default()
    };
    assert!(matches!(
        ellipsometry_spectrum(&stack, &[NM; 2], options),
        Err(TmmError::GridLength { .. })
    ));
    assert!(matches!(
        ellipsometry_jacobian_spectrum(&stack, &[0.0], options),
        Err(TmmError::InvalidWavelength(_))
    ));
    assert!(
        ellipsometry_spectrum(&stack, &[], Default::default())
            .unwrap()
            .psi_deg
            .is_empty()
    );
    let point = Stack {
        incident: AIR,
        substrate: GLASS,
        layers: &[],
    };
    assert!(matches!(
        ellipsometry_jacobian(&point, NM, at(f64::NAN)),
        Err(TmmError::InvalidAngle(_))
    ));
}
