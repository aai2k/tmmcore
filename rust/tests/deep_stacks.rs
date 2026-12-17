//! Subdividing a homogeneous film cannot change its optical response.
//! The 24 µm film transmits less than f64 can hold even in amplitude.

use tmmcore::{
    Complex64, Layer, Polarization, Stack, coefficients, field_profile, interface_admittances,
};

fn film(thickness_nm: f64) -> Layer {
    Layer {
        index: Complex64::new(0.15, 3.2),
        thickness_nm,
    }
}

fn stack(layers: &[Layer]) -> Stack<'_> {
    Stack {
        incident: Complex64::new(1.0, 0.0),
        substrate: Complex64::new(1.5, 0.0),
        layers,
    }
}

const RAYS: [(f64, Polarization); 2] = [(0.0, Polarization::S), (52.0, Polarization::P)];

#[test]
fn transmission_retains_its_phase_and_log_magnitude() {
    for (angle, pol) in RAYS {
        for thickness in [9000.0, 24000.0] {
            let whole = coefficients(550.0, angle, pol, &stack(&[film(thickness)])).unwrap();
            for count in [24, 200] {
                let layers = vec![film(thickness / count as f64); count];
                let split = coefficients(550.0, angle, pol, &stack(&layers)).unwrap();
                assert!(split.transmission_log_scale > 0.0);
                assert!(split.transmission.is_finite() && split.transmission.norm() > 0.0);
                let a = whole.transmission;
                let b = split.transmission;
                assert!((a / a.norm() - b / b.norm()).norm() < 1e-12);
                let log_a = a.norm().ln() - whole.transmission_log_scale;
                let log_b = b.norm().ln() - split.transmission_log_scale;
                assert!((log_a - log_b).abs() < 1e-11);
                assert!((split.reflection - whole.reflection).norm() < 1e-13);
                assert!((split.rta.absorptance - whole.rta.absorptance).abs() < 1e-13);
                let t = whole.rta.transmittance;
                assert_eq!(t > 0.0, thickness == 9000.0);
                assert!((split.rta.transmittance - t).abs() <= 1e-11 * t);
            }
        }
    }
}

#[test]
fn fields_at_equal_depths_match_through_an_opaque_film() {
    for (angle, pol) in RAYS {
        for count in [24, 200] {
            let layers = vec![film(24000.0 / count as f64); count];
            let split = field_profile(550.0, angle, pol, &stack(&layers), 1).unwrap();
            let whole =
                field_profile(550.0, angle, pol, &stack(&[film(24000.0)]), 2 * count).unwrap();
            assert_eq!(split.z_nm.len(), 1 + 2 * count);
            assert!(whole.e2[0] > 0.0 && whole.e2[1] > 0.0);
            for (actual, expected) in [
                (split.e2, whole.e2),
                (split.e2_tangential, whole.e2_tangential),
                (split.e2_normal, whole.e2_normal),
            ] {
                for (i, (a, b)) in actual.iter().zip(expected).enumerate() {
                    assert!(
                        (a - b).abs() <= 1e-11 * b + 1e-300,
                        "sample {i}: {a} vs {b}"
                    );
                }
            }
        }
    }
}

#[test]
fn every_interface_has_the_admittance_of_the_remaining_film() {
    for (angle, pol) in RAYS {
        for count in [24, 200] {
            let step = 24000.0 / count as f64;
            let layers = vec![film(step); count];
            let split = interface_admittances(550.0, angle, pol, &stack(&layers)).unwrap();
            assert_eq!(split.interfaces.len(), count + 1);
            for (i, y) in split.interfaces.iter().enumerate() {
                let remaining = film((count - i) as f64 * step);
                let whole = interface_admittances(550.0, angle, pol, &stack(&[remaining])).unwrap();
                assert!(
                    (*y - whole.interfaces[0]).norm() < 1e-12,
                    "interface {i}: {y}"
                );
            }
        }
    }
}
