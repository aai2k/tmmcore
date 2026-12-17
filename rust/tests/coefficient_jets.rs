//! Complex frequency jets against the shared coefficient fixture and
//! thickness derivatives against differences of the plain coefficient jets.

mod common;

use common::{Worst, complex, data};
use serde::Deserialize;
use tmmcore::{
    Complex64, Jet, JetLayer, JetStack, Polarization, TmmError, coefficient_jets,
    coefficient_phase, coefficient_phase_dispersion, coefficient_phase_thickness_derivatives,
    coefficient_thickness_jets, phase_thickness_jacobian,
};

type RecordedJet = [[f64; 2]; 4];

#[derive(Deserialize)]
struct Case {
    wavelength: f64,
    angle: f64,
    pol: String,
    stack: Stack,
    expected: Expected,
}

#[derive(Deserialize)]
struct Stack {
    incident: Medium,
    substrate: Medium,
    layers: Vec<Medium>,
}

#[derive(Deserialize)]
struct Medium {
    n: RecordedJet,
    #[serde(default)]
    d: f64,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Expected {
    reflection: RecordedJet,
    transmission: RecordedJet,
    transmission_log_scale: f64,
    incident_eta: RecordedJet,
    substrate_eta: RecordedJet,
    reflection_thickness: Vec<RecordedJet>,
    transmission_thickness: Vec<RecordedJet>,
}

fn inputs() -> (f64, f64, Polarization, JetStack, Expected) {
    let case: Case = data("coefficients.json");
    let pol = match case.pol.as_str() {
        "s" => Polarization::S,
        "p" => Polarization::P,
        _ => panic!("unexpected polarization"),
    };
    let index = |m: &Medium| Jet(m.n.map(complex));
    let stack = JetStack {
        incident: index(&case.stack.incident),
        substrate: index(&case.stack.substrate),
        incident_sine: None,
        layers: case
            .stack
            .layers
            .iter()
            .map(|m| JetLayer {
                index: index(m),
                thickness_nm: m.d,
            })
            .collect(),
    };
    (case.wavelength, case.angle, pol, stack, case.expected)
}

#[test]
fn all_four_orders_match_the_shared_fixture() {
    let (nm, angle, pol, stack, expected) = inputs();
    let plain = coefficient_jets(nm, angle, pol, None, &stack).unwrap();
    let jets = coefficient_thickness_jets(nm, angle, pol, None, &stack).unwrap();
    let mut worst = Worst::new("coefficient, relative to max(1, |value|)", 1e-13);
    let mut check = |got: Jet, want: RecordedJet, label: &str| {
        for (i, (g, w)) in got.0.iter().zip(want.map(complex)).enumerate() {
            worst.check((g - w).norm() / w.norm().max(1.0), || {
                format!("{label} order {i}")
            });
        }
    };
    for c in [plain, jets.coefficients] {
        check(c.reflection, expected.reflection, "r");
        check(c.transmission, expected.transmission, "t");
        check(c.incident_eta, expected.incident_eta, "incident admittance");
        check(
            c.substrate_eta,
            expected.substrate_eta,
            "substrate admittance",
        );
        assert_eq!(c.transmission_log_scale, expected.transmission_log_scale);
    }
    for (got, want, label) in [
        (
            jets.reflection_thickness,
            expected.reflection_thickness,
            "dr",
        ),
        (
            jets.transmission_thickness,
            expected.transmission_thickness,
            "dt",
        ),
    ] {
        assert_eq!(got.len(), stack.layers.len());
        assert_eq!(got.len(), want.len());
        for (i, (g, w)) in got.into_iter().zip(want).enumerate() {
            check(g, w, &format!("{label}[{i}]"));
        }
    }
    worst.report();
}

#[test]
fn thickness_jets_match_central_differences_in_every_order() {
    let (nm, angle, pol, stack, _) = inputs();
    let jets = coefficient_thickness_jets(nm, angle, pol, None, &stack).unwrap();
    let mut worst = Worst::new("thickness derivative, absolute per nm", 1e-10);
    let step = 0.01;
    for i in 0..stack.layers.len() {
        let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(|offset| {
            let mut perturbed = stack.clone();
            perturbed.layers[i].thickness_nm += offset * step;
            coefficient_jets(nm, angle, pol, None, &perturbed).unwrap()
        });
        let slope = |a: Jet, b: Jet, c: Jet, d: Jet| {
            (a + (c - b).scale(8.0) - d).scale(1.0 / (12.0 * step))
        };
        let dr = slope(a.reflection, b.reflection, c.reflection, d.reflection);
        let dt = slope(
            a.transmission,
            b.transmission,
            c.transmission,
            d.transmission,
        );
        for (label, got, want) in [
            ("dr", jets.reflection_thickness[i], dr),
            ("dt", jets.transmission_thickness[i], dt),
        ] {
            for (j, error) in (got - want).0.into_iter().enumerate() {
                worst.check(error.norm(), || format!("{label}[{i}] order {j}"));
            }
        }
    }
    worst.report();
}

#[test]
fn phase_helpers_keep_opaque_scale_and_layer_slots() {
    let (nm, angle, pol, mut stack, _) = inputs();
    for (layer, d) in stack.layers.iter_mut().zip([0.0, -1.0, 2_000.0, f64::NAN]) {
        layer.thickness_nm = d;
    }
    let jets = coefficient_thickness_jets(nm, angle, pol, None, &stack).unwrap();
    let jacobian = phase_thickness_jacobian(nm, angle, pol, None, &stack).unwrap();
    let base = jets.coefficients;
    assert!(base.transmission_log_scale > 0.0);
    let zero = Jet::constant(Complex64::new(0.0, 0.0));
    assert!(coefficient_phase_dispersion(&zero, 0.0).is_none());
    for (coefficient, layers, scale, result) in [
        (base.reflection, jets.reflection_thickness, 0.0, jacobian.r),
        (
            base.transmission,
            jets.transmission_thickness,
            base.transmission_log_scale,
            jacobian.t,
        ),
    ] {
        assert_ne!(layers[0], zero);
        assert_eq!(layers[1], zero);
        assert_eq!(layers[3], zero);
        let phase = coefficient_phase_dispersion(&coefficient, scale);
        let expected = result.unwrap();
        assert_eq!(phase, coefficient_phase(&coefficient, scale));
        assert_eq!(phase, Some(expected.phase));
        assert_eq!(
            coefficient_phase_thickness_derivatives(&coefficient, &layers),
            expected.derivatives
        );
    }
    assert_eq!(
        coefficient_thickness_jets(nm, angle, pol, Some(0.0), &stack),
        Err(TmmError::InvalidFrequency(0.0))
    );
}

#[test]
fn phase_ratios_do_not_require_a_representable_squared_magnitude() {
    let coefficient = Jet([
        complex([1.0, 0.0]),
        complex([0.0, 2.0]),
        complex([-1.0, 0.0]),
        complex([0.0, -1.0]),
    ]);
    let derivative = Jet([
        complex([2.0, -1.0]),
        complex([1.0, 2.0]),
        complex([1.0, 1.0]),
        complex([0.0, -1.0]),
    ]);
    let expected = coefficient_phase(&coefficient, 0.0).unwrap();
    let slopes = coefficient_phase_thickness_derivatives(&coefficient, &[derivative]);
    for scale in [f64::from_bits(1), 1e-250, 1e250] {
        let c = coefficient.scale(scale);
        let log_scale = scale.ln().max(0.0);
        let got = coefficient_phase(&c, log_scale).expect("a finite, nonzero coefficient");
        assert_eq!(
            (got.gd, got.gdd, got.tod),
            (expected.gd, expected.gdd, expected.tod)
        );
        assert_eq!(got.magnitude_squared, if scale < 1.0 { 0.0 } else { 1.0 });
        assert_eq!(
            coefficient_phase_thickness_derivatives(&c, &[derivative.scale(scale)]),
            slopes
        );
    }
}

#[test]
fn opaque_transmission_keeps_its_phase_when_the_metal_is_split() {
    let index = |n, k| Jet::constant(Complex64::new(n, k));
    let mut reference = None;
    for pieces in [1, 8, 24] {
        let slice = JetLayer {
            index: index(0.15, 3.2),
            thickness_nm: 24_000.0 / pieces as f64,
        };
        let stack = JetStack {
            incident: index(1.0, 0.0),
            substrate: index(1.5, 0.0),
            incident_sine: None,
            layers: vec![slice; pieces],
        };
        let plain = coefficient_jets(550.0, 0.0, Polarization::S, None, &stack).unwrap();
        let jets = coefficient_thickness_jets(550.0, 0.0, Polarization::S, None, &stack).unwrap();
        for c in [plain, jets.coefficients] {
            let t = coefficient_phase_dispersion(&c.transmission, c.transmission_log_scale)
                .unwrap_or_else(|| panic!("no phase for {pieces} pieces"));
            assert!((t.gd - 12.008307427).abs() < 1e-8, "{pieces} pieces: {t:?}");
            assert!(t.gdd.is_finite() && t.tod.is_finite());
            assert_eq!(t.magnitude_squared, 0.0);
            let log_t = c.transmission.value().norm().ln() - c.transmission_log_scale;
            let original = *reference.get_or_insert(log_t);
            assert!((log_t - original).abs() < 1e-11, "{pieces} pieces");
        }
        let d = coefficient_phase_thickness_derivatives(
            &jets.coefficients.transmission,
            &jets.transmission_thickness,
        );
        for i in 0..pieces {
            assert!((d.gd[i] - 12.008307427 / 24_000.0).abs() < 1e-10);
            assert!(d.gdd[i].is_finite() && d.tod[i].is_finite());
            assert!(d.phase_deg[i].is_finite() && d.log_magnitude_squared[i].is_finite());
        }
    }
}
