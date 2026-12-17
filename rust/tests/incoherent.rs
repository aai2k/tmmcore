//! Mixed powers against Byrnes' inc_tmm and independent limits of the power sum.

mod common;

use common::{Worst, data, relative};
use serde::Deserialize;
use std::f64::consts::PI;
use tmmcore::{
    Complex64,
    GridValues::{Constant, Samples},
    Layer, Location, Polarization,
    PowerPolarization::{self, Average, P, S},
    RtaOptions, Stack, TmmError, coefficients, rta, rta_mixed, rta_spectrum, rta_spectrum_mixed,
};

const AIR: Complex64 = Complex64::new(1.0, 0.0);
const GLASS: Complex64 = Complex64::new(1.52, 0.0);
const PLATE: Layer = Layer {
    index: GLASS,
    thickness_nm: 1e6,
};

fn layer<I>(index: I, thickness_nm: f64) -> Layer<I> {
    Layer {
        index,
        thickness_nm,
    }
}

fn options(angle_deg: f64, polarization: PowerPolarization) -> RtaOptions {
    RtaOptions {
        angle_deg,
        polarization,
    }
}

#[derive(Deserialize)]
struct Case {
    name: String,
    stack: RecordedStack,
    wavelength: f64,
    angle: f64,
    pol: String,
    #[serde(rename = "R")]
    r: f64,
    #[serde(rename = "T")]
    t: f64,
}

#[derive(Deserialize)]
struct RecordedStack {
    incident: f64,
    substrate: f64,
    layers: Vec<RecordedLayer>,
}

#[derive(Deserialize)]
struct RecordedLayer {
    n: f64,
    k: f64,
    d: f64,
    incoherent: bool,
}

#[test]
fn powers_match_byrnes_inc_tmm() {
    let mut worst = Worst::new("mixed power, absolute", 1e-13);
    let cases: Vec<Case> = data("incoherent.json");
    assert!(!cases.is_empty());
    for case in cases {
        let layers: Vec<_> = case
            .stack
            .layers
            .iter()
            .map(|l| layer(Complex64::new(l.n, l.k), l.d))
            .collect();
        let mask: Vec<_> = case.stack.layers.iter().map(|l| l.incoherent).collect();
        let stack = Stack {
            incident: case.stack.incident.into(),
            substrate: case.stack.substrate.into(),
            layers: &layers,
        };
        let pol = match case.pol.as_str() {
            "s" => S,
            "p" => P,
            _ => panic!("{}: unexpected polarization", case.name),
        };
        let got = rta_mixed(&stack, &mask, case.wavelength, options(case.angle, pol)).unwrap();
        for (channel, got, want) in [
            ("R", got.reflectance, case.r),
            ("T", got.transmittance, case.t),
            ("A", got.absorptance, 1.0 - case.r - case.t),
        ] {
            worst.check((got - want).abs(), || format!("{} {channel}", case.name));
        }
    }
    worst.report();
}

#[test]
fn bare_plate_sums_each_polarization_before_averaging() {
    // Macleod, 5th ed., pp. 60-61. For two identical lossless faces
    // R = 2 R0 / (1 + R0), where R0 is the single-face Fresnel reflectance.
    let stack = Stack {
        incident: AIR,
        substrate: AIR,
        layers: &[PLATE],
    };
    for angle in [0.0_f64, 45.0, 75.0] {
        let a = angle.to_radians();
        let cos = (1.0 - (a.sin() / GLASS.re).powi(2)).sqrt();
        let mut mean = 0.0;
        for (pol, y0, y1) in [
            (S, a.cos(), GLASS.re * cos),
            (P, 1.0 / a.cos(), GLASS.re / cos),
        ] {
            let face = ((y0 - y1) / (y0 + y1)).powi(2);
            let r = 2.0 * face / (1.0 + face);
            let got = rta_mixed(&stack, &[true], 550.0, options(angle, pol)).unwrap();
            assert!((got.reflectance - r).abs() < 1e-14);
            assert!((got.transmittance + r - 1.0).abs() < 1e-14);
            assert!(got.absorptance < 1e-14);
            mean += r / 2.0;
        }
        let avg = rta_mixed(&stack, &[true], 550.0, options(angle, Average)).unwrap();
        assert!((avg.reflectance - mean).abs() < 1e-14);
    }
}

#[test]
fn absorbing_slab_uses_the_complex_normal_wavevector() {
    // Re(n) < n0 sin(theta0), so no real refraction angle exists. Matching
    // the substrate removes the back reflection, leaving one pass (Byrnes Eq. 26).
    let n = Complex64::new(1.1, 0.25);
    let d = 1000.0;
    let stack = Stack {
        incident: GLASS,
        substrate: n,
        layers: &[layer(n, d)],
    };
    let theta = 60.0_f64;
    let q = (n * n - (GLASS.re * theta.to_radians().sin()).powi(2)).sqrt();
    let pass = (-4.0 * PI * q.im * d / 550.0).exp();
    for pol in [S, P] {
        let opts = options(theta, pol);
        let front = rta(
            &Stack {
                layers: &[],
                ..stack
            },
            550.0,
            opts,
        )
        .unwrap();
        let got = rta_mixed(&stack, &[true], 550.0, opts).unwrap();
        assert!((got.reflectance - front.reflectance).abs() < 1e-14);
        assert!(relative(got.transmittance, pass * front.transmittance) < 1e-13);
    }
}

#[test]
fn absorbing_incident_medium_interferes_only_with_the_front_reflection() {
    let coating = layer(Complex64::new(2.2, 0.0), 77.0);
    let stack = Stack {
        incident: Complex64::new(1.27, 0.035),
        substrate: AIR,
        layers: &[coating, PLATE, coating],
    };
    let front = Stack {
        substrate: GLASS,
        layers: &[coating],
        ..stack
    };
    for (pol, mode) in [(S, Polarization::S), (P, Polarization::P)] {
        let c = coefficients(550.0, 39.0, mode, &front).unwrap();
        let eta = c.incident_admittance;
        let correction = 2.0 * eta.im / eta.re * c.reflection.im;
        let got = rta_mixed(&stack, &[false, true, false], 550.0, options(39.0, pol)).unwrap();
        assert!(correction.abs() > 1e-4);
        assert!((got.reflectance + got.transmittance - 1.0 - correction).abs() < 1e-14);
        assert!(got.absorptance < 1e-14);
    }
}

#[test]
fn critical_evanescent_and_opaque_slabs_stop_at_the_front_interface() {
    let dense = Complex64::new(2.0, 0.0);
    let critical = Complex64::new(dense.re * (30.0 * PI / 180.0).sin(), 0.0);
    let film = layer(Complex64::new(1.8, 0.13), 90.0);
    for (index, angle) in [
        (critical, 30.0),
        (AIR, 45.0),
        (Complex64::new(1.8, 0.2), 27.0),
    ] {
        let stack = Stack {
            incident: dense,
            substrate: dense,
            layers: &[film, layer(index, 1e6), PLATE],
        };
        let front = Stack {
            incident: dense,
            substrate: index,
            layers: &[film],
        };
        for pol in [S, P] {
            let opts = options(angle, pol);
            let expected = rta(&front, 550.0, opts).unwrap();
            let got = rta_mixed(&stack, &[false, true, true], 550.0, opts).unwrap();
            assert_eq!(got.reflectance, expected.reflectance);
            assert_eq!(got.transmittance, 0.0);
            assert!((got.absorptance + got.reflectance - 1.0).abs() < 1e-14);
        }
    }
}

#[test]
fn critical_angle_uses_the_transverse_index_even_near_grazing() {
    let glass = Complex64::new(1.5, 0.0);
    let plate = |glass, angle, n, pol| {
        let stack = Stack {
            incident: glass,
            substrate: glass,
            layers: &[layer(Complex64::new(n, 0.0), 1e6)],
        };
        rta_mixed(&stack, &[true], 550.0, options(angle, pol)).unwrap()
    };
    for pol in [S, P] {
        for angle in [60.0, 89.0] {
            let n = glass.re * (angle * PI / 180.0).sin();
            let got = plate(glass, angle, n, pol);
            assert_eq!(got.transmittance, 0.0, "{angle} deg {pol:?}");
            assert!((got.reflectance - 1.0).abs() < 1e-14);
            assert!(got.absorptance < 1e-14);
            assert!(plate(glass, angle - 1e-7, n, pol).transmittance > 0.0);
        }
        // sin(30 degrees) can round to the double just below 1/2.
        let dense = Complex64::new(2.0, 0.0);
        let critical = plate(dense, 30.0, 1.0, pol);
        assert_eq!(critical.transmittance, 0.0);
        assert!((critical.reflectance - 1.0).abs() < 1e-14);
        assert!(plate(dense, 30.0 - 1e-12, 1.0, pol).transmittance > 0.0);
        let matched = plate(glass, 90.0, glass.re, pol);
        assert!((matched.transmittance - 1.0).abs() < 1e-14);
    }
}

#[test]
fn opaque_coating_matches_explicitly_reversed_layers() {
    // The asymmetric coating needs both the layer scale and product rescaling.
    let mut films = vec![layer(Complex64::new(1.38, 0.0), 97.0)];
    films.extend([layer(Complex64::new(0.96, 6.69), 680.0); 6]);
    films.push(layer(Complex64::new(2.2, 0.0), 61.0));
    let reversed: Vec<_> = films.iter().rev().copied().collect();
    let power = |incident, substrate, layers: &[Layer]| {
        rta(
            &Stack {
                incident,
                substrate,
                layers,
            },
            550.0,
            options(0.0, S),
        )
        .unwrap()
    };
    let forward = power(AIR, GLASS, &films);
    let reverse = power(GLASS, AIR, &reversed);
    let back = power(GLASS, AIR, &[]);
    let expected =
        forward.transmittance * back.transmittance / (1.0 - reverse.reflectance * back.reflectance);
    assert!(expected > 0.0 && expected < 1e-200);
    let mut mask = vec![false; films.len()];
    films.push(PLATE);
    mask.push(true);
    let stack = Stack {
        incident: AIR,
        substrate: AIR,
        layers: &films,
    };
    let got = rta_mixed(&stack, &mask, 550.0, options(0.0, S)).unwrap();
    assert!(relative(got.transmittance, expected) < 1e-12);
}

fn check_mirrors(mirror: &[Layer], spacer: Complex64, wavelength_nm: f64) -> f64 {
    let single = Stack {
        incident: AIR,
        substrate: spacer,
        layers: mirror,
    };
    let one = rta(&single, wavelength_nm, options(0.0, S)).unwrap();
    let mut layers = mirror.to_vec();
    layers.push(layer(spacer, 1e6));
    layers.extend(mirror.iter().rev());
    let mut mask = vec![false; layers.len()];
    mask[mirror.len()] = true;
    let stack = Stack {
        layers: &layers,
        substrate: AIR,
        ..single
    };
    let got = rta_mixed(&stack, &mask, wavelength_nm, options(0.0, S)).unwrap();
    // Macleod, 5th ed., p. 61, Eq. 2.166 for identical lossless mirrors.
    let expected = one.transmittance / (2.0 - one.transmittance);
    assert!(
        relative(got.transmittance, expected) < 1e-13,
        "{wavelength_nm} nm: T = {}, expected {expected}",
        got.transmittance
    );
    assert!((got.reflectance - 1.0).abs() < 1e-14);
    one.transmittance
}

#[test]
fn two_mirrors_that_round_to_unit_reflectance_still_transmit() {
    let pair = [
        layer(Complex64::new(2.0, 0.0), 550.0 / 8.0),
        layer(AIR, 550.0 / 4.0),
    ];
    check_mirrors(&pair.repeat(60), AIR, 550.0);
}

fn mirror() -> Vec<Layer> {
    let pair = [2.35, 1.45].map(|n| layer(Complex64::new(n, 0.0), 550.0 / (4.0 * n)));
    pair.repeat(50)
}

#[test]
fn off_center_mirror_transmission_survives_rounding_below_unit_reflectance() {
    let single = check_mirrors(&mirror(), Complex64::new(1.5, 0.0), 560.0);
    assert!(relative(single, 3.937718273482492e-21) < 1e-13);
}

#[test]
fn tiny_spacer_loss_and_gain_survive_when_the_pass_rounds_to_one() {
    let mirror = mirror();
    let mut layers = mirror.clone();
    layers.push(layer(Complex64::new(1.5, 0.0), 1e6));
    layers.extend(mirror.iter().rev());
    let mut mask = vec![false; layers.len()];
    mask[mirror.len()] = true;
    // Macleod pp. 60-63 with two directional transmittances and the slab
    // pass from Byrnes Eq. 26, evaluated with 90-digit film matrices.
    for (k, expected) in [
        (1e-35, 1.968859136629021e-21),
        (1e-25, 1.2541489590064008e-21),
        (-1e-25, 4.577428843646871e-21),
    ] {
        layers[mirror.len()].index.im = k;
        let stack = Stack {
            incident: AIR,
            substrate: AIR,
            layers: &layers,
        };
        let got = rta_mixed(&stack, &mask, 560.0, options(0.0, S)).unwrap();
        assert!(
            relative(got.transmittance, expected) < 1e-13,
            "k={k:e} {got:?}"
        );
    }
}

#[test]
fn absorption_outside_the_mirrors_does_not_count_as_coating_loss() {
    let mirror = mirror();
    let mut layers = mirror.clone();
    layers.push(layer(Complex64::new(1.5, 0.0), 1e6));
    layers.extend(mirror.iter().rev());
    let mut mask = vec![false; layers.len()];
    mask[mirror.len()] = true;
    let absorbing = Complex64::new(1.0, 0.01);
    // Macleod Eq. 2.165 evaluated with 90-digit film matrices at 560 nm.
    for (incident, substrate, expected) in [
        (AIR, absorbing, 1.9694744643830567e-21),
        (absorbing, AIR, 1.969671411829495e-21),
    ] {
        let stack = Stack {
            incident,
            substrate,
            layers: &layers,
        };
        let got = rta_mixed(&stack, &mask, 560.0, options(0.0, S)).unwrap();
        assert!(relative(got.transmittance, expected) < 1e-13);
    }

    // A matched film or slab adds only a single attenuating pass.
    for (k, d, incoherent, expected) in [
        (1e-5, 1e6, true, 1.5731108528057965e-21),
        (0.1, 100.0, false, 1.57803370922314e-21),
    ] {
        let matched = Complex64::new(1.0, k);
        layers.push(layer(matched, d));
        mask.push(incoherent);
        let stack = Stack {
            incident: AIR,
            substrate: matched,
            layers: &layers,
        };
        let got = rta_mixed(&stack, &mask, 560.0, options(0.0, S)).unwrap();
        assert!(relative(got.transmittance, expected) < 1e-13, "{got:?}");
        layers.pop();
        mask.pop();
    }
}

#[test]
fn mirrored_evanescent_gaps_keep_their_flux_scale_in_both_directions() {
    // At 60 degrees each air gap has Im(delta) > 50. The matched film
    // changes only the single-pass attenuation, at either end of the stack.
    let gap = layer(AIR, 7000.0);
    let matched = Complex64::new(GLASS.re, 0.1);
    let q = (matched * matched - (GLASS.re * 60.0_f64.to_radians().sin()).powi(2)).sqrt();
    let pass = (-4.0 * PI * q.im * 100.0 / 550.0).exp();
    for (incident, substrate) in [(GLASS, matched), (matched, GLASS)] {
        let transmission = |d| {
            let film = |n: Complex64| layer(n, if n == matched { d } else { 0.0 });
            let stack = Stack {
                incident,
                substrate,
                layers: &[film(incident), gap, PLATE, gap, film(substrate)],
            };
            rta_mixed(
                &stack,
                &[false, false, true, false, false],
                550.0,
                options(60.0, S),
            )
            .unwrap()
            .transmittance
        };
        let expected = pass * transmission(0.0);
        assert!(expected > 0.0 && expected < 1e-50);
        assert!(relative(transmission(100.0), expected) < 1e-12);
    }
}

#[test]
fn gain_in_a_second_slab_does_not_limit_the_first_slabs_return_beams() {
    let glass = Complex64::new(1.5, 0.0);
    let gain = layer(Complex64::new(1.5, -2e-5), 1e6);
    let rear = Stack {
        incident: glass,
        substrate: AIR,
        layers: &[gain],
    };
    let both = Stack {
        incident: AIR,
        substrate: AIR,
        layers: &[layer(glass, 1e6), gain],
    };
    let opts = options(0.0, S);
    let back = rta_mixed(&rear, &[true], 550.0, opts).unwrap();
    let got = rta_mixed(&both, &[true, true], 550.0, opts).unwrap();
    // R = 0.04, T = 0.96 from either side of the first interface.
    let expected = 0.96 * back.transmittance / (1.0 - 0.04 * back.reflectance);
    assert!(relative(expected, 1.4612809961) < 1e-10);
    assert!(relative(got.transmittance, expected) < 1e-13, "{got:?}");
}

#[test]
fn absent_slabs_and_an_all_false_mask_preserve_the_coherent_result() {
    let film = layer(Complex64::new(1.38, 0.0), 86.0);
    let opts = options(42.0, Average);
    for d in [0.0, -50.0, f64::NAN, f64::NEG_INFINITY] {
        let stack = Stack {
            incident: AIR,
            substrate: GLASS,
            layers: &[film, layer(GLASS, d), film],
        };
        let want = rta(&stack, 530.0, opts).unwrap();
        for flag in [true, false] {
            assert_eq!(
                rta_mixed(&stack, &[false, flag, false], 530.0, opts).unwrap(),
                want
            );
        }
    }
}

#[test]
fn grid_matches_each_point_for_sampled_indices_and_angles() {
    let wavelengths = [440.0, 550.0, 660.0];
    let angles = [0.0, 45.0, 63.0];
    let indices = [GLASS, Complex64::new(1.5, 1e-5), Complex64::new(1.47, 2e-5)];
    let film = Complex64::new(2.15, 0.0);
    let grid = Stack {
        incident: Constant(AIR),
        substrate: Constant(AIR),
        layers: &[layer(Constant(film), 85.0), layer(Samples(&indices), 1e6)],
    };
    let options_grid = RtaOptions {
        angle_deg: Samples(&angles),
        polarization: Average,
    };
    let got = rta_spectrum_mixed(&grid, &[false, true], &wavelengths, options_grid).unwrap();
    for i in 0..wavelengths.len() {
        let point = Stack {
            incident: AIR,
            substrate: AIR,
            layers: &[layer(film, 85.0), layer(indices[i], 1e6)],
        };
        for (pol, channel) in [(S, &got.s), (P, &got.p), (Average, &got.rta)] {
            let want = rta_mixed(
                &point,
                &[false, true],
                wavelengths[i],
                options(angles[i], pol),
            )
            .unwrap();
            assert_eq!(channel.reflectance[i], want.reflectance);
            assert_eq!(channel.transmittance[i], want.transmittance);
            assert_eq!(channel.absorptance[i], want.absorptance);
        }
    }
    assert_eq!(
        rta_spectrum_mixed(&grid, &[false, false], &wavelengths, options_grid).unwrap(),
        rta_spectrum(&grid, &wavelengths, options_grid).unwrap()
    );
}

#[test]
fn invalid_masks_and_optical_inputs_are_errors() {
    let point = Stack {
        incident: AIR,
        substrate: AIR,
        layers: &[PLATE],
    };
    let grid = Stack {
        incident: Constant(AIR),
        substrate: Constant(AIR),
        layers: &[layer(Constant(GLASS), 1e6)],
    };
    for mask in [&[][..], &[false, false]] {
        let want = TmmError::GridLength {
            what: "incoherent mask",
            expected: 1,
            found: mask.len(),
        };
        assert_eq!(
            rta_mixed(&point, mask, 550.0, RtaOptions::default()).unwrap_err(),
            want
        );
        assert_eq!(
            rta_spectrum_mixed(&grid, mask, &[], RtaOptions::default()).unwrap_err(),
            want
        );
    }
    let infinite = Stack {
        layers: &[layer(GLASS, f64::INFINITY)],
        ..point
    };
    assert_eq!(
        rta_mixed(&infinite, &[true], 550.0, RtaOptions::default()),
        Err(TmmError::InvalidThickness(0))
    );
    let invalid = Stack {
        substrate: Constant(Complex64::new(f64::NAN, 0.0)),
        ..grid
    };
    assert_eq!(
        rta_spectrum_mixed(&invalid, &[true], &[550.0], RtaOptions::default()),
        Err(TmmError::InvalidIndex(Location::Substrate))
    );
    let short = RtaOptions {
        angle_deg: Samples(&[45.0]),
        polarization: P,
    };
    assert!(matches!(
        rta_spectrum_mixed(&grid, &[true], &[550.0, 600.0], short),
        Err(TmmError::GridLength { what: "angles", .. })
    ));
}
