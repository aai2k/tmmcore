mod common;

use common::{complex, data};
use serde_json::Value;
use tmmcore::{
    Complex64, GridValues, Jet, Layer, MonitorOptions, MonitorSample, NeedleOptions, Phase,
    PhaseIncidence, PhaseOptions, Polarization, PowerPolarization, Rta, RtaOptions, Stack,
    TmmError, deposition_spectra, growing_stack, hessian, hessian_spectrum, jacobian,
    jacobian_spectrum, monitor_curve, needle_scan, needle_scan_spectrum, phase, phase_jacobian,
    phase_jacobian_spectrum, phase_spectrum, rta, rta_spectrum,
};

fn number(value: &Value) -> f64 {
    value.as_f64().unwrap()
}

fn array(value: &Value) -> &[Value] {
    value.as_array().unwrap()
}

fn numbers(value: &Value) -> Vec<f64> {
    array(value).iter().map(number).collect()
}

fn index(value: &Value, i: usize) -> Complex64 {
    let n = if value["n"].is_array() {
        &value["n"][i]
    } else {
        &value["n"]
    };
    Complex64::new(number(n), value["k"].as_f64().unwrap_or(0.0))
}

fn spectral_index(values: &[Complex64]) -> GridValues<'_, Complex64> {
    match values {
        [value] => GridValues::Constant(*value),
        _ => GridValues::Samples(values),
    }
}

fn indices(value: &Value) -> Vec<Complex64> {
    (0..value["n"].as_array().map_or(1, Vec::len))
        .map(|i| index(value, i))
        .collect()
}

fn layers<I>(stack: &Value, mut read_index: impl FnMut(&Value) -> I) -> Vec<Layer<I>> {
    array(&stack["layers"])
        .iter()
        .map(|layer| Layer {
            index: read_index(layer),
            thickness_nm: number(&layer["d"]),
        })
        .collect()
}

fn near(value: f64, want: &Value) {
    let want = number(want);
    assert!(
        (value - want).abs() <= 1e-12 + 1e-10 * want.abs(),
        "{value:e} against {want:e}",
    );
}

fn near_array(values: &[f64], want: &[Value]) {
    assert_eq!(values.len(), want.len());
    for (&value, want) in values.iter().zip(want) {
        near(value, want);
    }
}

fn near_rta(value: Rta, want: &Value) {
    near(value.reflectance, &want["R"]);
    near(value.transmittance, &want["T"]);
    near(value.absorptance, &want["A"]);
}

fn near_derivatives(values: [&[f64]; 3], want: &Value, names: [&str; 3]) {
    for (values, name) in values.into_iter().zip(names) {
        near_array(values, array(&want[name]));
    }
}

#[test]
fn point_power_calls_match_the_public_reference() {
    let f: Value = data("public-api.json");
    let i = f["index"].as_u64().unwrap() as usize;
    let stack = &f["stack"];
    let layers = layers(stack, |layer| index(layer, i));
    let stack = Stack {
        incident: index(&stack["incident"], i),
        substrate: index(&stack["substrate"], i),
        layers: &layers,
    };
    let lambda = number(&f["wavelengths"][i]);
    let options = RtaOptions {
        angle_deg: number(&f["angles"][i]),
        ..Default::default()
    };
    near_rta(rta(&stack, lambda, options).unwrap(), &f["rta"]);

    let j = jacobian(&stack, lambda, options).unwrap();
    near_rta(j.rta, &f["jacobian"]);
    near_derivatives(
        [&j.d_reflectance, &j.d_transmittance, &j.d_absorptance],
        &f["jacobian"],
        ["dRdd", "dTdd", "dAdd"],
    );
    let h = hessian(&stack, lambda, options).unwrap();
    assert_eq!(h.jacobian, j);
    for (actual, key) in [
        (&h.d2_reflectance, "d2Rdd"),
        (&h.d2_transmittance, "d2Tdd"),
        (&h.d2_absorptance, "d2Add"),
    ] {
        let expected: Vec<_> = array(&f["hessian"][key])
            .iter()
            .flat_map(array)
            .cloned()
            .collect();
        near_array(actual, &expected);
    }

    let candidates: Vec<_> = array(&f["candidates"])
        .iter()
        .map(|c| index(c, i))
        .collect();
    let fractions = numbers(&f["fractions"]);
    let needle = needle_scan(
        &stack,
        lambda,
        NeedleOptions {
            optics: options,
            candidates: &candidates,
            fractions: &fractions,
        },
    )
    .unwrap();
    near_rta(needle.rta, &f["needle_scan"]);
    for (actual, want) in needle
        .gaps
        .iter()
        .flatten()
        .zip(array(&f["needle_scan"]["gaps"]).iter().flat_map(array))
    {
        near(actual.d_reflectance, &want["dR"]);
        near(actual.d_transmittance, &want["dT"]);
        near(actual.d_absorptance, &want["dA"]);
    }
}

#[test]
fn spectral_power_calls_match_the_public_reference() {
    let f: Value = data("public-api.json");
    let stack = &f["stack"];
    let layer_indices = layers(stack, indices);
    let layers: Vec<_> = layer_indices
        .iter()
        .map(|layer| Layer {
            index: spectral_index(&layer.index),
            thickness_nm: layer.thickness_nm,
        })
        .collect();
    let incident = indices(&stack["incident"]);
    let substrate = indices(&stack["substrate"]);
    let stack = Stack {
        incident: spectral_index(&incident),
        substrate: spectral_index(&substrate),
        layers: &layers,
    };
    let wavelengths = numbers(&f["wavelengths"]);
    let angles = numbers(&f["angles"]);
    let options = RtaOptions {
        angle_deg: GridValues::Samples(&angles),
        ..Default::default()
    };

    let powers = rta_spectrum(&stack, &wavelengths, options).unwrap();
    for (side, keys) in [
        (powers.rta, ["R", "T", "A"]),
        (powers.s, ["Rs", "Ts", "As"]),
        (powers.p, ["Rp", "Tp", "Ap"]),
    ] {
        near_derivatives(
            [&side.reflectance, &side.transmittance, &side.absorptance],
            &f["spectrum"],
            keys,
        );
    }
    let j = jacobian_spectrum(&stack, &wavelengths, options).unwrap();
    near_derivatives(
        [&j.d_reflectance, &j.d_transmittance, &j.d_absorptance],
        &f["jacobian_spectrum"],
        ["dRdd", "dTdd", "dAdd"],
    );
    let h = hessian_spectrum(&stack, &wavelengths, options).unwrap();
    assert_eq!(h.jacobian, j);
    near_derivatives(
        [&h.d2_reflectance, &h.d2_transmittance, &h.d2_absorptance],
        &f["hessian_spectrum"],
        ["d2Rdd", "d2Tdd", "d2Add"],
    );

    let candidate_indices: Vec<_> = array(&f["candidates"]).iter().map(indices).collect();
    let candidates: Vec<_> = candidate_indices
        .iter()
        .map(|values| spectral_index(values))
        .collect();
    let fractions = numbers(&f["fractions"]);
    let scans = needle_scan_spectrum(
        &stack,
        &wavelengths,
        NeedleOptions {
            optics: options,
            candidates: &candidates,
            fractions: &fractions,
        },
    )
    .unwrap();
    let gaps_per_point = (layers.len() + 1) * candidates.len();
    let intra_per_point = layers.len() * fractions.len() * candidates.len();
    for (i, scan) in scans.iter().enumerate() {
        let want = &f["needle_scan_spectrum"];
        near(scan.rta.reflectance, &want["R"][i]);
        near(scan.rta.transmittance, &want["T"][i]);
        near(scan.rta.absorptance, &want["A"][i]);
        let gaps = scan
            .gaps
            .iter()
            .flatten()
            .enumerate()
            .map(|(j, d)| ("gaps", i * gaps_per_point + j, d));
        let intra = scan
            .intra
            .iter()
            .flatten()
            .flatten()
            .enumerate()
            .map(|(j, d)| ("intra", i * intra_per_point + j, d));
        for (kind, at, d) in gaps.chain(intra) {
            near(d.d_reflectance, &want[kind]["dR"][at]);
            near(d.d_transmittance, &want[kind]["dT"][at]);
            near(d.d_absorptance, &want[kind]["dA"][at]);
        }
    }

    let chosen = rta_spectrum(
        &stack,
        &wavelengths,
        RtaOptions {
            polarization: PowerPolarization::P,
            ..options
        },
    )
    .unwrap();
    assert_eq!(chosen.rta, chosen.p);
    assert!(matches!(
        rta_spectrum(&stack, &wavelengths[..2], options),
        Err(TmmError::GridLength { what: "angles", .. })
    ));
}

fn jet(value: &Value) -> Jet {
    Jet(serde_json::from_value::<[[f64; 2]; 4]>(value.clone())
        .unwrap()
        .map(complex))
}

fn near_phase(phase: Phase, expected: &Value, i: usize) {
    for (name, actual) in [
        ("phaseRad", phase.phase_rad),
        ("gd", phase.gd),
        ("gdd", phase.gdd),
        ("tod", phase.tod),
        ("magnitudeSquared", phase.magnitude_squared),
    ] {
        near(actual, &expected[name][i]);
    }
}

#[test]
fn phase_calls_match_dispersive_incidence_reference() {
    let f: Value = data("public-api.json");
    let wavelengths = numbers(&f["wavelengths"]);
    let sines: Vec<_> = array(&f["sines"]).iter().map(jet).collect();
    let incident: Vec<_> = array(&f["phaseStack"]["incident"]["n"])
        .iter()
        .map(jet)
        .collect();
    let substrate = Jet::constant(Complex64::new(number(&f["phaseStack"]["substrate"]), 0.0));
    let layers = layers(&f["phaseStack"], |layer| Jet::constant(index(layer, 0)));
    let grid_layers: Vec<_> = layers
        .iter()
        .map(|l| Layer {
            index: GridValues::Constant(l.index),
            thickness_nm: l.thickness_nm,
        })
        .collect();
    let stack = Stack {
        incident: GridValues::Samples(&incident),
        substrate: GridValues::Constant(substrate),
        layers: &grid_layers,
    };
    let options = PhaseOptions {
        incidence: PhaseIncidence::Sine(GridValues::Samples(&sines)),
        polarization: Some(Polarization::P),
    };
    let spectra = phase_spectrum(&stack, &wavelengths, options).unwrap();
    let jacobian = phase_jacobian_spectrum(&stack, &wavelengths, options).unwrap();
    for (i, (actual, derivative)) in spectra.into_iter().zip(jacobian).enumerate() {
        let point = Stack {
            incident: incident[i],
            substrate,
            layers: &layers,
        };
        let options = PhaseOptions {
            incidence: PhaseIncidence::Sine(sines[i]),
            polarization: Some(Polarization::P),
        };
        assert_eq!(actual, phase(&point, wavelengths[i], options).unwrap());
        assert_eq!(
            derivative,
            phase_jacobian(&point, wavelengths[i], options).unwrap()
        );
        for (name, actual, derivative) in
            [("r", actual.r, derivative.r), ("t", actual.t, derivative.t)]
        {
            near_phase(actual.unwrap(), &f["phase"][name], i);
            let derivative = derivative.unwrap();
            let want = &f["phase_jacobian"][name];
            near_phase(derivative.phase, want, i);
            let d = derivative.derivatives;
            for (name, actual) in [
                ("dPhaseDeg", d.phase_deg),
                ("dGd", d.gd),
                ("dGdd", d.gdd),
                ("dTod", d.tod),
                ("dLogMagnitudeSquared", d.log_magnitude_squared),
            ] {
                near_array(
                    &actual,
                    &array(&want[name])[i * layers.len()..(i + 1) * layers.len()],
                );
            }
        }
    }
    assert!(matches!(
        phase_spectrum(
            &stack,
            &wavelengths,
            PhaseOptions {
                polarization: None,
                ..options
            }
        ),
        Err(TmmError::PhasePolarizationRequired),
    ));
    let matched = Stack {
        incident: substrate,
        substrate,
        layers: &[],
    };
    let normal = phase(&matched, 550.0, PhaseOptions::default()).unwrap();
    assert!(normal.r.is_none());
    assert!(normal.t.is_some());
}

fn near_monitor(actual: MonitorSample, want: &Value, i: usize) {
    for (field, value) in [
        ("Rs", actual.s.reflectance),
        ("Ts", actual.s.transmittance),
        ("Rrs", actual.s.reverse_reflectance),
        ("Rp", actual.p.reflectance),
        ("Tp", actual.p.transmittance),
        ("Rrp", actual.p.reverse_reflectance),
    ] {
        let want = &want[field][i];
        let reference = number(want);
        if (field == "Ts" || field == "Tp")
            && (0.0..1e-100).contains(&reference)
            && reference != 0.0
        {
            assert!(
                common::relative(value, reference) <= 1e-10,
                "{value:e} against {reference:e}"
            );
        } else {
            near(value, want);
        }
    }
}

#[test]
fn incremental_calls_match_the_public_reference() {
    let f: Value = data("public-api.json");
    let raw = &f["stack"];
    let wavelengths = numbers(&f["wavelengths"]);
    let angles = numbers(&f["angles"]);
    let i = f["index"].as_u64().unwrap() as usize;
    let top = index(&f["candidates"][0], i);
    let point_layers = layers(raw, |l| index(l, i));
    let point = Stack {
        incident: index(&raw["incident"], i),
        substrate: index(&raw["substrate"], i),
        layers: &point_layers,
    };
    let thicknesses: Vec<_> = array(&f["thicknesses"])
        .iter()
        .map(|d| d.as_f64().unwrap_or(f64::NAN))
        .collect();
    let curve = monitor_curve(
        &point,
        wavelengths[i],
        MonitorOptions {
            angle_deg: angles[i],
            top,
            thicknesses_nm: &thicknesses,
        },
    )
    .unwrap();
    for (i, sample) in curve.into_iter().enumerate() {
        near_monitor(sample, &f["monitor"], i);
    }

    let layer_indices = layers(raw, indices);
    let grid_layers: Vec<_> = layer_indices
        .iter()
        .map(|l| Layer {
            index: spectral_index(&l.index),
            thickness_nm: l.thickness_nm,
        })
        .collect();
    let substrate = indices(&raw["substrate"]);
    let grid = Stack {
        incident: GridValues::Constant(point.incident),
        substrate: spectral_index(&substrate),
        layers: &grid_layers,
    };
    let angles = GridValues::Samples(&angles);
    let steps = deposition_spectra(&grid, &wavelengths, angles).unwrap();
    for (i, sample) in steps.into_iter().flatten().enumerate() {
        near_monitor(sample, &f["deposition"], i);
    }

    let mut growing = growing_stack(&grid, &wavelengths, angles).unwrap();
    let mut out = growing.sample(0.0).unwrap();
    for (i, &sample) in out.iter().enumerate() {
        near_monitor(sample, &f["growing"][0], i);
    }
    assert_eq!(growing.sample(10.0), Err(TmmError::MissingGrowingLayer));
    growing.set_top(GridValues::Constant(top)).unwrap();
    growing.sample_into(6000.0, &mut out).unwrap();
    for (i, &sample) in out.iter().enumerate() {
        near_monitor(sample, &f["growing"][1], i);
    }
    assert!(growing.set_top(GridValues::Samples(&[top])).is_err());
    assert_eq!(growing.sample(6000.0).unwrap(), out);
    assert_eq!(
        growing.sample_into(f64::INFINITY, &mut out),
        Err(TmmError::InvalidGrowingThickness)
    );
    assert_eq!(growing.sample(6000.0).unwrap(), out);
    growing
        .set_top(GridValues::Samples(&layer_indices[0].index))
        .unwrap();
    growing.sample_into(37.0, &mut out).unwrap();
    for (i, &sample) in out.iter().enumerate() {
        near_monitor(sample, &f["growing"][2], i);
    }
}
