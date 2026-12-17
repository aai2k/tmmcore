//! Rust timing loop for bench_rust.py. The inputs and the reference check stay outside the timer.

use num_complex::Complex64;
use serde::Deserialize;
use serde_json::{Value, json};
use std::hint::black_box;
use std::time::{Duration, Instant};
use tmmcore::{GridValues, Layer, RtaOptions, SpectralStack, rta_spectrum};

#[derive(Deserialize)]
struct Case {
    lambdas: Vec<f64>,
    n0: Vec<Complex64>,
    ns: Vec<Complex64>,
    #[serde(rename = "layerNK")]
    indices: Vec<Vec<Complex64>>,
    thick: Vec<f64>,
    batch: Vec<Vec<f64>>,
}

fn best_of(mut run: impl FnMut(), min_reps: usize, floor: Duration) -> (f64, usize) {
    let start = Instant::now();
    let mut best = Duration::MAX;
    let mut reps = 0;
    while reps < min_reps || start.elapsed() < floor {
        let t = Instant::now();
        run();
        best = best.min(t.elapsed());
        reps += 1;
    }
    (best.as_secs_f64(), reps)
}

impl Case {
    fn layers(&self, thicknesses: &[f64]) -> Vec<Layer<GridValues<'_, Complex64>>> {
        assert_eq!(self.indices.len(), thicknesses.len());
        self.indices
            .iter()
            .zip(thicknesses)
            .map(|(index, &thickness_nm)| Layer {
                index: GridValues::Samples(index),
                thickness_nm,
            })
            .collect()
    }

    fn stack<'a>(&'a self, layers: &'a [Layer<GridValues<'a, Complex64>>]) -> SpectralStack<'a> {
        SpectralStack {
            incident: GridValues::Samples(&self.n0),
            substrate: GridValues::Samples(&self.ns),
            layers,
        }
    }

    fn run(&self, check_only: bool) -> Value {
        let layers = self.layers(&self.thick);
        let single = self.stack(&layers);
        let films: Vec<_> = self.batch.iter().map(|d| self.layers(d)).collect();
        let batch: Vec<_> = films.iter().map(|layers| self.stack(layers)).collect();
        let evaluate = |stack: &SpectralStack<'_>| {
            rta_spectrum(black_box(stack), &self.lambdas, RtaOptions::default()).unwrap()
        };
        let one = || {
            black_box(evaluate(&single));
        };
        let all = || {
            for stack in &batch {
                black_box(evaluate(stack));
            }
        };

        // Warm both workloads. The first spectrum goes back to Python for comparison.
        let warm = evaluate(&single);
        all();
        let mut row = json!({
            "Rs": warm.s.reflectance, "Ts": warm.s.transmittance,
            "Rp": warm.p.reflectance, "Tp": warm.p.transmittance,
        });
        if !check_only {
            let (time, reps) = best_of(one, 3, Duration::from_secs(1));
            row["single_s"] = json!(time);
            row["single_reps"] = json!(reps);
            if !batch.is_empty() {
                let (time, reps) = best_of(all, 2, Duration::from_millis(500));
                row["batch_s"] = json!(time);
                row["batch_reps"] = json!(reps);
            }
        }
        row
    }
}

fn main() {
    let check_only = std::env::args().nth(1).as_deref() == Some("--check");
    let cases: Vec<Case> = serde_json::from_reader(std::io::stdin().lock()).unwrap();
    let rows: Vec<_> = cases.iter().map(|case| case.run(check_only)).collect();
    serde_json::to_writer(std::io::stdout().lock(), &rows).unwrap();
}
