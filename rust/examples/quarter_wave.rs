use tmmcore::{Complex64, Layer, RtaOptions, Stack, TmmError, rta};

fn main() -> Result<(), TmmError> {
    // A quarter-wave MgF2 layer on glass, at 550 nm and normal incidence.
    let layers = [Layer {
        index: Complex64::new(1.38, 0.0),
        thickness_nm: 550.0 / (4.0 * 1.38),
    }];
    let stack = Stack {
        incident: Complex64::new(1.0, 0.0),
        substrate: Complex64::new(1.52, 0.0),
        layers: &layers,
    };
    let result = rta(&stack, 550.0, RtaOptions::default())?;
    println!("{}", result.reflectance);
    Ok(())
}
