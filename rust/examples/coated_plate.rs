use tmmcore::{
    Complex64, GridValues::Constant, Layer, RtaOptions, Stack, TmmError, rta_spectrum_mixed,
};

fn main() -> Result<(), TmmError> {
    // A 1 mm glass plate in air with a quarter-wave MgF2 coating on each face.
    let air = Constant(Complex64::new(1.0, 0.0));
    let coating = Layer {
        index: Constant(Complex64::new(1.38, 0.0)),
        thickness_nm: 550.0 / (4.0 * 1.38),
    };
    let plate = Layer {
        index: Constant(Complex64::new(1.52, 0.0)),
        thickness_nm: 1_000_000.0,
    };
    let stack = Stack {
        incident: air,
        substrate: air,
        layers: &[coating, plate, coating],
    };
    let options = RtaOptions {
        angle_deg: Constant(45.0),
        ..Default::default()
    };
    let wavelengths = [450.0, 550.0, 650.0];
    let result = rta_spectrum_mixed(&stack, &[false, true, false], &wavelengths, options)?;
    for (nm, r) in wavelengths.iter().zip(result.rta.reflectance) {
        println!("{nm} nm: {:.3}% reflected", 100.0 * r);
    }
    Ok(())
}
