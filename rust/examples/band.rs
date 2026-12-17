use tmmcore::{
    Complex64, GridValues::Constant, Layer, Polarization, RtaOptions, Stack, TmmError,
    rta_spectrum, rta_spectrum_polarized,
};

fn main() -> Result<(), TmmError> {
    let film = |n, thickness_nm| Layer {
        index: Constant(Complex64::new(n, 0.0)),
        thickness_nm,
    };
    let stack = Stack {
        incident: Constant(Complex64::new(1.0, 0.0)),
        substrate: Constant(Complex64::new(1.52, 0.0)),
        layers: &[film(2.35, 58.5), film(1.46, 94.2)],
    };
    let wavelengths = [450.0, 500.0, 550.0, 600.0, 650.0];
    let angle = Constant(45.0);
    let options = RtaOptions {
        angle_deg: angle,
        ..Default::default()
    };
    let both = rta_spectrum(&stack, &wavelengths, options)?;
    let p = rta_spectrum_polarized(&stack, &wavelengths, angle, Polarization::P)?;
    println!("Rs = {:?}", both.s.reflectance);
    println!("Rp = {:?}", p.reflectance);
    Ok(())
}
