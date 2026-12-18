# Conventions

These conventions apply to JavaScript, WebAssembly, Python, Rust and C.

## Units and layer order

| Quantity | Convention |
|---|---|
| Wavelength and physical thickness | Nanometres |
| Angle of incidence | Degrees from the surface normal in the incident medium |
| Layers | From the incident medium toward the substrate |
| R, T and A | Fractions of incident power. Multiply by 100 for percentages. |
| Group delay, GDD and TOD | fs, fs² and fs³ for the standard phase calls |

For example, enter 1 mm of glass as 1,000,000 nm. To include reflections from the rear face of a thick plate, put the glass **between** the coatings and set the substrate to the exit medium. Mark the glass [incoherent](api.md#incoherent-layers) when its fringes are unresolved.

## Index and time dependence

The complex index is $\tilde n=n+ik$ and the time factor is $\exp(-i\omega t)$. A wave travelling in the positive $z$ direction has the spatial factor $\exp(i\,2\pi\tilde n z/\lambda)$. Its amplitude falls as $\exp(-2\pi k z/\lambda)$.

!!! warning "Use positive k for loss"

    A negative $k$ represents gain and can give transmittance above one. Check the sign used by your material data before importing it.

This convention is the complex conjugate of Macleod's in *Thin-Film Optical Filters*, which uses $\tilde n=n-ik$ and $\exp(+i\omega t)$. Conjugation leaves R, T and A unchanged. The phase calls use Macleod's phase sign. See [Units and signs](api.md#units-and-signs) for the phase and its derivatives.

## Polarization and amplitude signs

The electric field of s light is perpendicular to the plane of incidence. For p light it lies in that plane. Natural light carries equal incident power in s and p. Sum all returns separately in each polarization before averaging the two powers.

The tilted admittances are $\tilde n\cos\theta$ for s and $\tilde n/\cos\theta$ for p. The complex reflection amplitudes therefore satisfy $r_p=r_s$ at normal incidence. The Fresnel convention used by Born and Wolf and by Byrnes' `tmm` reverses the reflected p direction. Changing conventions negates $r_p$ at every angle and shifts the ellipsometric $\Delta$ from $r_p/r_s$ by 180°. Macleod discusses this correction in §9.7.1, Eq. 9.36. See the [ellipsometry example](examples.md#ellipsometry-of-an-oxide-on-silicon) and the [amplitude comparison](validation.md#against-byrnes-tmm).

The [ellipsometry calls](api.md#ellipsometry) include this 180° shift. With the default `reversed` convention, Δ is the argument of $-r_p/r_s$ for the amplitudes returned by `coefficients`. Use `azzam` for the opposite phase sign, as in Essential Macleod. Both report Δ in $[0°,360°)$ and give the same Ψ.

The [electric field profile](api.md#amplitudes-and-fields) reports the squared semimajor axis of the field ellipse as well as the squared tangential and normal components. At oblique incidence these describe different quantities.

## Absorbing incident medium

The transverse invariant is $\mathrm{Re}(\tilde n_0)\sin\theta_0$ (Macleod, Eq. 2.85). The incident wave attenuates along the normal. Interference between the incident and reflected waves affects the power entering the stack. A measures absorption in the layers, so $R+T+A$ can differ from one. The [energy calculation](validation.md#an-absorbing-incident-medium) gives the relationship.
