---
title: C examples
---

# C examples

The programs are in [`examples/c`](https://github.com/aai2k/tmmcore/tree/main/examples/c). [Build the kernel](c.md#build) once, then run the commands below from the repository root.

## A quarter-wave layer on glass

Light falls normally from air onto a 99.64 nm MgF₂ film on glass. At an index of 1.38, the film has a quarter wave of optical thickness at 550 nm. The glass is the semi-infinite substrate, so this calculation includes only the coated face.

```c
--8<-- "examples/c/quarter_wave.c"
```

```bash
cc -std=c99 -O2 -I src/c examples/c/quarter_wave.c tmm_kernel.o -lm -o quarter_wave
./quarter_wave
```

The program prints the percentages of incident power reflected, transmitted into the glass and absorbed in the film. The film has `k = 0`, so `A` should read zero.

## A coated plate with a bare back face

Now the same film coats a 1 mm glass plate in air. To include the reflection from the back face, put the glass in the layer array and pass air on both sides. Assume the back reflection is incoherent with the front reflection. The coating stays coherent, so the two entries in `incoherent` are `{0.0, 1.0}`.

```c
--8<-- "examples/c/coated_plate.c"
```

```bash
cc -std=c99 -O2 -I src/c examples/c/coated_plate.c tmm_kernel.o -lm -o coated_plate
./coated_plate
```

The angle is 30° at every wavelength. Each row gives the wavelength in nm and the reflectance of the whole plate in percent for s and p. The program uses constant indices. To include dispersion, fill each pair in `matNK` with the layer's index at that wavelength.
