static int all_nan(const double *values, int count) {
    for (int i = 0; i < count; ++i) if (!isnan(values[i])) return 0;
    return 1;
}

/* The public C calls receive integer codes and buffer sizes directly,
 * without a language wrapper to reject malformed input. */
static int check_ellipsometry_inputs(void) {
    const double lambda[] = {550}, theta[] = {0, 40};
    const double air[] = {1, 0}, glass[] = {1.5, 0};
    const double layer[] = {2.1, 0.02, 75.0};
    double base[4] = {0};
    tmm_ellipsometry_jacobian(550, 65, 2, 1, 0, 1.5, 0, layer, 1, base + 2, base + 3, base);
    if (!all_nan(base, 4)) return 0;

    /* A bare interface needs no layer or derivative buffers. */
    tmm_ellipsometry_jacobian_spectrum(lambda, 1, theta, 1, 0, air, glass, NULL, NULL, 0,
                                        NULL, NULL, base);
    if (!(fabs(base[0] - 45.0) <= 1e-12 && fabs(base[1] - 180.0) <= 1e-12)) return 0;
    tmm_ellipsometry_spectrum(lambda, 1, theta, 2, 0, air, glass, NULL, NULL, 0, base);
    return all_nan(base, 2);
}
