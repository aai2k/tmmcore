/* Prepared spectra use the same point-call reference and buffers as native_spectrum.c. */
static int evaluate(const tmm_prepared_rta_spectrum *band, const double *d, int count, int threads) {
    return tmm_prepared_rta_spectrum_evaluate(band, d, count, threads, actual[0], actual[1], actual[2],
                                              actual[3], actual[4], actual[5]);
}

static int check_snapshot(const double *mask, int require_parallel) {
    double flags[films];
    if (mask) memcpy(flags, mask, sizeof flags);
    prepare(mask, thickness);
    tmm_prepared_rta_spectrum *band = tmm_prepare_rta_spectrum(
        wavelengths, points, angles, points, n0, ns, indices, films, mask ? flags : NULL);
    if (!band) return 0;
    memset(flags, 0, sizeof flags);

    /* A film marked incoherent can disappear and return on the same grid. */
    const double changed[films] = {23, -1, 69, 107, 0, 27, 75, 38, 90};
    const double *trials[] = {changed, thickness, changed};
    const int workers[] = {1, 4, 8};
    int ok = 1;
    for (int i = 0; i < 3 && ok; ++i) {
        prepare(mask, trials[i]);
        /* Mutating any source buffer must leave the prepared inputs intact. */
        wavelengths[0] += 5;
        angles[1] += 7;
        n0[4] += 0.1;
        ns[6] += 0.1;
        indices[8] += 0.1;
        memset(actual, 0, sizeof actual);
        int parts = evaluate(band, trials[i], films, workers[i]);
        ok = matches(parts, -1, workers[i], mask, require_parallel);
    }
    /* Invalid arguments must leave every output untouched. */
    if (evaluate(band, thickness, films - 1, 1) != 0) ok = 0;
    if (evaluate(band, thickness, films, 0) != 0) ok = 0;
    if (evaluate(band, NULL, films, 1) != 0) ok = 0;
    if (memcmp(actual, expected, sizeof actual)) ok = 0;
    tmm_prepared_rta_spectrum_free(band);
    return ok;
}

static int check_empty(void) {
    const double angle = 45;
    prepare(NULL, thickness);
    tmm_prepared_rta_spectrum *bare = tmm_prepare_rta_spectrum(
        wavelengths, points, &angle, 1, n0, ns, NULL, 0, NULL);
    if (!bare) return 0;
    tmm_rta_spectrum(wavelengths, points, &angle, 1, n0, ns, NULL, NULL, 0,
                     expected[0], expected[1], expected[2], expected[3], expected[4], expected[5]);
    int ok = matches(evaluate(bare, NULL, 0, 1), -1, 1, NULL, 0);
    tmm_prepared_rta_spectrum_free(bare);

    tmm_prepared_rta_spectrum *empty = tmm_prepare_rta_spectrum(
        NULL, 0, &angle, 1, NULL, NULL, NULL, films, NULL);
    if (!empty) return 0;
    if (evaluate(empty, thickness, films, 8) != 1 || memcmp(actual, expected, sizeof actual)) ok = 0;
    tmm_prepared_rta_spectrum_free(empty);
    return ok;
}

static int invalid_grid(int count, int n_angles, int n_layers, const double *mask) {
    tmm_prepared_rta_spectrum *band = tmm_prepare_rta_spectrum(
        wavelengths, count, angles, n_angles, n0, ns, indices, n_layers, mask);
    if (!band) return 1;
    tmm_prepared_rta_spectrum_free(band);
    return 0;
}

static int check_prepared(const double *plate, const double *bad_mask, int require_parallel) {
    if (!invalid_grid(-1, 1, films, NULL) || !invalid_grid(points, 2, films, NULL)
        || !invalid_grid(points, 1, -1, NULL) || !invalid_grid(points, points, films, bad_mask)) {
        fprintf(stderr, "Expected invalid prepared input to be rejected\n");
        return 0;
    }
    if (!check_snapshot(NULL, require_parallel) || !check_snapshot(plate, require_parallel) || !check_empty()) {
        fprintf(stderr, "Prepared spectrum check failed\n");
        return 0;
    }
    return 1;
}
