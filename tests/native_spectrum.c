/* Compare threaded and prepared spectra with independent one-wavelength calls.
 * Pass --require-parallel on a multi-core host with native threading enabled. */
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "tmmcore.h"

/* 701 leaves a tail for both SIMD widths and for 4 or 8 workers. */
enum { points = 701, films = 9 };
static double wavelengths[points], angles[points], n0[2 * points], ns[2 * points];
static double indices[films * points * 2];
static const double thickness[films] = {35, 92, 63, 107, 1200, 22, 75, 38, 90};
static double expected[6][points], actual[6][points];

static void prepare(const double *mask, const double *d) {
    for (int i = 0; i < points; ++i) {
        double layers[3 * films];
        wavelengths[i] = 400.0 + i;
        angles[i] = i % 73;
        n0[2 * i] = 1.0;
        ns[2 * i] = 1.54 - 0.00005 * i;
        for (int j = 0; j < films; ++j) {
            double n = (j % 2 ? 1.46 : 2.2) - 0.0001 * i;
            double k = j % 2 ? 0.0 : 0.0005 + 0.000001 * i;
            int offset = 2 * (j * points + i);
            indices[offset] = layers[3 * j] = n;
            indices[offset + 1] = layers[3 * j + 1] = k;
            layers[3 * j + 2] = d[j];
        }
        for (int pol = 0; pol < 2; ++pol) {
            double result[3];
            tmm_rta_mixed(wavelengths[i], angles[i], pol, n0[2 * i], 0.0, ns[2 * i], 0.0,
                          layers, films, mask, result);
            for (int q = 0; q < 3; ++q) expected[3 * pol + q][i] = result[q];
        }
    }
}

static int solve(int pol, int threads, const double *mask) {
    double *both[] = {actual[3], actual[4], actual[5]};
    double *single[] = {NULL, NULL, NULL};
    double **extra = pol == -1 ? both : single;
    return tmm_rta_spectrum_threaded(wavelengths, points, angles, points, pol,
                                     n0, ns, indices, thickness, films, mask, threads,
                                     actual[0], actual[1], actual[2], extra[0], extra[1], extra[2]);
}

static int matches(int parts, int pol, int threads, const double *mask, int require_parallel) {
    const int count = pol == -1 ? 6 : 3;
    if (parts < 1 || parts > threads || (require_parallel && threads > 1 && parts == 1)) {
        fprintf(stderr, "pol %d, requested %d threads, got %d ranges\n", pol, threads, parts);
        return 0;
    }
    for (int q = 0; q < count; ++q) {
        int channel = pol == 1 ? q + 3 : q;
        for (int i = 0; i < points; ++i) {
            double want = expected[channel][i], got = actual[q][i];
            if (!isfinite(want) || memcmp(&want, &got, sizeof want) != 0) {
                fprintf(stderr, "threads %d, pol %d, mixed %d, channel %d, sample %d: %.17g vs %.17g\n",
                        threads, pol, mask != NULL, channel, i, got, want);
                return 0;
            }
        }
    }
    return 1;
}

static int check(int pol, int threads, const double *mask, int require_parallel) {
    memset(actual, 0, sizeof actual);
    return matches(solve(pol, threads, mask), pol, threads, mask, require_parallel);
}

#include "native_prepared.h"
#include "native_ellipsometry.h"

static int rejected(int pol, int threads, const double *mask) {
    memset(actual, 0, sizeof actual);
    if (solve(pol, threads, mask) != 0) return 0;
    for (int q = 0; q < (pol == -1 ? 6 : 3); ++q) {
        for (int i = 0; i < points; ++i) if (!isnan(actual[q][i])) return 0;
    }
    return 1;
}

int main(int argc, char **argv) {
    const int require_parallel = argc > 1;
    if (require_parallel && strcmp(argv[1], "--require-parallel") != 0) return 2;
    const int workers[] = {1, 4, 8};
    const double plate[films] = {0, 0, 0, 0, 1};
    const double bad_mask[films] = {0, 0, 0, 0, 2};
    prepare(NULL, thickness);
    for (int pol = -1; pol <= 1; ++pol) {
        for (int i = 0; i < 3; ++i) {
            if (!check(pol, workers[i], NULL, require_parallel)) return 1;
        }
    }
    prepare(plate, thickness);
    if (!check(-1, 8, plate, require_parallel) || !check_prepared(plate, bad_mask, require_parallel)) return 1;
    if (!rejected(-1, 0, NULL) || !rejected(1, -1, NULL) || !rejected(2, 4, NULL)
        || !rejected(-1, 8, bad_mask)) {
        fprintf(stderr, "Expected zero ranges and NaN results for invalid inputs\n");
        return 1;
    }
    const int valid = check_ellipsometry_inputs();
    puts(valid ? "PASS: native spectra, prepared trials and ellipsometry inputs"
               : "FAIL: ellipsometry inputs and bare interface");
    return !valid;
}
