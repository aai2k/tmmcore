#include <math.h>
#include <stdio.h>
#include "tmmcore.h"

int main(void) {
    const double wavelengths[] = {450, 500, 550, 600, 650};
    enum { nLam = sizeof wavelengths / sizeof wavelengths[0] };
    const double angle_deg = 30.0;
    const double thick[] = {99.64, 1e6};  /* MgF2 and glass, in nm */
    const double incoherent[] = {0.0, 1.0};
    double air[2 * nLam] = {0};
    double matNK[2 * nLam * 2] = {0};
    double Rs[nLam], Ts[nLam], As[nLam], Rp[nLam], Tp[nLam], Ap[nLam];

    /* Each index occupies two slots. All k values stay zero. */
    for (int i = 0; i < nLam; i++) {
        air[2 * i] = 1.0;
        matNK[2 * i] = 1.38;
        matNK[2 * (nLam + i)] = 1.52;
    }

    tmm_rta_spectrum_mixed(wavelengths, nLam, &angle_deg, 1, air, air,
                           matNK, thick, 2, incoherent, Rs, Ts, As, Rp, Tp, Ap);

    puts("nm       Rs (%)   Rp (%)");
    for (int i = 0; i < nLam; i++) {
        if (!isfinite(Rs[i]) || !isfinite(Rp[i])) {
            fprintf(stderr, "No reflectance at %.0f nm\n", wavelengths[i]);
            return 1;
        }
        printf("%.0f    %8.3f %8.3f\n", wavelengths[i], 100 * Rs[i], 100 * Rp[i]);
    }
    return 0;
}
