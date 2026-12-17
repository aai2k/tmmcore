#include <stdio.h>
#include "tmmcore.h"

int main(void) {
    const double layers[] = {1.38, 0.0, 99.64};  /* MgF2: n, k, thickness in nm */
    double out[3];

    tmm_rta(550.0, 0.0, 0, 1.0, 0.0, 1.52, 0.0, layers, 1, out);
    printf("R %.3f %%   T %.3f %%   A %.3f %%\n",
           100 * out[0], 100 * out[1], 100 * out[2]);
    return 0;
}
