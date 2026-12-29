#include "malik_eph.h"
#include <stdio.h>

int main(void) {
    MalikJd tt = {2451545, 0};
    char err[128];
    double offset;
    uint32_t hip;
    if (malik_eph_star_hip("Regulus", &hip, err, sizeof err) != MALIK_OK ||
        malik_eph_mean_ayanamsa_tt(MALIK_AYA_LAHIRI, tt, &offset, err, sizeof err) != MALIK_OK) {
        fprintf(stderr, "%s\n", err);
        return 1;
    }
    printf("Regulus HIP %u, Lahiri %.6f degrees\n", (unsigned)hip, offset);
    return 0;
}
