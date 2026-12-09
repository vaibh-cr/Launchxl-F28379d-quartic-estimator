#ifndef DSP_CORE_H
#define DSP_CORE_H

#include <stdint.h>

typedef struct {
    float re;
    float im;
} complex_t;

/* ================= FFT ================= */
void fft_radix2(complex_t *x, uint16_t N);

/* ================= Quartic Polynomial ================= */
// Generates the FULL exact coefficients for the quartic polynomial
void quartic_poly_exact(
    float N, float fs,
    float fbin[3],
    complex_t X[3],
    float Q[5]
);

/* ================= Quartic Solver ================= */
float solve_quartic_newton(float Q[5]);

#endif // DSP_CORE_H
