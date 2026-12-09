#include "dsp_core.h"
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846f
#endif

void fft_radix2(complex_t *x, uint16_t N)
{
    uint16_t i, j, m, step;
    float t_re, t_im;

    j = 0;
    for (i = 1; i < N; i++) {
        step = N >> 1;
        while (j & step) { j ^= step; step >>= 1; }
        j |= step;
        if (i < j) {
            complex_t tmp = x[i];
            x[i] = x[j];
            x[j] = tmp;
        }
    }

    for (step = 2; step <= N; step <<= 1) {
        float theta = -2.0f * (float)M_PI / step;
        float wpr = cosf(theta);
        float wpi = sinf(theta);

        for (m = 0; m < N; m += step) {
            float wr = 1.0f, wi = 0.0f;
            for (i = 0; i < step/2; i++) {
                j = m + i + step/2;

                t_re = wr * x[j].re - wi * x[j].im;
                t_im = wr * x[j].im + wi * x[j].re;

                x[j].re = x[m+i].re - t_re;
                x[j].im = x[m+i].im - t_im;
                x[m+i].re += t_re;
                x[m+i].im += t_im;

                float tmp = wr;
                wr = tmp * wpr - wi * wpi;
                wi = wi * wpr + tmp * wpi;
            }
        }
    }
}

void quartic_poly_exact(
    float N, float fs,
    float fbin[3],
    complex_t X[3],
    float Q[5]
)
{
    float fr2 = fbin[1];
    float k = fr2 * N / fs;
    float pin = (float)M_PI / N;

    float s = sinf(pin);
    float c = cosf(pin);
    float ssq = s * s;
    float csq = c * c;

    float denom = X[1].re*X[1].re + X[1].im*X[1].im;

    /* Complex Ratios: ratio12 = X[0]/X[1], ratio32 = X[2]/X[1] */
    float r12_re = (X[0].re*X[1].re + X[0].im*X[1].im) / denom;
    float r12_im = (X[0].im*X[1].re - X[0].re*X[1].im) / denom;
    
    float r32_re = (X[2].re*X[1].re + X[2].im*X[1].im) / denom;
    float r32_im = (X[2].im*X[1].re - X[2].re*X[1].im) / denom;

    /* Phase corrected real parts: R1 = Re(ratio12 * exp(j*pin)), R3 = Re(ratio32 * exp(-j*pin)) */
    float R1 = r12_re * c - r12_im * s;
    float R3 = r32_re * c + r32_im * s;

    float s1 = sinf((2.0f * k - 1.0f) * pin);
    float c1 = cosf((2.0f * k - 1.0f) * pin);
    float s2 = sinf(2.0f * k * pin);
    float c2 = cosf(2.0f * k * pin);
    float s3 = sinf((2.0f * k + 1.0f) * pin);
    float c3 = cosf((2.0f * k + 1.0f) * pin);

    float Up = R1 + R3;
    float Um = R1 - R3;

    float alpha1 = s1 + s3;
    float alpha2 = s1 - s3;
    float beta1  = c1 + c3;
    float beta2  = c1 - c3;

    float phis = s1 * R1 - s3 * R3;
    float phic = c1 * R1 - c3 * R3;

    /* Exact Quartic Polynomial Coefficients */
    Q[4] = c * c3 * c1 * Um - csq * c2 * phic + c * c2 * beta2;
    Q[3] = c * (c3 * s1 + c1 * s3) * Um - csq * s2 * phic + c1 * c3 * s * Up - csq * c2 * phis - c2 * s * beta1 + c * s2 * beta2 + c * c2 * alpha2;
    Q[2] = ssq * c2 * phic - csq * s2 * phis + s * (c3 * s1 + s3 * c1) * Up + s3 * c * s1 * Um + s2 * c * alpha2 - c2 * s * alpha1 - s2 * s * beta1;
    Q[1] = ssq * (s2 * phic + c2 * phis) + s * s1 * s3 * Up - s * s2 * alpha1;
    Q[0] = ssq * s2 * phis;
}

float solve_quartic_newton(float Q[5])
{
    float x = 0.0f;
    int i;

    /* Start Newton's method near 0.0 */
    for (i = 0; i < 10; i++) {
        /* Horner's method */
        float f  = (((Q[4]*x + Q[3])*x + Q[2])*x + Q[1])*x + Q[0];
        float df = ((4.0f*Q[4]*x + 3.0f*Q[3])*x + 2.0f*Q[2])*x + Q[1];

        if (fabsf(df) < 1e-6f) break;

        x = x - f / df;
    }

    return x;
}
