#include "dsp_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846f
#endif

int main() {
    uint16_t N = 1024;
    float fs = 100000.0f;
    float f0 = 12345.67f; // True frequency
    float Vm = 1.0f;
    
    complex_t *fftBuf = malloc(N * sizeof(complex_t));

    // Generate CLEAN signal with RECTANGULAR WINDOW
    // The exact quartic polynomial is derived for the raw DFT (no windowing)
    for (int i = 0; i < N; i++) {
        float t = (float)i / fs;
        
        // Use a pure complex exponential to test the math in isolation
        // signal = exp(j * 2*pi*f0*t)
        float phase = 2.0f * (float)M_PI * f0 * t;
        fftBuf[i].re = Vm * cosf(phase);
        fftBuf[i].im = Vm * sinf(phase);
    }

    fft_radix2(fftBuf, N);

    uint16_t peak_bin = 2;
    float best = 0.0f;
    for (uint16_t i = 2; i < N / 2 - 1; i++) {
        float mag2 = fftBuf[i].re*fftBuf[i].re + fftBuf[i].im*fftBuf[i].im;
        if (mag2 > best) {
            best = mag2;
            peak_bin = i;
        }
    }

    complex_t bins[3] = { fftBuf[peak_bin-1], fftBuf[peak_bin], fftBuf[peak_bin+1] };
    float fbin[3] = { 
        (float)(peak_bin-1) * fs / N, 
        (float)peak_bin * fs / N, 
        (float)(peak_bin+1) * fs / N 
    };

    float Q[5];
    quartic_poly_exact((float)N, fs, fbin, bins, Q);

    float root = solve_quartic_newton(Q);
    
    // Exact scaling from the Linux paper reference: 
    // f_est = fbin[1] + (fs/pi)*atan(root)
    float delta_f = atanf(root) * fs / (float)M_PI;
    float f_est = fbin[1] + delta_f;

    printf("True Frequency: %f Hz\n", f0);
    printf("Peak Bin Freq : %f Hz (Bin %d)\n", fbin[1], peak_bin);
    printf("Root (x)      : %f\n", root);
    printf("Est Frequency : %f Hz\n", f_est);
    printf("Error         : %f Hz\n", f_est - f0);

    free(fftBuf);
    return 0;
}
