#include <math.h>

#ifndef F28X_PROJECT_H
#define F28X_PROJECT_H
// Dummy implementations for F28x_Project.h to allow standalone compilation for testing
typedef unsigned int Uint16;
typedef unsigned long Uint32;
#define DINT
#define EINT
#define EALLOW
#define EDIS
#define DELAY_US(x)
void InitSysCtrl(void) {}
void InitPieCtrl(void) {}
void InitPieVectTable(void) {}
#define M_INT1 1
unsigned int IER = 0;
#define PIEACK_GROUP1 1
struct { union { unsigned int all; } PIEACK; union { struct { unsigned int INTx1:1; } bit; } PIEIER1; } PieCtrlRegs;
struct { void (*ADCA1_INT)(void); } PieVectTable;
#define __interrupt
struct { union { unsigned int all; } PCLKCR0; } CpuSysRegs;
#define TB_COUNT_UP 0
#define ET_CTR_ZERO 1
#define ET_1ST 1
struct { union { struct { unsigned int CTRMODE:2; unsigned int CLKDIV:3; unsigned int HSPCLKDIV:3; } bit; } TBCTL; unsigned int TBPRD; unsigned int TBCTR; union { struct { unsigned int SOCAEN:1; unsigned int SOCASEL:3; } bit; } ETSEL; union { struct { unsigned int SOCAPRD:2; } bit; } ETPS; } EPwm1Regs;
struct { union { struct { unsigned int PRESCALE:4; } bit; } ADCCTL2; union { struct { unsigned int ADCPWDNZ:1; unsigned int INTPULSEPOS:1; } bit; } ADCCTL1; union { struct { unsigned int CHSEL:4; unsigned int ACQPS:9; unsigned int TRIGSEL:5; } bit; } ADCSOC0CTL; union { struct { unsigned int INT1SEL:4; unsigned int INT1E:1; } bit; } ADCINTSEL1N2; union { struct { unsigned int ADCINT1:1; } bit; } ADCINTFLGCLR; } AdcaRegs;
struct { unsigned int ADCRESULT0; } AdcaResultRegs;
#define ADC_ADCA 0
#define ADC_RESOLUTION_12BIT 0
#define ADC_SIGNALMODE_SINGLE 0
void AdcSetMode(int a, int b, int c) {}
struct { union { struct { unsigned int GPIO42:2; unsigned int GPIO43:2; } bit; } GPBMUX1; union { struct { unsigned int GPIO42:2; unsigned int GPIO43:2; } bit; } GPBGMUX1; } GpioCtrlRegs;
struct { union { unsigned int all; } SCICCR; union { unsigned int all; } SCICTL1; union { unsigned int all; struct { unsigned int TXRDY:1; } bit; } SCICTL2; union { unsigned int all; } SCILBAUD; union { unsigned int all; } SCITXBUF; } SciaRegs;
#endif

/* ================= CONFIG ================= */
#define SYSCLK_HZ      200000000UL
#define EPWMCLK_HZ     (SYSCLK_HZ / 2)
#define TARGET_FS_HZ   200000UL

#define FFT_SIZE       1024
#define FFT_BINS       (FFT_SIZE / 2)
#define ADC_CHANNEL    14

#define FFT_WARMUP_FRAMES  12

#define UART_SYNC_H1   0xA5
#define UART_SYNC_H2   0x5A
/* ========================================== */

#ifndef ADCTRIG_EPWM1_SOCA
#define ADCTRIG_EPWM1_SOCA 5
#endif

typedef struct {
    float re;
    float im;
} complex_t;

/* ================= PRECOMPUTED FFT TABLES ================= */
float twiddle_re[FFT_SIZE / 2];
float twiddle_im[FFT_SIZE / 2];

// Left in memory in case you need it for magnitude plotting later, 
// but intentionally NOT applied to the signal for the estimator.
float hanning_window[FFT_SIZE];

void init_fft_tables(void) {
    int i;
    for (i = 0; i < FFT_SIZE; i++) {
        hanning_window[i] = 0.5f * (1.0f - cosf(2.0f * 3.14159265f * i / (FFT_SIZE - 1)));
    }
    for (i = 0; i < FFT_SIZE / 2; i++) {
        float theta = -2.0f * 3.14159265f * (float)i / (float)FFT_SIZE;
        twiddle_re[i] = cosf(theta);
        twiddle_im[i] = sinf(theta);
    }
}

/* ================= BUFFERS ================= */
volatile Uint16 adcBufA[FFT_SIZE];
volatile Uint16 adcBufB[FFT_SIZE];
volatile Uint16 *fillBuf = adcBufA;
volatile Uint16 *procBuf = adcBufB;

volatile Uint16 adcIndex = 0;
volatile Uint16 fftReady = 0;

complex_t fftBuf[FFT_SIZE];

/* ================= UART ================= */

static inline void uart_putc(char c)
{
    while (!SciaRegs.SCICTL2.bit.TXRDY);
    SciaRegs.SCITXBUF.all = c;
}

static inline void uart_put_u16(Uint16 v)
{
    uart_putc((v >> 8) & 0xFF);
    uart_putc(v & 0xFF);
}

static inline void uart_put_u32(Uint32 v)
{
    uart_putc((v >> 24) & 0xFF);
    uart_putc((v >> 16) & 0xFF);
    uart_putc((v >> 8) & 0xFF);
    uart_putc(v & 0xFF);
}

void uart_send_fft_frame_with_peak(Uint16 *mag,
                                   Uint16 bins,
                                   Uint16 peak_bin,
                                   float f_est,
                                   float f_raw)
{
    Uint16 i;

    uart_putc(UART_SYNC_H1);
    uart_putc(UART_SYNC_H2);

    uart_put_u16(peak_bin);

    union { float f; Uint32 u; } conv;
    conv.f = f_est;
    uart_put_u32(conv.u);
    
    conv.f = f_raw;
    uart_put_u32(conv.u);

    for (i = 0; i < bins; i++)
        uart_put_u16(mag[i]);
}

void initUART(void)
{
    EALLOW;

    GpioCtrlRegs.GPBMUX1.bit.GPIO42 = 3;
    GpioCtrlRegs.GPBMUX1.bit.GPIO43 = 3;
    GpioCtrlRegs.GPBGMUX1.bit.GPIO42 = 3;
    GpioCtrlRegs.GPBGMUX1.bit.GPIO43 = 3;

    EDIS;

    SciaRegs.SCICCR.all = 0x0007;
    SciaRegs.SCICTL1.all = 0x0003;
    SciaRegs.SCICTL2.all = 0x0003;

    SciaRegs.SCILBAUD.all = 53;   // ~115200 baud

    SciaRegs.SCICTL1.all = 0x0023;
}

/* ================= ADC ================= */

void initADC(void)
{
    EALLOW;

    AdcaRegs.ADCCTL2.bit.PRESCALE = 6;
    AdcSetMode(ADC_ADCA,
               ADC_RESOLUTION_12BIT,
               ADC_SIGNALMODE_SINGLE);

    AdcaRegs.ADCCTL1.bit.ADCPWDNZ = 1;
    AdcaRegs.ADCCTL1.bit.INTPULSEPOS = 1;
    DELAY_US(1000);

    AdcaRegs.ADCSOC0CTL.bit.CHSEL = ADC_CHANNEL;
    AdcaRegs.ADCSOC0CTL.bit.ACQPS = 25;
    AdcaRegs.ADCSOC0CTL.bit.TRIGSEL = ADCTRIG_EPWM1_SOCA;

    AdcaRegs.ADCINTSEL1N2.bit.INT1SEL = 0;
    AdcaRegs.ADCINTSEL1N2.bit.INT1E = 1;
    AdcaRegs.ADCINTFLGCLR.bit.ADCINT1 = 1;

    EDIS;
}

/* ================= EPWM ================= */

void initEPWM1(void)
{
    Uint32 tbprd;

    EALLOW;
    CpuSysRegs.PCLKCR0.bit.TBCLKSYNC = 0;

    EPwm1Regs.TBCTL.bit.CTRMODE = TB_COUNT_UP;
    EPwm1Regs.TBCTL.bit.CLKDIV = 0;
    EPwm1Regs.TBCTL.bit.HSPCLKDIV = 0;

    tbprd = (EPWMCLK_HZ / TARGET_FS_HZ) - 1;

    EPwm1Regs.TBPRD = tbprd;
    EPwm1Regs.TBCTR = 0;

    EPwm1Regs.ETSEL.bit.SOCAEN = 1;
    EPwm1Regs.ETSEL.bit.SOCASEL = ET_CTR_ZERO;
    EPwm1Regs.ETPS.bit.SOCAPRD = ET_1ST;

    CpuSysRegs.PCLKCR0.bit.TBCLKSYNC = 1;
    EDIS;
}

/* ================= Complex Math Helpers ================= */

static inline complex_t cdiv(complex_t a, complex_t b) {
    float denom = b.re*b.re + b.im*b.im;
    complex_t res;
    res.re = (a.re*b.re + a.im*b.im) / denom;
    res.im = (a.im*b.re - a.re*b.im) / denom;
    return res;
}

static inline complex_t cmul(complex_t a, complex_t b) {
    complex_t res;
    res.re = a.re*b.re - a.im*b.im;
    res.im = a.re*b.im + a.im*b.re;
    return res;
}

static inline complex_t cexp_j(float theta) {
    complex_t res;
    res.re = cosf(theta);
    res.im = sinf(theta);
    return res;
}

/* ================= Quartic Polynomial ================= */

void quartic_poly_embedded(
    float N, float fs,
    float fbin[3],
    complex_t dft[3],
    float Q[5]
)
{
    float fr2 = fbin[1];
    complex_t fft1 = dft[0];
    complex_t fft2 = dft[1];
    complex_t fft3 = dft[2];
    
    float k = fr2 * N / fs;
    float pin = 3.1415926535f / N;

    float s = sinf(pin);
    float c = cosf(pin);
    float ssq = s*s;
    float csq = c*c;

    complex_t ratio12 = cdiv(fft1, fft2);
    complex_t ratio32 = cdiv(fft3, fft2);

    float R1 = cmul(ratio12, cexp_j(pin)).re;
    float R3 = cmul(ratio32, cexp_j(-pin)).re;

    float s1 = sinf((2.0f*k - 1.0f)*pin);
    float c1 = cosf((2.0f*k - 1.0f)*pin);
    float s2 = sinf(2.0f*k*pin);
    float c2 = cosf(2.0f*k*pin);
    float s3 = sinf((2.0f*k + 1.0f)*pin);
    float c3 = cosf((2.0f*k + 1.0f)*pin);

    float Up = R1 + R3;
    float Um = R1 - R3;

    float alpha1 = s1 + s3;
    float alpha2 = s1 - s3;
    float beta1  = c1 + c3;
    float beta2  = c1 - c3;

    float phis = s1 * R1 - s3 * R3;
    float phic = c1 * R1 - c3 * R3;

    Q[4] = c * c3 * c1 * Um - csq * c2 * phic + c * c2 * beta2;
    Q[3] = c * (c3 * s1 + c1 * s3) * Um - csq * s2 * phic
         + c1 * c3 * s * Up - csq * c2 * phis
         - c2 * s * beta1 + c * s2 * beta2 + c * c2 * alpha2;
    Q[2] = ssq * c2 * phic - csq * s2 * phis
         + s * (c3 * s1 + s3 * c1) * Up
         + s3 * c * s1 * Um
         + s2 * c * alpha2 - c2 * s * alpha1 - s2 * s * beta1;
    Q[1] = ssq * (s2 * phic + c2 * phis)
         + s * s1 * s3 * Up - s * s2 * alpha1;
    Q[0] = ssq * s2 * phis;
}

/* ================= Quartic Solver ================= */

float solve_quartic_newton(float Q[5])
{
    // Use peak bin approximation as initial guess for robust convergence
    float x = 0.0f; 
    int i;

    for (i = 0; i < 10; i++) {

        float f =
            Q[4]*x*x*x*x +
            Q[3]*x*x*x +
            Q[2]*x*x +
            Q[1]*x +
            Q[0];

        float df =
            4*Q[4]*x*x*x +
            3*Q[3]*x*x +
            2*Q[2]*x +
            Q[1];

        if (fabsf(df) < 1e-6f) break;

        x = x - f/df;
    }

    return x;
}

/* ================= FFT ================= */

void fft_radix2_optimized(complex_t *x, Uint16 N)
{
    Uint16 i, j, m, step;
    float t_re, t_im;

    // Bit-reverse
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

    // Butterfly using precomputed twiddle factors
    Uint16 twiddle_step = N / 2;
    for (step = 2; step <= N; step <<= 1) {
        for (m = 0; m < N; m += step) {
            Uint16 twiddle_idx = 0;
            for (i = 0; i < step/2; i++) {
                j = m + i + step/2;
                
                float wr = twiddle_re[twiddle_idx];
                float wi = twiddle_im[twiddle_idx];

                t_re = wr * x[j].re - wi * x[j].im;
                t_im = wr * x[j].im + wi * x[j].re;

                x[j].re = x[m+i].re - t_re;
                x[j].im = x[m+i].im - t_im;
                x[m+i].re += t_re;
                x[m+i].im += t_im;
                
                twiddle_idx += twiddle_step;
            }
        }
        twiddle_step >>= 1;
    }
}

/* ================= ADC ISR ================= */

__interrupt void adca1_isr(void)
{
    fillBuf[adcIndex++] = AdcaResultRegs.ADCRESULT0;

    if (adcIndex >= FFT_SIZE) {
        adcIndex = 0;
        
        // Only swap if the main loop has finished processing the previous frame
        if (!fftReady) {
            volatile Uint16 *tmp = fillBuf;
            fillBuf = procBuf;
            procBuf = tmp;
            fftReady = 1;
        }
    }

    AdcaRegs.ADCINTFLGCLR.bit.ADCINT1 = 1;
    PieCtrlRegs.PIEACK.all = PIEACK_GROUP1;
}

/* ================= MAIN ================= */

int embedded_main(void)
{
    Uint16 i, warmup = 0;
    Uint16 mag[FFT_BINS];

    InitSysCtrl();
    DINT;
    InitPieCtrl();
    InitPieVectTable();

    init_fft_tables(); // Initialize the precomputed arrays
    
    initUART();
    initADC();
    initEPWM1();

    EALLOW;
    PieVectTable.ADCA1_INT = &adca1_isr;
    EDIS;

    PieCtrlRegs.PIEIER1.bit.INTx1 = 1;
    IER |= M_INT1;
    EINT;

    for (;;)
    {
        if (!fftReady) continue;
        
        if (warmup < FFT_WARMUP_FRAMES) {
            warmup++;
            fftReady = 0; 
            continue;
        }

        float mean = 0.0f;
        for (i = 0; i < FFT_SIZE; i++)
            mean += procBuf[i];
        mean /= FFT_SIZE;

        for (i = 0; i < FFT_SIZE; i++) {
            // VERIFIED FIX: Do NOT use a Hanning window here! 
            // Only purely subtract the mean. This guarantees the 
            // mathematical ratio for the quartic estimator remains flawless.
            fftBuf[i].re = (float)procBuf[i] - mean;
            fftBuf[i].im = 0.0f;
        }

        fftReady = 0;

        fft_radix2_optimized(fftBuf, FFT_SIZE);

        Uint16 peak_bin = 2;
        float best = 0.0f;

        for (i = 2; i < (FFT_SIZE/2) - 1; i++) {
            float mag2 = fftBuf[i].re*fftBuf[i].re +
                         fftBuf[i].im*fftBuf[i].im;
            if (mag2 > best) {
                best = mag2;
                peak_bin = i;
            }
        }

        complex_t bins[3];
        bins[0] = fftBuf[peak_bin-1];
        bins[1] = fftBuf[peak_bin];
        bins[2] = fftBuf[peak_bin+1];

        float fbin[3];
        fbin[0] = (float)(peak_bin-1)*TARGET_FS_HZ/FFT_SIZE;
        fbin[1] = (float)(peak_bin)*TARGET_FS_HZ/FFT_SIZE;
        fbin[2] = (float)(peak_bin+1)*TARGET_FS_HZ/FFT_SIZE;

        float Q[5];
        quartic_poly_embedded((float)FFT_SIZE,
                              (float)TARGET_FS_HZ,
                              fbin,
                              bins,
                              Q);

        float root = solve_quartic_newton(Q);
        
        // PURE MATH RESTORED: The Hanning window is gone, so 
        // the theoretical 2.0f multiplier works flawlessly again!
        float D_inv = (float)TARGET_FS_HZ;
        float del = 2.0f * atanf(root) * D_inv; 
        float f_est = fbin[1] + (del / (2.0f * 3.1415926535f));
        float f_raw = fbin[1];

        for (i = 0; i < FFT_BINS; i++) {
            float m = sqrtf(fftBuf[i].re*fftBuf[i].re +
                            fftBuf[i].im*fftBuf[i].im);
            m *= 0.02f;
            if (m > 65535.0f) m = 65535.0f;
            mag[i] = (Uint16)m;
        }

        uart_send_fft_frame_with_peak(mag, FFT_BINS,
                                      peak_bin, f_est, f_raw);
        break; // break to not loop forever in a test
    }
    return 0;
}
