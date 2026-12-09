# Embedded DSP Realization of the Quartic Polynomial-Based Frequency Estimator

This repository contains the embedded firmware, simulation datasets, and figure data supporting the paper:  
**"Embedded DSP Realization of the Quartic Polynomial based Frequency Estimator: Implementation and Performance Evaluation"**  
*Vaibhavi C. R., Dheeraj Reddy B., Gayathri Narayanan, and Dhanesh G. Kurup*

---

## What This Project Does

Standard FFT-based frequency estimation snaps frequencies onto discrete bins, which limits accuracy unless very large FFT sizes are used. This project implements a fast **quartic polynomial sub-bin frequency estimator** on a **Texas Instruments TMS320F28379D** digital signal processor so high-precision frequency tracking can run in real time on embedded hardware.

At a high level, the system:
1. **Captures a continuous signal** and computes a 1024-point FFT to locate the main frequency peak.
2. **Applies a quartic polynomial solver** using the peak bin and its two neighboring bins to estimate the true frequency between FFT bins.
3. **Refines the estimate in the time domain** using an adjustable undersampling factor (`U`), letting the user trade a small amount of accuracy for much faster execution.
4. **Evaluates precision and hardware trade-offs**, showing why hardware floating-point execution outperforms fixed-point alternatives in speed and weak-signal interference cancellation.

---

## Repository Contents

```text
├── firmware/    # Embedded C code and memory configuration for the DSP
├── raw_data/    # Full trial-by-trial simulation logs, waveforms, and spectra
├── data/        # Final plotted curve values and summary tables from the paper
└── figures/     # Generated plots and hardware test captures
```

---

## `firmware/` — Embedded Code & Support Files

* **`main_c2000_quartic_refined.c`** — Main embedded C program for the TI DSP. It runs the complete real-time pipeline: signal capture, FFT computation, quartic sub-bin estimation, configurable `U`-factor refinement, and serial output to a host PC.
* **`embedded_reference.c`** — Earlier baseline version of the embedded C code before adding the time-domain refinement step, kept for comparison.
* **`2837xD_RAM_lnk_cpu1.cmd`** — Linker configuration file that arranges the DSP's on-chip memory so all FFT and signal buffers fit statically without dynamic memory allocation.
* **`dsp_core.c` & `dsp_core.h`** — Portable C implementation of the FFT and quartic estimator math, separated from hardware-specific code so it can run on a normal PC.
* **`test_bench.c`** — Simple standalone C test program used to verify the estimator math on synthetic test signals before deploying to hardware.

---

## `raw_data/` — Full Underlying Datasets

Contains the complete, unaveraged datasets behind the paper's experiments:

* **`raw_data_fig2_monte_carlo_trials_n128_f01917.csv`** *(15,500 rows)* — Individual Monte Carlo trial results across noise levels (SNR -10 to +50 dB) comparing raw quartic estimation against refined estimation.
* **`raw_data_fig2_sample_waveforms_n128.csv`** *(128 rows)* — Example clean and noisy 128-sample test waveforms at 0 dB, 20 dB, and 40 dB SNR.
* **`raw_data_fig3_normalized_benchmark_trials_n128_f01.csv`** *(310,000 rows)* — Single-precision Monte Carlo trial outputs (10,000 trials per SNR level) for the normalized frequency benchmark.
* **`raw_data_fig5_ufactor_monte_carlo_trials_n1024.csv`** *(10,000 rows)* — Individual Monte Carlo trials showing how different `U`-factor settings (`1, 2, 4, 8, 16`) affect frequency error.
* **`raw_data_fig6_cycle_latency_grid_n128_to_1024.csv`** *(20 rows)* — Execution cycle counts and processing times across different FFT sizes (`128` to `1024`) and `U`-factors.
* **`raw_data_fig7_linker_memory_regions.csv`** *(42 rows)* — Full list of DSP memory regions and sizes extracted from the linker configuration file.
* **`raw_data_fig9a_time_domain_waveforms_1024samples.csv`** *(1,024 rows)* — Time-domain waveforms before and after interference subtraction for floating-point vs. fixed-point math.
* **`raw_data_fig9a_full_512bin_fft_spectrum.csv`** *(512 rows)* — Full 512-bin residual FFT spectrum comparing floating-point and fixed-point quantization noise floors.
* **`raw_data_fig9b_dynamic_range_monte_carlo_trials.csv`** *(400 rows)* — Individual Monte Carlo trials testing weak-target detection across signal amplitude ratios from 10:1 to 1000:1.

---

## `data/` — Plotted Curve & Table Values

Contains the summarized `(x, y)` values directly plotted in the manuscript's figures and tables:

* **`fig2_snr_vs_rmse_n128_f01917.csv`** — Averaged error vs. SNR curve for **Figure 2**.
* **`fig3_normalized_benchmark_n128_f01.csv` & `fig3_normalized_results.dat`** — Averaged error vs. SNR curve for the normalized benchmark in **Figure 3**.
* **`fig4_hardware_validation_measurements.csv`** — Summary measurements from physical DSP hardware testing (20 kHz, 30 kHz, and 99 kHz test tones) for **Figure 4**.
* **`fig5_ufactor_accuracy_tradeoff.csv`** — Accuracy vs. `U`-factor summary values plotted in **Figure 5**.
* **`fig6_latency_vs_fft_size.csv`** — Latency vs. FFT size values plotted in **Figure 6**.
* **`fig8_fpu32_tmu_vs_iq24_cycles.csv`** — Loop execution cycle comparison between floating-point and fixed-point math plotted in **Figure 8**.
* **`fig9a_sic_residual_spectrum_300to1.csv` & `fig9b_sic_dynamic_range_sweep.csv`** — Zoomed residual spectrum and averaged weak-target detection errors plotted in **Figure 9**.
* **`table1_memory_allocation_f28379d.csv`** — Memory footprint summary reported in **Table 1** and **Figure 7**.

---

## `figures/` — Figures & Hardware Captures

Contains the generated performance plots, system block diagram, test setup diagram, and live hardware validation screenshots.
