# Gravitational Wave Detection & DSP Pipeline (GW150914)

An end-to-end Python digital signal processing (DSP) pipeline that ingests raw 4096 Hz laser interferometer strain data from the [Gravitational Wave Open Science Center (GWOSC)](https://gwosc.org/) and recovers the binary black hole merger **GW150914** in both the **LIGO Hanford (H1)** and **LIGO Livingston (L1)** detectors.

The project is built as six numbered, sequential scripts. Each script handles one stage of the signal chain, from raw telemetry to a final multi-detector validation dashboard, and each can be run and inspected on its own once the previous stage has produced its outputs.

![GW150914 Multi-Detector DSP Validation Dashboard](figures/gw150914_dsp_dashboard.png)

---

## Table of Contents

- [Detection Summary](#detection-summary)
- [Background](#background)
- [Pipeline Overview](#pipeline-overview)
- [Signal Processing Methodology](#signal-processing-methodology)
- [Repository Structure](#repository-structure)
- [Installation](#installation)
- [Running the Pipeline](#running-the-pipeline)
- [Outputs](#outputs)
- [Configuration and Tunable Parameters](#configuration-and-tunable-parameters)
- [Interpreting the Results](#interpreting-the-results)
- [Known Limitations and Notes](#known-limitations-and-notes)
- [Troubleshooting](#troubleshooting)
- [Data Attribution](#data-attribution)
- [References](#references)
- [License](#license)

---

## Detection Summary

| Quantity                                               | Value           |
| ------------------------------------------------------ | --------------- |
| Event                                                  | GW150914        |
| GPS merger time                                        | `1126259462.42` |
| Detector-frame primary mass $m_1$                      | $39.0\,M_\odot$ |
| Detector-frame secondary mass $m_2$                    | $32.0\,M_\odot$ |
| Detector-frame chirp mass $\mathcal{M}_{\mathrm{det}}$ | $30.7\,M_\odot$ |
| Peak matched-filter SNR, H1 (Hanford)                  | $13.1\,\sigma$  |
| Peak matched-filter SNR, L1 (Livingston)               | $8.4\,\sigma$   |
| Combined network SNR                                   | $15.6\,\sigma$  |
| Measured arrival delay $\Delta t_{\mathrm{H1-L1}}$     | $+7.32$ ms      |
| Light-travel limit (3,002 km baseline)                 | $\pm 10.01$ ms  |

The measured arrival delay falls within the physical light-travel limit for the Hanford–Livingston baseline. The SNR values above are the reported results from the pipeline's matched-filter stage (script 05 and the dashboard in script 06).

---

## Background

### The Event

GW150914 was the first direct observation of gravitational waves, reported by the LIGO Scientific and Virgo Collaborations in 2016. Two black holes, with masses of roughly 36 and 29 solar masses in the source frame, spiraled together and merged. The gravitational wave signal reached Earth as a chirp: a tone that rises in both frequency and amplitude over roughly a quarter of a second before the merger and ends in a short ringdown.

### The Signal Problem

The strain signal $h(t)$ at the detectors is on the order of $10^{-21}$. The detector output is dominated by noise, including low-frequency seismic motion, thermal noise, and quantum shot noise, whose power varies by more than ten orders of magnitude across frequency. The raw data is not useful by inspection. The pipeline recovers the signal through whitening, filtering, template matching, and time-frequency analysis.

### Why Two Detectors

LIGO has two detectors about 3,002 km apart. A real astrophysical signal should appear in both within the light-travel time between sites, about 10 ms. Requiring a coincident detection in both detectors is one of the main tools for rejecting local noise.

---

## Pipeline Overview

| Step | Script                            | Purpose                                                                 | Key Outputs                   |
| ---- | --------------------------------- | ----------------------------------------------------------------------- | ----------------------------- |
| 1    | `01_fetch_strain_data.py`         | Download and read GWOSC HDF5 strain files, print telemetry summary      | `01_raw_strain_telemetry.png` |
| 2    | `02_psd_and_whitening.py`         | Estimate the noise PSD with Welch's method and whiten the data          | `02_psd_and_whitening.png`    |
| 3    | `03_bandpass_notch.py`            | Apply zero-phase Butterworth bandpass and notch filters                 | `03_bandpass_notch.png`       |
| 4    | `04_chirp_template.py`            | Synthesize an analytical Newtonian inspiral template                    | `04_chirp_template.png`       |
| 5    | `05_matched_filter_snr.py`        | Compute the complex Wiener matched-filter SNR and inter-detector timing | `05_matched_filter_snr.png`   |
| 6    | `06_time_frequency_qtransform.py` | Compute constant-Q spectrograms and build the 4-panel dashboard         | `gw150914_dsp_dashboard.png`  |

Each script resolves its paths relative to the project root, so it can be run from any working directory.

---

## Signal Processing Methodology

### Stage 1: Data Ingestion (`01_fetch_strain_data.py`)

The script downloads the 32-second, 4096 Hz public strain files for H1 and L1 from GWOSC's GWTC-1 confident-event release (`GW150914/v3`). Files are cached in `data/` as `H1_strain.hdf5` and `L1_strain.hdf5`. If a cached file exists, it is reused and not downloaded again.

Each HDF5 file stores the strain in the dataset `strain/Strain`. The sample spacing `dt` and GPS start time `Xstart` are read from the dataset attributes, and the time axis is reconstructed as

$$t_k = t_{\mathrm{GPS,start}} + k\,\Delta t, \qquad \Delta t = \frac{1}{4096\ \mathrm{Hz}}$$

Over 32 seconds this gives $N = 131{,}072$ samples per detector and a frequency resolution of $\Delta f = 1/32\ \mathrm{Hz}$.

### Stage 2: Colored-Noise Modeling and Whitening (`02_psd_and_whitening.py`)

Detector noise is "colored," meaning its power is not flat across frequency. Whitening removes this coloring so that every frequency bin has comparable noise power. This is necessary before any matched filtering.

**PSD estimation.** The one-sided power spectral density $S_n(f)$ is estimated with Welch's method, using 4-second Hann-windowed segments with 50% overlap. This gives a frequency resolution of 0.25 Hz and averages across segments to reduce the variance of the estimate.

**Whitening.** The discrete Fourier transform of the full 32-second strain is divided by the amplitude spectral density, interpolated onto the FFT frequency grid:

$$\tilde{s}_{\mathrm{white}}(f) = \frac{\tilde{s}(f)}{\sqrt{S_n(f) / (2\,\Delta t)}}$$

The factor $\sqrt{2\,\Delta t}$ sets the whitened output to unit variance, so the whitened noise has $\sigma \approx 1$. The inverse FFT returns the whitened time series.

**DC offset removal.** Each detector's file can carry a constant offset (a nonzero mean). Because the DC bin of the FFT has a leakage-dominated ASD, dividing it by that ASD can produce a large, spurious constant in the whitened series. The pipeline therefore subtracts the segment mean before the FFT and sets the 0 Hz whitened bin to zero. The 0 Hz bin carries no astrophysical signal, and the matched filter and bandpass both exclude it anyway.

**Edge handling.** The FFT treats the segment as periodic, so the first and last seconds can contain wrap-around artifacts. The validation step reports the noise standard deviation over a trimmed interval that excludes 2 seconds at each edge.

### Stage 3: Bandpass and Notch Conditioning (`03_bandpass_notch.py`, also used in `06_time_frequency_qtransform.py`)

After whitening, two time-domain filters are applied to isolate the astrophysical band and remove power-line interference.

**Bandpass.** A 4th-order Butterworth bandpass filter with a passband of 35–350 Hz is implemented as second-order sections (SOS). It is applied with `sosfiltfilt`, which runs the filter forward and backward. The result has zero phase distortion, so the chirp's timing is preserved.

**Notch filters.** Narrowband IIR notch filters with $Q = 30$ are applied at 60 Hz, 120 Hz, and 180 Hz to suppress AC mains interference and its harmonics. Each notch is also applied with `sosfiltfilt`.

The conditioned output is normalized to unit standard deviation so that amplitudes are expressed in units of $\sigma$.

### Stage 4: Analytical Chirp Template (`04_chirp_template.py`, `05_matched_filter_snr.py`)

The matched filter requires a model of the expected signal. The pipeline uses the leading-order (Newtonian) quadrupole inspiral waveform.

**Chirp mass.** The detector-frame chirp mass is

$$\mathcal{M}_{\mathrm{det}} = \frac{(m_1 m_2)^{3/5}}{(m_1 + m_2)^{1/5}}$$

For $m_1 = 39.0\,M_\odot$ and $m_2 = 32.0\,M_\odot$, this gives $\mathcal{M}_{\mathrm{det}} \approx 30.7\,M_\odot$. The geometric time scale is $t_{\mathrm{chirp}} = G\,\mathcal{M}_{\mathrm{det}} / c^3$.

**ISCO cutoff.** The innermost stable circular orbit frequency for the total mass $M$ is

$$f_{\mathrm{ISCO}} = \frac{c^3}{6^{3/2}\,\pi\,G\,M}$$

For the total detector-frame mass of $71\,M_\odot$, this is approximately 62 Hz.

**Time to merger.** Time before coalescence, $\tau$, as a function of GW frequency $f$ is

$$\tau(f) = \frac{5}{256}\,(\pi f)^{-8/3}\,t_{\mathrm{chirp}}^{-5/3}$$

**Frequency and phase evolution.** Inverting this relation gives the instantaneous frequency and the phase,

$$f(\tau) = \frac{1}{\pi}\left(\frac{5}{256\,\tau}\right)^{3/8} t_{\mathrm{chirp}}^{-5/8}, \qquad \phi(\tau) = -2\left(\frac{\tau}{5\,t_{\mathrm{chirp}}}\right)^{5/8}$$

The waveform is then

$$h(\tau) = A(f)\,w(\tau)\,\cos\phi(\tau), \qquad A(f) = \left(\frac{f}{f_{\mathrm{low}}}\right)^{2/3}$$

where $w(\tau)$ is a Tukey window with $\alpha = 0.15$ that tapers both ends to reduce spectral leakage.

**Frequency range.** Scripts 05 and 06 start the template at $f_{\mathrm{low}} = 30$ Hz and end it at $f_{\mathrm{end}} = \min(1.8\,f_{\mathrm{ISCO}},\ 250\ \mathrm{Hz})$, which is about 111 Hz for these masses. This extends slightly past the Newtonian ISCO to include some late-inspiral power. The inspiral lasts about 0.24 s from 30 Hz to the end of the template.

**Merger alignment.** The template is circularly shifted so that coalescence falls at index 0. A matched-filter peak index then maps directly to a merger time.

Script 04 is a standalone visualization of the template. It normalizes the waveform to unit L2 norm and ends the template at $f_{\mathrm{ISCO}}$ rather than $1.8 f_{\mathrm{ISCO}}$. Scripts 05 and 06 each synthesize their own template internally and do not import script 04. See [Known Limitations](#known-limitations-and-notes).

### Stage 5: Wiener Matched Filtering (`05_matched_filter_snr.py`, also used in `06_time_frequency_qtransform.py`)

The matched filter correlates the detector data with the template, weighting each frequency by the inverse noise PSD. This is the optimal linear detector for a known signal in Gaussian noise.

**Complex SNR time series.** The filter is evaluated in continuous Fourier units by scaling the discrete FFTs by $\Delta t$. Over the passband $[f_{\mathrm{low}}, f_{\mathrm{high}}] = [35, 350]$ Hz,

$$z(t) = 4\int_{f_{\mathrm{low}}}^{f_{\mathrm{high}}} \frac{\tilde{s}(f)\,\tilde{h}^{\ast}(f)}{S_n(f)}\,e^{i 2\pi f t}\,df$$

The integral is computed with an inverse FFT, scaled by $N\,\Delta f = 1/\Delta t$ to complete the integral.

**Normalization.** The template's sensitivity is

$$\sigma_h = \sqrt{4\int_{f_{\mathrm{low}}}^{f_{\mathrm{high}}} \frac{|\tilde{h}(f)|^2}{S_n(f)}\,df}$$

and the SNR time series is

$$\rho(t) = \frac{|z(t)|}{\sigma_h}$$

Using the magnitude $|z(t)|$ gives a phase-invariant envelope. This matters because the signal's arrival phase is unknown, and the real part of $z(t)$ alone would depend on it.

**Detection and timing.** Peaks are searched within $\pm 1.0$ s of the GPS merger time, which excludes FFT wrap-around at the buffer edges. The peak SNR in each detector gives the detection statistic, and the difference between the H1 and L1 peak times gives $\Delta t_{\mathrm{H1-L1}}$. The network SNR is

$$\rho_{\mathrm{net}} = \sqrt{\rho_{\mathrm{H1}}^2 + \rho_{\mathrm{L1}}^2}$$

### Stage 6: Constant-Q Time-Frequency Analysis (`06_time_frequency_qtransform.py`)

The chirp moves through frequency over time, so a single Fourier transform cannot show its evolution. The Q-transform produces a time-frequency map with constant relative resolution across octaves.

**Wavelet bank.** The script defines 120 center frequencies $f_k$ log-spaced between 24 Hz and 400 Hz. For each $f_k$, it applies a Gaussian window in the frequency domain with bandwidth $\sigma_f = f_k / Q$, where $Q = 8$. The window is zero for negative frequencies, which makes the result analytic. Each window is normalized to unit L2 energy.

**Energy map.** The inverse FFT of the windowed data gives a complex time series $w_k(t)$, and the energy is $|w_k(t)|^2$. Each row is divided by its median, so background noise has median energy of about 1.0. Displayed values are in these normalized units, with the colormap clipped at 25.

The result is a spectrogram in which the chirp appears as a bright curve sweeping upward in frequency and ending at merger.

### Stage 7: Validation Dashboard (`06_time_frequency_qtransform.py`)

The final figure has four panels:

- **A.** H1 Q-transform spectrogram over $-0.25$ to $+0.15$ s around the merger, log-frequency axis.
- **B.** L1 Q-transform spectrogram over the same window.
- **C.** Time-domain coincidence overlay. The H1 conditioned strain is plotted alongside the L1 conditioned strain, inverted and shifted by $+6.9$ ms.
- **D.** Matched-filter SNR time series for both detectors over $\pm 2$ s, with the detection threshold of 8.0 marked. The title reports the network SNR and the measured delay.

---

## Repository Structure

```text
ligo-dsp/
├── data/                                    # Cached GWOSC HDF5 strain files (gitignored)
│   ├── H1_strain.hdf5
│   └── L1_strain.hdf5
├── figures/                                 # Diagnostic figures & validation dashboard
│   ├── 01_raw_strain_telemetry.png
│   ├── 02_psd_and_whitening.png
│   ├── 03_bandpass_notch.png
│   ├── 04_chirp_template.png
│   ├── 05_matched_filter_snr.png
│   └── gw150914_dsp_dashboard.png
├── scripts/
│   ├── 01_fetch_strain_data.py              # GWOSC HDF5 ingestion & telemetry inspection
│   ├── 02_psd_and_whitening.py              # Welch PSD noise modeling & spectral whitening
│   ├── 03_bandpass_notch.py                 # Zero-phase Butterworth bandpass & notch filters
│   ├── 04_chirp_template.py                 # Analytical Newtonian quadrupole chirp synthesis
│   ├── 05_matched_filter_snr.py             # Frequency-domain Wiener matched filtering & timing
│   └── 06_time_frequency_qtransform.py      # Constant-Q spectrograms & 4-panel validation dashboard
├── .gitignore
├── requirements.txt
└── README.md
```

The `data/` directory is created automatically on the first run of script 01. The `figures/` directory is created by whichever script runs first.

---

## Installation

### Requirements

- Python 3.9 or newer
- NumPy
- SciPy
- h5py
- Matplotlib
- An internet connection for the first run, to download the strain files

### Setup

```bash
# 1. Clone the repository
git clone https://github.com/<your-username>/ligo-dsp.git
cd ligo-dsp

# 2. Create and activate a virtual environment
python3 -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate

# 3. Install dependencies
pip install -r requirements.txt
```

---

## Running the Pipeline

Run the scripts in order. Each one depends on files produced by the first.

```bash
python scripts/01_fetch_strain_data.py
python scripts/02_psd_and_whitening.py
python scripts/03_bandpass_notch.py
python scripts/04_chirp_template.py
python scripts/05_matched_filter_snr.py
python scripts/06_time_frequency_qtransform.py
```

Script 01 is the only one that needs the network. It downloads about 32 seconds of data per detector, and later runs reuse the cached files.

Each script calls `plt.show()` after saving its figure. In a headless environment, such as a remote server or CI runner, no window will open, and the saved PNG is still written. If a plotting backend causes problems, set `MPLBACKEND=Agg` before running.

Script 05 prints a detection report to the terminal with peak SNR, arrival times, network SNR, and the measured delay.

---

## Outputs

### Terminal Output

- **Script 01:** sampling interval, sample count, GPS time span, and the raw mean and standard deviation of strain for each detector.
- **Script 02:** whitened noise standard deviation for H1 and L1 (target about 1.0).
- **Script 03:** passband and notch summary, peak conditioned excursion in $\sigma$ for each detector.
- **Script 04:** chirp mass, ISCO frequency, in-band inspiral duration.
- **Script 05:** detection report with peak SNR, network SNR, and arrival delay.
- **Script 06:** progress messages and the save path for the dashboard.

### Figures

All figures are saved at 300 dpi to `figures/`.

| File                          | Contents                                                                       |
| ----------------------------- | ------------------------------------------------------------------------------ |
| `01_raw_strain_telemetry.png` | Raw H1 and L1 strain over ±16 s around the merger                              |
| `02_psd_and_whitening.png`    | ASD curves for both detectors, and whitened strain near the merger             |
| `03_bandpass_notch.png`       | Conditioned H1 and L1 chirps, and the inverted-and-shifted coincidence overlay |
| `04_chirp_template.png`       | Synthesized template waveform and its frequency trajectory                     |
| `05_matched_filter_snr.png`   | Wide 28-second SNR time series, and a ±50 ms zoom on the coincidence timing    |
| `gw150914_dsp_dashboard.png`  | Final 4-panel validation dashboard                                             |

---

## Configuration and Tunable Parameters

The parameters below are set as module-level constants or function arguments. Changing them affects the results, so note any changes when reporting numbers.

| Parameter                       | Location               | Default                   | Effect                                                      |
| ------------------------------- | ---------------------- | ------------------------- | ----------------------------------------------------------- |
| `GPS_MERGER`                    | all scripts            | `1126259462.42`           | Reference time for alignment and search windows             |
| `M1_DET`, `M2_DET`              | scripts 04, 05, 06     | `39.0`, `32.0`            | Detector-frame component masses for the template            |
| `seg_duration`                  | scripts 02, 03, 05, 06 | `4.0` s                   | Welch segment length, which sets PSD frequency resolution   |
| `f_low`, `f_high`               | scripts 03, 05, 06     | `35`, `350` Hz            | Bandpass and matched-filter passband                        |
| `notch_freqs`, `Q` (notch)      | scripts 03, 06         | `(60, 120, 180)`, `30`    | Mains interference suppression                              |
| `f_low` (template)              | scripts 04, 05, 06     | `30` Hz                   | Starting frequency of the template                          |
| `f_min`, `f_max`, `n_bins`, `q` | script 06              | `24`, `400`, `120`, `8.0` | Q-transform frequency range, resolution, and quality factor |
| Detection threshold             | scripts 05, 06         | `8.0`                     | Horizontal line on the SNR plots                            |
| Search window                   | scripts 05, 06         | $\pm 1.0$ s               | Range over which the SNR peak is searched                   |
| Dashboard color scale           | script 06              | `vmin=0`, `vmax=25`       | Normalized energy range for the spectrograms                |

To change the event, update `GPS_MERGER`, `M1_DET`, `M2_DET`, and the GWOSC URLs in script 01. The URLs must point to strain files that cover the new event's GPS time.

---

## Interpreting the Results

**Whitening check (script 02).** Both whitened means should be close to 0.0 and both standard deviations close to 1.0. Values far from 1.0 usually mean the PSD estimate is wrong or the data has an unexpected gap.

**Conditioned chirp (script 03).** A real signal should appear as a rising-frequency wiggle in both detectors, with the H1 and L1 features lining up after the inverted, shifted overlay.

**SNR peaks (script 05).** A peak above 8 in both detectors, at consistent times, is the basic detection criterion used in this pipeline. The network SNR combines the two.

**Arrival delay.** The measured H1–L1 delay must fall within $\pm 10.01$ ms. A delay outside that range cannot come from a single astrophysical source in the sky, so it indicates a problem with the data or the analysis.

**Q-transform (script 06).** The chirp should appear as a bright, upward-curving track that ends at the merger time. Background noise should be a uniform color near 1.0 on the normalized scale.

---

## Known Limitations and Notes

This is an educational and demonstration pipeline. It is not a full search pipeline like those used by the LIGO collaborations. The following limitations matter when interpreting its results.

**Template model.** The template is a leading-order Newtonian inspiral with no spin, no eccentricity, and no merger or ringdown model. The LIGO collaborations used numerical-relativity-calibrated waveform models for GW150914, which give better matches to the full signal. The SNR values here are therefore lower bounds on what a full model would achieve.

**Single template.** The pipeline correlates against one template and does not use a template bank. A real search covers a large grid of masses and spins.

**Three template implementations.** Scripts 04, 05, and 06 each contain their own template synthesis, and they differ slightly:

- Script 04 ends the template at $f_{\mathrm{ISCO}}$ and normalizes to unit L2 norm. It is used only for visualization.
- Scripts 05 and 06 end the template at $\min(1.8\,f_{\mathrm{ISCO}}, 250\ \mathrm{Hz})$. Script 05 applies a plain Tukey window, and script 06 applies one with a slightly different structure. The SNR values in the reported results come from scripts 05 and 06.

The scripts should be consolidated into one shared template module so that the template used for visualization is the same one used for matched filtering.

**Hardcoded coincidence shift.** Script 06's dashboard shifts L1 by a fixed +6.9 ms, and script 03 does the same. Script 05 measures the delay directly from the SNR peaks, and that measurement gives +7.32 ms. The two values are close but not identical. For consistency, the dashboard shift should be taken from script 05's measured delay.

**Threshold not calibrated.** The threshold of 8.0 is a conventional value used for illustration. It is not tied to a false alarm rate. A real detection statistic requires background estimation, typically by time-shifting one detector's data against the other, and a calibrated false alarm rate.

**No significance or veto tests.** The pipeline does not include a chi-squared test, a null-stream test, or any background ranking. Peaks in noise can therefore exceed the threshold, and the absence of such peaks in this single 32-second segment should not be taken as evidence of anything beyond this data.

**Single event, single segment.** All analysis uses one 32-second segment around one merger. Results should not be generalized to other events or detector configurations without rerunning with appropriate data.

**PSD estimation.** The PSD is estimated from the same 32-second segment that is then matched-filtered. A proper analysis estimates the PSD from data surrounding the event and excludes the event itself. Using the same segment can slightly bias the SNR.

**Unexplained L1 offset.** The L1 file has a mean of about −1.05×10⁻¹⁸, roughly five times its standard deviation, while H1's mean is negligible. The DC removal above handles this for whitening, so the SNR and figures are unaffected, but the cause of the offset in the file is not established. Check the file's metadata against GWOSC before treating it as a property of the data.

**Arrival delay uncertainty.** The reported delay is read off the grid maximum of each SNR envelope, with no uncertainty estimate. The envelope peaks in the figures are roughly 15–20 ms wide (FWHM), so the quoted +7.32 ms should be treated as uncertain by a few milliseconds until a proper estimate is made.

**Plotting side effects.** `plt.show()` blocks the terminal until the window is closed. Use `MPLBACKEND=Agg` to skip the window.

---

## Troubleshooting

**Download fails or is very slow.** Check the network connection and whether GWOSC is reachable. You can also download the files manually from the URLs in script 01 and place them in `data/` with the names `H1_strain.hdf5` and `L1_strain.hdf5`. Script 01 will then use the cached files.

**`FileNotFoundError` for `data/H1_strain.hdf5`.** Script 01 has not been run, or the files were saved under a different name. Run script 01 first.

**`KeyError: 'strain/Strain'`.** The HDF5 file has a different structure, usually because the wrong GWOSC file was downloaded, such as a 16 kHz version instead of 4 kHz. Delete the cached file and rerun script 01.

**Whitened mean not near 0 or standard deviation far from 1.0.** The mean should be within about 0.01σ of zero after the DC fix. If it is not, check that the strain file is the 4 kHz version and that it is not truncated. Confirm that `dt` matches $1/4096$ s.

**`ModuleNotFoundError`.** Confirm the virtual environment is activated and rerun `pip install -r requirements.txt`.

**Plot windows do not open.** This is expected in headless environments. The PNG files are still saved to `figures/`.

---

## Data Attribution

Public strain data obtained from the [Gravitational Wave Open Science Center (GWOSC)](https://gwosc.org/), a service of LIGO Laboratory, the LIGO Scientific Collaboration, the Virgo Collaboration, and KAGRA.

---

## References

- B. P. Abbott et al. (LIGO Scientific and Virgo Collaborations), "Observation of Gravitational Waves from a Binary Black Hole Merger," _Physical Review Letters_ 116, 061102 (2016).
- B. P. Abbott et al., "GWTC-1: A Gravitational-Wave Transient Catalog of Compact Binary Mergers Observed by LIGO and Virgo during the First and Second Observing Runs," _Physical Review X_ 9, 031040 (2019).
- Gravitational Wave Open Science Center: https://gwosc.org/
- Sathyaprakash, B. S. and Schutz, B. F., "Physics, Astrophysics and Cosmology with Gravitational Waves," _Living Reviews in Relativity_ 12, 2 (2009).
- Chatterji, S. et al., "Multiresolution techniques for the detection of gravitational-wave bursts," _Classical and Quantum Gravity_ 21, S1809 (2004). Source of the constant-Q transform approach.
