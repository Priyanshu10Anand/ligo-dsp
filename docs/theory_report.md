# Theory Report: Physics and Mathematics of the GW150914 DSP Pipeline

This report explains the physical model and the mathematical methods behind each stage of the pipeline in `scripts/01` through `scripts/06`. It is meant to be read alongside the code and the README. It derives the key results where that is short enough to follow, states the rest with references to where they come from, and points out where the implementation makes simplifications.

---

## Contents

1. [Notation and Units](#1-notation-and-units)
2. [Gravitational Waves from a Compact Binary](#2-gravitational-waves-from-a-compact-binary)
3. [The Inspiral Chirp](#3-the-inspiral-chirp)
4. [The Gravitational Wave Strain at a Detector](#4-the-gravitational-wave-strain-at-a-detector)
5. [Noise Model and Power Spectral Density](#5-noise-model-and-power-spectral-density)
6. [Whitening](#6-whitening)
7. [Zero-Phase Filtering](#7-zero-phase-filtering)
8. [Matched Filtering](#8-matched-filtering)
9. [Constant-Q Time-Frequency Analysis](#9-constant-q-time-frequency-analysis)
10. [Coincidence and Timing](#10-coincidence-and-timing)
11. [Statistical Interpretation of the SNR](#11-statistical-interpretation-of-the-snr)
12. [Where the Implementation Simplifies the Theory](#12-where-the-implementation-simplifies-the-theory)
13. [References](#13-references)

---

## 1. Notation and Units

The derivations use geometric units where convenient, but the code works in SI. The key symbols are:

| Symbol                             | Meaning                                            |
| ---------------------------------- | -------------------------------------------------- |
| G, c                               | Gravitational constant, speed of light             |
| M☉                                 | Solar mass                                         |
| m<sub>1</sub>, m<sub>2</sub>       | Component masses (detector frame)                  |
| M = m<sub>1</sub> + m<sub>2</sub>  | Total mass                                         |
| μ = m<sub>1</sub>m<sub>2</sub> / M | Reduced mass                                       |
| ℳ                                  | Chirp mass, ℳ = μ<sup>3/5</sup> M<sup>2/5</sup>    |
| t<sub>c</sub> = Gℳ/c<sup>3</sup>   | Chirp time scale (seconds)                         |
| f, ω = 2πf                         | Gravitational-wave frequency and angular frequency |
| τ                                  | Time remaining before coalescence                  |
| h(t)                               | Gravitational-wave strain (dimensionless)          |
| x̃(f)                               | Continuous Fourier transform of x(t)               |
| S<sub>n</sub>(f)                   | One-sided power spectral density of detector noise |
| Δt = 1/4096 s                      | Sampling interval                                  |
| N = 131,072                        | Samples per 32-second segment                      |

The chirp mass can be written as $\mathcal{M} = (m_1 m_2)^{3/5} / (m_1 + m_2)^{1/5}$. For GW150914, the detector-frame values are $m_1 = 39.0\,M_\odot$, $m_2 = 32.0\,M_\odot$, giving $\mathcal{M}_{\mathrm{det}} \approx 30.7\,M_\odot$. The source-frame masses are smaller by the factor $1+z \approx 1.09$, and the detector-frame quantities are what the pipeline uses.

---

## 2. Gravitational Waves from a Compact Binary

### 2.1 Linearized gravity

Einstein's field equations, linearized about flat spacetime with metric $g_{\mu\nu} = \eta_{\mu\nu} + h_{\mu\nu}$ and a Lorenz gauge, reduce to a wave equation for the trace-reversed perturbation $\bar{h}_{\mu\nu}$:

$$\Box \bar{h}_{\mu\nu} = -\frac{16\pi G}{c^4} T_{\mu\nu}$$

Far from a source, the solution is a transverse, traceless wave. Its two polarization components, $h_+$ and $h_\times$, describe how a ring of free test masses is stretched and squeezed perpendicular to the propagation direction.

### 2.2 The quadrupole formula

For slow-motion, weak-field sources, the leading radiation comes from the mass quadrupole moment $Q^{ij}$. The far-zone strain is

$$h_{ij}^{\mathrm{TT}}(t, \mathbf{x}) = \frac{2G}{c^4 r} \ddot{Q}_{ij}^{\mathrm{TT}}\!\left(t - \frac{r}{c}\right)$$

where $\ddot{Q}$ is the second time derivative of the reduced quadrupole moment, $Q^{ij} = \int \rho\,(x^i x^j - \tfrac{1}{3}\delta^{ij} r^2)\,d^3x$. For a binary of separation $r$ and orbital angular frequency $\omega$, this gives an amplitude that scales as $\mu r^2 \omega^2 / r$ and an oscillation at $2\omega$. The factor of two arises because the quadrupole of a binary returns to the same configuration after half an orbit.

### 2.3 Radiated power

The power carried away by gravitational waves from a quadrupole source is

$$P = \frac{G}{5c^5} \left\langle \dddot{Q}_{ij} \dddot{Q}^{ij} \right\rangle$$

For a circular binary, this evaluates to

$$P = \frac{32}{5}\,\frac{G}{c^5}\,\mu^2 r^4 \omega^6$$

This is the key formula. It shows that the radiated power grows rapidly with orbital frequency, and that a binary with a small separation radiates strongly.

---

## 3. The Inspiral Chirp

### 3.1 Newtonian orbit

For a circular orbit in Newtonian gravity, the total energy and Kepler's law are

$$E = -\frac{G m_1 m_2}{2r} = -\frac{1}{2}\mu (GM\omega)^{2/3}, \qquad \omega^2 = \frac{GM}{r^3}$$

Eliminating $r$ using Kepler's law, $r = (GM/\omega^2)^{1/3}$, gives the power in terms of $\omega$ alone:

$$P = \frac{32}{5}\,\frac{G}{c^5}\,\mu^2 (GM)^{4/3}\,\omega^{10/3}$$

### 3.2 Evolution of the frequency

Energy balance requires $dE/dt = -P$. Differentiating the energy:

$$\frac{dE}{dt} = -\frac{1}{3}\mu (GM)^{2/3}\,\omega^{-1/3}\,\dot{\omega}$$

Setting this equal to $-P$ and solving for $\dot{\omega}$:

$$\dot{\omega} = \frac{96}{5}\,\frac{G}{c^5}\,\mu\,(GM)^{2/3}\,\omega^{11/3}$$

Using $\mu M^{2/3} = \mathcal{M}^{5/3}$, the prefactor simplifies to a power of the chirp time:

$$\dot{\omega} = \frac{96}{5}\left(\frac{G\mathcal{M}}{c^3}\right)^{5/3} \omega^{11/3} = \frac{96}{5}\,t_c^{5/3}\,\omega^{11/3}$$

Since the gravitational-wave frequency is $f = \omega/\pi$, the equation for $f$ is

$$\dot{f} = \frac{96}{5}\,\pi^{8/3}\,t_c^{5/3}\,f^{11/3}$$

The chirp mass $\mathcal{M}$ fully determines the frequency evolution at leading order. This is why the chirp mass is the best-measured combination of masses from the inspiral.

### 3.3 Time to coalescence

Integrating $dt = df/\dot{f}$ from frequency $f$ to infinity gives the time remaining before coalescence:

$$\tau(f) = \int_f^\infty \frac{df'}{\dot{f}'} = \frac{5}{256}\,(\pi f)^{-8/3}\,t_c^{-5/3}$$

Inverting this relation gives the frequency as a function of time to merger:

$$f(\tau) = \frac{1}{\pi}\left(\frac{5}{256\,\tau}\right)^{3/8} t_c^{-5/8}$$

This is the instantaneous frequency used in `04_chirp_template.py` and in the template synthesis of scripts 05 and 06.

### 3.4 Orbital phase

The orbital phase satisfies $d\phi/dt = \omega$. Integrating this with $\tau$ as the variable gives

$$\phi(\tau) = \phi_c - 2\left(\frac{\tau}{5\,t_c}\right)^{5/8}$$

where $\phi_c$ is the phase at coalescence. The code sets $\phi_c = 0$ by subtracting the final sample's phase. The gravitational-wave phase is twice the orbital phase, and the template cosine uses the gravitational-wave phase: $h \propto \cos\Phi_{\mathrm{GW}}$ with $\Phi_{\mathrm{GW}} = 2\phi$. Since $d\Phi_{\mathrm{GW}}/dt = 2\omega = 2\pi f$, the cosine oscillates at the stated frequency $f$.

### 3.5 Amplitude

The strain amplitude from the quadrupole formula, for a binary at luminosity distance $d_L$ viewed at inclination $\iota$, is

$$h_+(t) = \frac{4}{d_L}\left(\frac{G\mathcal{M}}{c^2}\right)^{5/3}\left(\frac{\pi f}{c}\right)^{2/3}\frac{1 + \cos^2\iota}{2}\,\cos\Phi_{\mathrm{GW}}(t), \qquad h_\times(t) = \frac{4}{d_L}\left(\frac{G\mathcal{M}}{c^2}\right)^{5/3}\left(\frac{\pi f}{c}\right)^{2/3}\cos\iota\,\sin\Phi_{\mathrm{GW}}(t)$$

The amplitude grows as $f^{2/3}$, which is the scaling the template uses, written as $A(f) = (f/f_{\mathrm{low}})^{2/3}$ with the constant prefactor removed. Since the template is normalized in the code, the absolute prefactor does not matter for the SNR.

### 3.6 Order-of-magnitude check

Taking $\mathcal{M}_{\mathrm{src}} \approx 28.6\,M_\odot$ and $d_L \approx 410$ Mpc (the approximate published luminosity distance), and evaluating at $f \approx 150$ Hz with $\iota \approx 0$:

- $G\mathcal{M}/c^2 \approx 42$ km, so $(G\mathcal{M}/c^2)^{5/3} \approx 5 \times 10^7\ \mathrm{m}^{5/3}$
- $(\pi f/c)^{2/3} \approx 1.4 \times 10^{-4}\ \mathrm{m}^{-2/3}$
- $d_L \approx 1.3 \times 10^{25}$ m

This gives $h \approx 4 \times 6.9 \times 10^3 / (1.3 \times 10^{25}) \approx 2 \times 10^{-21}$, consistent with the strain scale quoted in the README.

### 3.7 Duration of the signal in band

From the time-to-coalescence formula, with $t_c = 1.51 \times 10^{-4}$ s:

- $\tau(30\,\mathrm{Hz}) \approx 0.25$ s
- $\tau(62\,\mathrm{Hz}) \approx 0.036$ s (the Newtonian ISCO for $M = 71\,M_\odot$)
- $\tau(111\,\mathrm{Hz}) \approx 0.008$ s

The template from 30 Hz to 111 Hz therefore lasts about 0.24 s, and the portion from 30 Hz to the ISCO lasts about 0.21 s. This is the "quarter second" chirp familiar from the GW150914 observation.

### 3.8 ISCO

The innermost stable circular orbit in the Schwarzschild geometry is at $r_{\mathrm{ISCO}} = 6GM/c^2$. Substituting into Kepler's law gives the orbital frequency there, $\omega_{\mathrm{ISCO}} = c^3/(6^{3/2} GM)$, and the gravitational-wave frequency is

$$f_{\mathrm{ISCO}} = \frac{c^3}{6^{3/2}\,\pi\,G\,M}$$

For $M = 71\,M_\odot$, $f_{\mathrm{ISCO}} \approx 62$ Hz. The Newtonian model does not describe the plunge and merger, so the template cannot be trusted there. Scripts 05 and 06 extend the template to $\min(1.8\,f_{\mathrm{ISCO}}, 250\ \mathrm{Hz})$, about 111 Hz, to include some late-inspiral power. This is a heuristic extension and not a physical cutoff.

---

## 4. The Gravitational Wave Strain at a Detector

### 4.1 Interferometer response

A laser interferometer measures the differential change in arm length. For an arm of length $L$ oriented along unit vector $\hat{n}$, the fractional length change is $\delta L / L = \tfrac{1}{2} h_{ij} \hat{n}^i \hat{n}^j$. Taking the difference of the two arms (which is why L-shaped interferometers are used) gives the detector strain

$$h(t) = F_+(\theta, \varphi, \psi)\,h_+(t) + F_\times(\theta, \varphi, \psi)\,h_\times(t)$$

The antenna pattern functions $F_+$ and $F_\times$ depend on the source sky position $(\theta, \varphi)$, the polarization angle $\psi$, and the detector's orientation. They can be positive or negative, and they are different for each detector.

### 4.2 Time delay between detectors

A wavefront arriving from direction $\hat{k}$ reaches detector $A$ and detector $B$ at times differing by

$$\Delta t_{AB} = \frac{\mathbf{d}_{AB}\cdot\hat{k}}{c}$$

where $\mathbf{d}_{AB}$ is the baseline vector between the two sites. The maximum possible delay is $|\mathbf{d}_{AB}|/c$. For Hanford–Livingston, $|\mathbf{d}| \approx 3002$ km, so

$$|\Delta t|_{\max} = \frac{3.002 \times 10^6\ \mathrm{m}}{2.998 \times 10^8\ \mathrm{m/s}} \approx 10.01\ \mathrm{ms}$$

This is the light-travel limit used in script 05. The measured H1–L1 delay of +7.32 ms is inside this bound, as it must be for a signal from a single direction on the sky.

A single delay constrains the source direction only to a ring (an annulus) on the sky. Combining the delay with the relative amplitudes measured by each detector, and with more detectors, narrows the localization.

### 4.3 Why L1 is inverted in the coincidence plots

Scripts 03 and 06 plot $-\text{cond}_{L1}$ shifted by $+6.9$ ms. This is not a general property of detectors. The sign of the signal in each detector depends on the antenna pattern, which depends on the source sky position and polarization. For GW150914, the relative sign of the two detector responses is negative, so inverting L1 aligns the two waveforms visually. The shift of 6.9 ms is a fixed choice in the plotting code, while the measured value is +7.32 ms. Both are consistent with the physical delay limit. See Section 12.

---

## 5. Noise Model and Power Spectral Density

### 5.1 Stochastic model

Over a 32-second segment, the detector output is modeled as

$$d(t) = s(t) + n(t)$$

where $s(t)$ is the signal (possibly zero) and $n(t)$ is noise. The noise is assumed to be a stationary, zero-mean Gaussian process, with autocorrelation $R(\tau) = \langle n(t)\,n(t+\tau)\rangle$. Stationarity and Gaussianity are approximations. Real detectors contain non-stationary transients called glitches, and their statistics have heavier tails than Gaussian. The matched-filter theory below assumes Gaussian noise, and Section 11 discusses the consequences.

### 5.2 Definition of the one-sided PSD

By the Wiener–Khinchin theorem, the power spectral density is the Fourier transform of the autocorrelation:

$$S_n(f) = \int_{-\infty}^{\infty} R(\tau)\,e^{-2\pi i f \tau}\,d\tau$$

For real data, $S_n(-f) = S_n(f)$, so the one-sided PSD is defined as $S_n^{\mathrm{1s}}(f) = 2 S_n(f)$ for $f > 0$. The one-sided convention is used throughout the code and matches the scipy `welch` default for `scaling="density"`. With this convention, the inner product defined in Section 8 carries a factor of 4 rather than 2.

### 5.3 Welch estimator

The PSD is estimated from the data with Welch's method, which divides the segment into overlapping windowed pieces, computes a periodogram for each, and averages them. The code uses:

- Segment length $T_{\mathrm{seg}} = 4$ s, giving a frequency resolution $\Delta f = 1/T_{\mathrm{seg}} = 0.25$ Hz.
- Hann window $w(n) = \tfrac{1}{2}\left[1 - \cos(2\pi n / (M-1))\right]$.
- 50% overlap between segments.

For the 32-second segment with 4-second windows and 2-second hops, there are $K = \lfloor (32 - 4)/2 \rfloor + 1 = 15$ segments. Averaging K periodograms reduces the variance of the estimate by about a factor of $K$, at the cost of frequency resolution. The Hann window reduces spectral leakage from strong low-frequency noise into the 35–350 Hz band, at the cost of a broader main lobe. The 50% overlap recovers most of the variance reduction that would otherwise be lost to the window taper.

The Welch estimate is biased by the window's finite resolution, but the bias is small compared with the variability of the noise across the band, and the procedure is standard practice in gravitational-wave data analysis.

---

## 6. Whitening

### 6.1 Motivation

LIGO's noise is strongly colored. Its amplitude spectral density (ASD), $\sqrt{S_n(f)}$, varies by orders of magnitude between 10 Hz and 1000 Hz. A matched filter must weight frequencies by the inverse of their noise power. Whitening makes the data's noise spectrum flat so that subsequent operations can treat all frequencies equally. It is a special case of the optimal filter derived in Section 8.

### 6.2 Discrete derivation

Consider a discrete white Gaussian sequence $x_k$ with variance $\sigma^2$, sampled at interval $\Delta t$. Its periodogram-based one-sided PSD in the scipy `density` convention is $S = 2\sigma^2 \Delta t$. So a white sequence with variance $\sigma^2$ has PSD $S = 2\sigma^2\Delta t$, which can be inverted to give $\sigma^2 = S/(2\Delta t)$.

To whiten colored data $d_k$, divide its discrete Fourier transform by the ASD in the same units:

$$\tilde{d}_{\mathrm{white}}(f_j) = \frac{\tilde{d}(f_j)}{\sqrt{S_n(f_j)/(2\Delta t)}}$$

Then the inverse transform gives $d_{\mathrm{white}}(t)$. If the input noise has PSD $S_n$, the output noise has PSD $S_n / (S_n/(2\Delta t)) = 2\Delta t$, which is flat. A flat PSD of $2\Delta t$ corresponds to unit variance per sample, as required. This is the code's formula in `02_psd_and_whitening.py`.

### 6.3 Interpolation and edge effects

The Welch PSD is defined on the grid $f_k = k/T_{\mathrm{seg}}$, while the FFT of the full segment is on the grid $f_j = j/T$, with $T = 32$ s. The code linearly interpolates the Welch PSD onto the FFT grid. Because the FFT treats the segment as periodic, the start and end of the segment are joined artificially, which produces ringing near the edges. The validation step excludes 2 seconds at each end. A Tukey taper applied before the FFT would reduce this effect, but the current implementation does not use one for whitening, which is a limitation noted in Section 12.

---

### 6.4 DC Offset

The DC bin ($f = 0$) of the FFT is the sum of the samples, so a constant offset $\mu$ in the data contributes $\mu N$ to that bin and, after whitening, a constant $\mu N / \mathrm{ASD}(0)$ to every whitened sample. The Welch PSD is detrended per segment, so its $f = 0$ value reflects leakage rather than the true DC content, and the ratio can be large. For the L1 file, $\mu \approx -1.05\times 10^{-18}$ and $\mathrm{ASD}(0) \approx 1.35\times 10^{-19}$, giving an offset of about $-7.8\,\sigma$.

The implementation subtracts the segment mean before the FFT and sets the $f = 0$ whitened bin to zero. Subtracting the mean alone is not enough: after removal, the DC bin is a rounding residual, and dividing that by a small $\mathrm{ASD}(0)$ would reintroduce a large term. Zeroing the bin explicitly removes it. The 0 Hz bin contains no signal in the 35–350 Hz band, so this changes nothing the analysis uses. On synthetic data with an offset, the corrected whitened series has mean $\approx 10^{-4}\,\sigma$ and is otherwise identical to the uncorrected result.

## 7. Zero-Phase Filtering

### 7.1 Butterworth bandpass

A Butterworth filter of order $N$ has squared magnitude response

$$|H(f)|^2 = \frac{1}{1 + (f/f_c)^{2N}}$$

for a low-pass filter with cutoff $f_c$. The bandpass used in the code is a cascade of high-pass and low-pass sections with edges at 35 Hz and 350 Hz, designed as $N = 4$ and implemented as second-order sections (SOS). SOS form avoids the numerical instability of high-order transfer-function polynomials.

### 7.2 Zero-phase forward–backward filtering

A causal filter with transfer function $H(f)$ introduces a frequency-dependent phase shift $\arg H(f)$. Phase distortion moves features in time, and a chirp whose frequency changes with time is particularly sensitive to it. The `sosfiltfilt` function runs the filter forward, then runs it again on the time-reversed output and reverses the result. The combined transfer function is $H(f)\,H^*(f) = |H(f)|^2$, which has zero phase.

The consequence is that the effective magnitude response is the square of the single-pass response. The rolloff at each edge is therefore steeper than a single pass of order 4, roughly that of an order-8 filter. The price is that the filter must be applied to the full segment, not in real time, which is acceptable for offline analysis.

### 7.3 Notch filters

A second-order IIR notch filter at frequency $f_0$ with quality factor $Q$ has transfer function

$$H(s) = \frac{s^2 + \omega_0^2}{s^2 + (\omega_0/Q)\,s + \omega_0^2}$$

which has a zero exactly at $f_0$ and a bandwidth of about $f_0/Q$. For $f_0 = 60$ Hz and $Q = 30$, the 3 dB notch width is about 2 Hz. Mains power interference is narrowband and at harmonics of 60 Hz, so the notches target those frequencies and leave the rest of the band essentially unchanged. The notches at 120 Hz and 180 Hz are applied with the same $Q$.

---

## 8. Matched Filtering

### 8.1 Inner product and SNR

The optimal linear detection statistic for a known signal template in stationary Gaussian noise is the matched filter. It is defined through the noise-weighted inner product

$$(a\,|\,b) = 4\,\mathrm{Re}\int_0^\infty \frac{\tilde{a}(f)\,\tilde{b}^*(f)}{S_n(f)}\,df$$

where the factor 4 comes from the one-sided PSD convention (Section 5.2). The inner product of the template with itself defines the template's sensitivity:

$$\sigma_h^2 = (h\,|\,h) = 4\int_0^\infty \frac{|\tilde{h}(f)|^2}{S_n(f)}\,df$$

Given data $d = s + n$, the statistic $(d\,|\,h)$ has expectation $(s\,|\,h)$ and variance $(h\,|\,h)$ in Gaussian noise. The SNR is defined as the expectation divided by the standard deviation:

$$\rho = \frac{(d\,|\,h)}{\sqrt{(h\,|\,h)}}$$

### 8.2 Optimality

Among all linear filters $K$ applied to the data, the one that maximizes the SNR is the one proportional to $h$ weighted by $1/S_n$. This follows from the Cauchy–Schwarz inequality: for signal $s$ and template $h$, the SNR satisfies $\rho^2 = (s|h)^2 / (h|h) \le (s|s)$, with equality when $h \propto s$. For an unknown signal of the same form, the matched filter is optimal.

This result explains the whitening step. Writing the inner product in whitened variables $\hat{x} = \tilde{x}/\sqrt{S_n}$ turns it into an ordinary dot product, and the matched filter becomes a plain correlation between the whitened data and the whitened template.

### 8.3 Complex matched filter

The signal's phase at arrival is unknown, so the real matched filter alone gives an SNR that depends on the phase. The complex matched filter avoids this by defining the analytic output

$$z(t) = 4\int_{f_{\mathrm{low}}}^{f_{\mathrm{high}}} \frac{\tilde{d}(f)\,\tilde{h}^*(f)}{S_n(f)}\,e^{2\pi i f t}\,df$$

The integral over positive frequencies only selects the analytic part of the signal. Its magnitude $|z(t)|$ is independent of the arrival phase. For a noise-free signal $d = A\,h(t - t_0)$, at $t = t_0$ we have $z(t_0) = A\,\sigma_h^2$, so the SNR envelope $|z(t)|/\sigma_h$ peaks at $A\,\sigma_h$ at the coalescence time.

Writing $\rho(t) = |z(t)|/\sigma_h$ gives the SNR time series plotted in the figures. Its peak in time gives the coalescence time, and its peak value gives the detection statistic.

### 8.4 Discrete implementation

Discrete Fourier transforms give samples $D_k$ and $H_k$ of the spectra. The continuous transform relates to the DFT as $\tilde{x}(f_j) \approx \Delta t\,X_j$. Substituting into the integral for $z(t)$ with $df = 1/(N\Delta t)$, and collecting factors,

$$z(t_m) = \frac{4\,\Delta t}{N}\sum_j \frac{D_j H_j^*}{S_n(f_j)}\,e^{2\pi i f_j t_m}$$

The code computes this as `np.fft.ifft(integrand) * (n_samples * df)`, where `integrand` contains $4 D_j H_j^*/S_n$ with $D_j$ and $H_j$ already multiplied by $\Delta t$. The `ifft` divides by $N$, and multiplying by $N\,df = 1/\Delta t$ restores the physical scale. The two forms agree, and the code's convention is correct.

Two details matter in the implementation. First, only positive frequencies in $[f_{\mathrm{low}}, f_{\mathrm{high}}]$ are kept, which makes the output analytic. Second, the template is circularly shifted so that coalescence sits at index zero. The output index then maps directly to the time of coalescence. Circular wrap-around affects samples near the segment edges, which is why the search window is restricted to $\pm 1$ s around the event.

### 8.5 Template normalization

The SNR is normalized by $\sigma_h$, so the absolute amplitude of the template does not affect $\rho$. The script 04 template is normalized to unit L2 norm for visualization, but the matched filter in scripts 05 and 06 uses an unnormalized template and divides by $\sigma_h$ instead. Both give the same SNR for the same waveform shape.

---

## 9. Constant-Q Time-Frequency Analysis

### 9.1 The uncertainty problem

A Fourier transform of a short segment gives frequency content but no time localization. A short-time Fourier transform (STFT) gives time localization, but a fixed window length gives a fixed frequency resolution. The Heisenberg–Gabor inequality limits the product of time and frequency spreads:

$$\sigma_t\,\sigma_f \ge \frac{1}{4\pi}$$

with equality for Gaussian windows. A chirp needs fine time resolution at high frequencies, where it changes quickly and the signal is short, and fine frequency resolution at low frequencies, where the signal is long and its frequency changes slowly. A constant-length window cannot do both.

### 9.2 Constant-Q wavelets

A constant-Q transform uses filters whose bandwidth is proportional to their center frequency, $\Delta f / f = 1/Q$. Then the time resolution is also proportional to $1/f$, so the filters have the same number of cycles across the band. The code implements this in the frequency domain with Gaussian windows:

$$W_k(f) = \exp\!\left[-\frac{1}{2}\left(\frac{f - f_k}{\sigma_k}\right)^2\right], \qquad \sigma_k = \frac{f_k}{Q}, \quad f_k = f_{\min}\left(\frac{f_{\max}}{f_{\min}}\right)^{k/(K-1)}$$

The centers $f_k$ are log-spaced, which places the same number of bins per octave. The code uses 120 bins from 24 Hz to 400 Hz, which is about 4 bins per octave.

The Gaussian in frequency has a Gaussian time envelope with standard deviation

$$\sigma_t = \frac{1}{2\pi\sigma_k} = \frac{Q}{2\pi f_k}$$

With $Q = 8$, the time resolution is about 12.7 ms at 100 Hz and about 53 ms at 24 Hz. Note that $\sigma_k = f_k/Q$ is a standard deviation. The full width at half maximum of the frequency window is $2\sqrt{2\ln 2}\,\sigma_k \approx 2.35\,f_k/Q$, which is about 0.29 $f_k$ for $Q = 8$. The quoted "Q = 8" refers to the ratio $f_k/\sigma_k$ and not to the FWHM bandwidth.

### 9.3 Analytic projection

Each window is applied to the FFT of the whitened data, with negative frequencies set to zero:

$$w_k(t) = \mathcal{F}^{-1}\!\left\{\tilde{d}_{\mathrm{white}}(f)\,W_k(f)\right\}$$

Setting negative frequencies to zero makes $w_k(t)$ a complex analytic signal, so its magnitude $|w_k(t)|$ is a smooth envelope and does not oscillate at the carrier frequency. The energy is $|w_k(t)|^2$.

### 9.4 Normalization

The window is normalized so that white noise of unit variance has $\mathbb{E}|w_k(t)|^2 = 1$. For unit-variance white noise, the DFT coefficients have variance $N$. Then

$$\mathbb{E}|w_k|^2 = \frac{1}{N^2}\sum_j |W_j|^2 \cdot N = \frac{1}{N}\sum_j |W_j|^2$$

The code divides each window by $\sqrt{\sum_j W_j^2/N}$, which sets this expectation to 1.

The code then divides each row by its median. For white noise, $|w_k|^2$ is exponentially distributed with mean 1, because the real and imaginary parts are independent Gaussians. The median of an exponential distribution with mean 1 is $\ln 2 \approx 0.693$. So the background median after the normalization is 1.0, and the background mean is about $1/\ln 2 \approx 1.44$. The colorbar in the dashboard therefore shows background at about 1 and signal above it.

### 9.5 What the spectrogram shows

For a chirp with instantaneous frequency $f(t)$, the Q-transform concentrates energy along the curve $f = f(t)$ with width set by $\sigma_t$ and $\sigma_k$ at each frequency. The curve sweeps upward and steepens toward merger, as predicted by the formula in Section 3.3. The energy is largest where the signal is most coherent with the window, which is why the track is visible even though individual samples of the strain are dominated by noise.

---

## 10. Coincidence and Timing

### 10.1 Coincidence test

A genuine gravitational-wave signal should appear in both detectors with (a) a consistent waveform, (b) a delay within the light-travel limit, and (c) comparable arrival times. The code checks (b) directly by reporting the delay between the H1 and L1 SNR peaks, and it checks (a) visually with the overlay in panel C of the dashboard.

### 10.2 Timing estimate

The arrival time in each detector is the time of the peak of its SNR envelope within the $\pm 1$ s search window. Each peak is found on the discrete grid with spacing $\Delta t = 0.24$ ms, so the timing resolution is limited by the grid and by the SNR peak width. The peak width is set by the template's bandwidth. A band-limited signal of bandwidth $B$ has a correlation peak of width of order $1/B$. For this pipeline's band, $B \approx 300$ Hz, the bandwidth-limited peak is expected to be a few milliseconds wide, but the envelope peaks observed in the figures are wider, roughly 15–20 ms at FWHM, so the simple estimate understates the width. The delay is therefore read from a single grid maximum with no uncertainty estimate, and the envelope peaks in the figures are roughly 15–20 ms wide (FWHM), so the delay should be treated as uncertain by a few milliseconds. The measured +7.32 ms should be read with this uncertainty in mind. A proper analysis would fit a parabola to the peak or use a sub-sample interpolation.

### 10.3 Network SNR

If each detector's noise is independent, the squared SNRs add:

$$\rho_{\mathrm{net}} = \sqrt{\rho_{\mathrm{H1}}^2 + \rho_{\mathrm{L1}}^2}$$

This is the quadrature sum used in the code. It is the optimal combination for a signal observed with the same waveform in each detector and with independent noise.

---

## 11. Statistical Interpretation of the SNR

### 11.1 Distribution of the SNR envelope in Gaussian noise

When the data contains only noise, $(d|h)/\sigma_h$ is a Gaussian with zero mean and unit variance. The complex output $z(t)$ has real and imaginary parts that are each Gaussian with variance $\sigma_h^2/2$ in the normalization above. Its magnitude $\rho(t) = |z|/\sigma_h$ therefore follows a Rayleigh distribution with unit scale, $p(\rho) = \rho\,e^{-\rho^2/2}$. The probability of exceeding a threshold $\rho_{\mathrm{th}}$ at a single sample is

$$P(\rho > \rho_{\mathrm{th}}) = e^{-\rho_{\mathrm{th}}^2/2}$$

For $\rho_{\mathrm{th}} = 8$, this is $e^{-32} \approx 10^{-14}$ per sample. The envelope rarely reaches 8 in Gaussian noise.

### 11.2 Why the threshold is 8 in practice

The Gaussian calculation says that a peak of 8 should essentially never occur by chance. Real detectors do produce such peaks, because the noise contains glitches with heavier-than-Gaussian tails. The SNR threshold of about 8 used by LIGO searches is therefore set empirically, by measuring the rate of noise triggers above each threshold and choosing one that keeps the false alarm rate acceptably low. The value 8.0 used in this pipeline is the same conventional number. It is a display threshold, not a calibrated false alarm rate.

### 11.3 Signal SNR

The expected SNR of a real signal is $\rho = A\sigma_h$, so it depends on the signal amplitude and on the template's sensitivity. For GW150914, the template SNR here (13.1 in H1 and 8.4 in L1 from the README) is lower than the matched-filter SNR the collaboration reported with more sophisticated waveform models and more data. The difference comes from the waveform model's accuracy, not from a flaw in the matched-filter formalism. A template that matches the signal better gives a higher SNR, because the inner product $(s|h)$ grows as the template approaches the signal.

### 11.4 Independent samples and trials

The SNR time series is sampled at 4096 Hz, but its bandwidth is only about 300 Hz, so neighboring samples are correlated. The number of effectively independent samples is roughly twice the bandwidth times the duration. Searching many such samples for a peak is a trials factor: the probability of a noise peak above threshold anywhere in the search window is larger than at a single sample. In a real search, this is quantified by background estimation rather than by the Gaussian formula.

---

## 12. Where the Implementation Simplifies the Theory

This section lists the places where the code departs from the idealized physics above. None of these prevents the pipeline from recovering the signal, but each one affects how the numbers should be interpreted.

1. **Newtonian template.** Section 3 uses leading-order quadrupole dynamics. Post-Newtonian corrections, spin, and the merger–ringdown phase are omitted. The template is accurate only in the early inspiral, and the SNRs it gives are lower than those of full waveform models.

2. **Three template implementations.** Scripts 04, 05, and 06 each construct their own template with slightly different ISCO cutoffs and windows. Script 04 ends at $f_{\mathrm{ISCO}}$, while scripts 05 and 06 end at $\min(1.8 f_{\mathrm{ISCO}}, 250\,\mathrm{Hz})$. The template used for the SNR is the one in 05 and 06. A single shared template function would remove this inconsistency.

3. **Fixed coincidence shift.** Scripts 03 and 06 shift L1 by a hardcoded +6.9 ms. The measured delay in script 05 is +7.32 ms, and the physical delay depends on the source sky position. The plotted alignment should use the measured value.

4. **Edge effects in whitening.** The whitening FFT treats the 32-second segment as periodic and does not taper the data, so edge samples are contaminated. The 2-second trim in the validation step handles this for the diagnostic, but the matched filter uses the full segment with the circular buffer and relies on the $\pm 1$ s window to avoid the edges.

5. **PSD from the analysis segment.** The PSD is estimated from the same 32-second segment that is then matched-filtered. A proper analysis estimates the PSD from data around the event and excludes the event itself. Including the signal in the PSD estimate slightly biases the noise level and therefore the SNR.

6. **Single template, no bank.** The pipeline tests one waveform. A real search covers a template bank over masses and spins, and it maximizes over the bank, which changes the statistics.

7. **No signal consistency tests.** Chi-squared tests, null-stream tests, and background ranking are absent. These are needed to reject non-Gaussian noise that happens to resemble a chirp.

8. **Threshold is not a false-alarm rate.** As Section 11 explains, 8.0 is a conventional display value.

9. **Q-transform bandwidth convention.** The Q of 8 refers to $f/\sigma$, not to the FWHM. Comparisons with other papers should account for this factor of about 2.35.

10. **Timing precision.** The arrival delay is read off the grid maximum with no sub-sample interpolation. Its uncertainty is not estimated. Given the observed peak widths, the quoted delay should be treated as uncertain by a few milliseconds.

11. **DC offset in the L1 file.** The L1 strain has a mean about five times its standard deviation, which the original whitening turned into a constant offset of about −8σ. Section 6.4 describes the fix. The source of the offset is not established.

---

## 13. References

- Abbott, B. P. et al. (LIGO Scientific and Virgo Collaborations). "Observation of Gravitational Waves from a Binary Black Hole Merger." _Physical Review Letters_ 116, 061102 (2016).
- Abbott, B. P. et al. "GW150914: The Advanced LIGO Detectors in the Era of First Discoveries." _Physical Review Letters_ 116, 131103 (2016).
- Abbott, B. P. et al. "Properties of the Binary Black Hole Merger GW150914." _Physical Review Letters_ 116, 241102 (2016).
- Abbott, B. P. et al. "GWTC-1: A Gravitational-Wave Transient Catalog of Compact Binary Mergers Observed by LIGO and Virgo during the First and Second Observing Runs." _Physical Review X_ 9, 031040 (2019).
- Maggiore, M. _Gravitational Waves, Volume 1: Theory and Experiments._ Oxford University Press (2007). Standard reference for the quadrupole formula, the chirp equations, and the detector response.
- Sathyaprakash, B. S. and Schutz, B. F. "Physics, Astrophysics and Cosmology with Gravitational Waves." _Living Reviews in Relativity_ 12, 2 (2009).
- Allen, B. et al. "FINDCHIRP: An Algorithm for Detection of Gravitational Waves from Inspiraling Compact Binaries." _Physical Review D_ 85, 122006 (2012). Describes the matched filter and the SNR normalization used in searches.
- Chatterji, S. et al. "Multiresolution Techniques for the Detection of Gravitational-Wave Bursts." _Classical and Quantum Gravity_ 21, S1809 (2004). Source of the constant-Q transform approach.
- Welch, P. D. "The Use of Fast Fourier Transform for the Estimation of Power Spectra." _IEEE Transactions on Audio and Electroacoustics_ 15(2), 70–73 (1967).
- Gravitational Wave Open Science Center: https://gwosc.org/
