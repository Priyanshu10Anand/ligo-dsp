"""
Step 6: Constant-Q Time-Frequency Spectrogram & Final Validation Dashboard
- Implements a frequency-domain Constant-Q wavelet bank (logarithmic frequency tiling)
- Resolves the non-stationary upward-sweeping GW250114 chirp track in H1 and L1
- Generates a publication-grade 4-panel DSP validation dashboard
"""

from pathlib import Path
import h5py
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter, iirnotch, sosfiltfilt, tf2sos, welch
from scipy.signal.windows import tukey

# Physical constants & event metadata
G = 6.67430e-11
C = 2.99792458e8
M_SUN = 1.98847e30

GPS_MERGER = 1420878141.2
M1_DET = 36.6
M2_DET = 35.1


def resolve_paths():
    # Resolve data/ and figures/ directories relative to project root.
    current_file = Path(__file__).resolve()
    project_root = (
        current_file.parent.parent
        if current_file.parent.name in ("scripts", "src")
        else current_file.parent
    )
    data_dir = project_root / "data"
    figures_dir = project_root / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)
    return data_dir, figures_dir


def load_strain(filepath):
    # Read cached HDF5 strain time series and sampling interval.
    with h5py.File(filepath, "r") as f:
        strain = f["strain/Strain"][:]
        gps_start = f["strain/Strain"].attrs["Xstart"]
        dt = f["strain/Strain"].attrs["Xspacing"]
    time = gps_start + np.arange(len(strain)) * dt
    return time, strain, dt


def whiten_and_condition(strain, dt, f_low=35.0, f_high=350.0, seg_duration=4.0):
    # Steps 2 & 3: Whiten via Welch PSD, then apply zero-phase bandpass and notch filters.
    fs = 1.0 / dt
    nperseg = int(seg_duration * fs)
    freqs_psd, psd = welch(
        strain,
        fs=fs,
        window="hann",
        nperseg=nperseg,
        noverlap=nperseg // 2,
        scaling="density",
    )

    # Remove DC offset and taper edges before FFT to suppress spectral leakage
    n_samples = len(strain)
    freqs_fft = np.fft.rfftfreq(n_samples, d=dt)
    strain = strain - np.mean(strain)
    window = tukey(n_samples, alpha=0.1)
    strain_fft = np.fft.rfft(strain * window)
    psd_interp = np.interp(freqs_fft, freqs_psd, psd)

    asd = np.sqrt(psd_interp / (2.0 * dt))
    white_fft = strain_fft / asd
    white_fft[0] = 0.0  # DC bin carries no signal; its ASD is leakage-dominated
    white_strain = np.fft.irfft(white_fft, n=n_samples)

    # Zero-phase Butterworth bandpass + 60 Hz harmonics notch filtering
    sos_bp = butter(N=4, Wn=[f_low, f_high], btype="bandpass", fs=fs, output="sos")
    cond = sosfiltfilt(sos_bp, white_strain)

    for f0 in (60.0, 120.0, 180.0):
        b, a = iirnotch(w0=f0, Q=30.0, fs=fs)
        cond = sosfiltfilt(tf2sos(b, a), cond)

    # Normalize using the trimmed interior (exclude 2 s at each edge)
    trim = int(2.0 * fs)
    cond_norm = cond / np.std(cond[trim:-trim])
    return white_strain, cond_norm, freqs_psd, psd


def compute_matched_filter_snr(strain, dt, freqs_psd, psd, f_low=35.0, f_high=350.0):
    # Steps 4 & 5: Synthesize quadrupole template and compute complex Wiener SNR.
    n_samples = len(strain)
    df = 1.0 / (n_samples * dt)
    t_grid = np.arange(n_samples) * dt

    # Analytical chirp synthesis
    m_chirp = ((M1_DET * M2_DET) ** 0.6) / ((M1_DET + M2_DET) ** 0.2)
    t_chirp = (G * m_chirp * M_SUN) / (C ** 3)
    f_isco = (C ** 3) / ((6.0 ** 1.5) * np.pi * G * (M1_DET + M2_DET) * M_SUN)
    f_end = min(f_isco * 1.8, 250.0)

    tau_start = (5.0 / 256.0) * ((np.pi * 30.0) ** (-8.0 / 3.0)) * (t_chirp ** (-5.0 / 3.0))
    tau_end = (5.0 / 256.0) * ((np.pi * f_end) ** (-8.0 / 3.0)) * (t_chirp ** (-5.0 / 3.0))

    tau = tau_start - t_grid
    active = (tau <= tau_start) & (tau >= tau_end)

    template = np.zeros_like(t_grid)
    tau_act = tau[active]
    f_inst = (1.0 / np.pi) * ((5.0 / (256.0 * tau_act)) ** 0.375) * (t_chirp ** (-0.625))
    phi = -2.0 * ((tau_act / (5.0 * t_chirp)) ** 0.625)
    phi -= phi[-1]

    amp = (f_inst / 30.0) ** (2.0 / 3.0)
    template[active] = amp * tukey(len(amp), alpha=0.15) * np.cos(phi)
    template = np.roll(template, -int(round(tau_start / dt)))

    # Complex Wiener matched filter in physical continuous Fourier units
    full_freqs = np.fft.fftfreq(n_samples, d=dt)
    strain_tapered = (strain - np.mean(strain)) * tukey(n_samples, alpha=0.1)
    data_fft = np.fft.fft(strain_tapered) * dt
    tmpl_fft = np.fft.fft(template) * dt
    full_psd = np.interp(np.abs(full_freqs), freqs_psd, psd)

    pos_band = (full_freqs >= f_low) & (full_freqs <= f_high)
    sigma_h = np.sqrt(4.0 * np.sum((np.abs(tmpl_fft[pos_band]) ** 2) / full_psd[pos_band]) * df)

    integrand = np.zeros(n_samples, dtype=np.complex128)
    integrand[pos_band] = 4.0 * (data_fft[pos_band] * np.conj(tmpl_fft[pos_band])) / full_psd[pos_band]

    # np.fft.ifft divides by N; multiplying by (N * df) = 1/dt completes the integral
    z_analytic = np.fft.ifft(integrand) * (n_samples * df)

    return np.abs(z_analytic) / sigma_h


def compute_q_transform(white_strain, dt, f_min=24.0, f_max=400.0, n_bins=120, q=8.0):
    """
    Compute normalized Constant-Q time-frequency spectrogram via frequency-domain wavelets.

    Uses log-spaced center frequencies f_k and Gaussian frequency-domain envelopes
    with bandwidth sigma_f = f_k / Q, yielding constant relative resolution across octaves.
    """
    n_samples = len(white_strain)
    freqs = np.fft.fftfreq(n_samples, d=dt)
    data_fft = np.fft.fft(white_strain)

    f_grid = np.geomspace(f_min, f_max, n_bins)
    q_energy = np.zeros((n_bins, n_samples), dtype=np.float64)

    for idx, f0 in enumerate(f_grid):
        # Gaussian wavelet envelope in frequency domain centered at +f0
        sigma_f = f0 / q
        window = np.exp(-0.5 * ((freqs - f0) / sigma_f) ** 2)
        window[freqs <= 0] = 0.0

        # Normalize window L2 energy so background white noise has unit mean power
        norm = np.sqrt(np.sum(window ** 2) / n_samples)
        if norm > 0:
            window /= norm

        # Analytic complex wavelet projection via IFFT
        w_time = np.fft.ifft(data_fft * window)
        q_energy[idx, :] = np.abs(w_time) ** 2

    # Normalize each frequency row by its median background energy (median -> 1.0)
    row_medians = np.median(q_energy, axis=1, keepdims=True)
    normalized_energy = q_energy / np.maximum(row_medians, 1e-12)
    return f_grid, normalized_energy


def main():
    data_dir, figures_dir = resolve_paths()

    # 1. Load cached H1 and L1 strain telemetry
    print("[+] Loading H1 & L1 telemetry and running full DSP pipeline...")
    time_h1, strain_h1, dt = load_strain(data_dir / "H1_strain.hdf5")
    time_l1, strain_l1, _ = load_strain(data_dir / "L1_strain.hdf5")

    # 2. Whiten, condition, and compute Wiener matched-filter SNR
    white_h1, cond_h1, freqs_h1, psd_h1 = whiten_and_condition(strain_h1, dt)
    white_l1, cond_l1, freqs_l1, psd_l1 = whiten_and_condition(strain_l1, dt)

    snr_h1 = compute_matched_filter_snr(strain_h1, dt, freqs_h1, psd_h1)
    snr_l1 = compute_matched_filter_snr(strain_l1, dt, freqs_l1, psd_l1)

    # 3. Compute Constant-Q time-frequency energy maps
    print("[+] Computing Constant-Q time-frequency spectrograms (Q = 8.0)...")
    f_grid, q_h1 = compute_q_transform(white_h1, dt, f_min=24.0, f_max=400.0, n_bins=120, q=8.0)
    _, q_l1 = compute_q_transform(white_l1, dt, f_min=24.0, f_max=400.0, n_bins=120, q=8.0)

    # 4. Extract detection metrics around merger window
    t_rel = time_h1 - GPS_MERGER
    search_mask = (t_rel >= -1.0) & (t_rel <= 1.0)
    idx_h1 = np.where(search_mask)[0][np.argmax(snr_h1[search_mask])]
    idx_l1 = np.where(search_mask)[0][np.argmax(snr_l1[search_mask])]

    peak_h1 = snr_h1[idx_h1]
    peak_l1 = snr_l1[idx_l1]
    net_snr = np.sqrt(peak_h1 ** 2 + peak_l1 ** 2)
    delay_ms = (time_h1[idx_h1] - time_l1[idx_l1]) * 1000.0

    # 5. Build 4-panel publication validation dashboard
    fig = plt.figure(figsize=(13, 10), constrained_layout=True)
    gs = fig.add_gridspec(3, 2)

    ax1 = fig.add_subplot(gs[0, 0])   # Top-left: H1 Q-Transform Spectrogram
    ax2 = fig.add_subplot(gs[0, 1])   # Top-right: L1 Q-Transform Spectrogram
    ax3 = fig.add_subplot(gs[1, :])   # Middle: Coincidence Time-Domain Strain Overlay
    ax4 = fig.add_subplot(gs[2, :])   # Bottom: Wiener Matched Filter SNR

    zoom_q = (t_rel >= -0.25) & (t_rel <= 0.15)
    t_q = t_rel[zoom_q]

    # Panel A: Hanford (H1) Q-Transform Chirp Track
    pcm1 = ax1.pcolormesh(
        t_q, f_grid, q_h1[:, zoom_q],
        shading="gouraud", cmap="viridis", vmin=0, vmax=80
    )
    ax1.set_yscale("log")
    ax1.set_yticks([32, 64, 128, 256])
    ax1.get_yaxis().set_major_formatter(plt.ScalarFormatter())
    ax1.get_yaxis().set_minor_formatter(plt.NullFormatter())
    ax1.set_ylabel("Frequency [Hz]")
    ax1.set_xlabel("Time from Merger [s]")
    ax1.set_title("A. LIGO Hanford (H1): Q-Transform Chirp Track")
    fig.colorbar(pcm1, ax=ax1, label="Normalized Energy")

    # Panel B: Livingston (L1) Q-Transform Chirp Track
    pcm2 = ax2.pcolormesh(
        t_q, f_grid, q_l1[:, zoom_q],
        shading="gouraud", cmap="viridis", vmin=0, vmax=80
    )
    ax2.set_yscale("log")
    ax2.set_yticks([32, 64, 128, 256])
    ax2.get_yaxis().set_major_formatter(plt.ScalarFormatter())
    ax2.get_yaxis().set_minor_formatter(plt.NullFormatter())
    ax2.set_ylabel("Frequency [Hz]")
    ax2.set_xlabel("Time from Merger [s]")
    ax2.set_title("B. LIGO Livingston (L1): Q-Transform Chirp Track")
    fig.colorbar(pcm2, ax=ax2, label="Normalized Energy")

    # Panel C: Conditioned Coincidence Waveform (L1 shifted by measured delay & inverted)
    zoom_w = (t_rel >= -0.15) & (t_rel <= 0.10)
    ax3.plot(t_rel[zoom_w], cond_h1[zoom_w], color="firebrick", lw=1.5, label="H1 Conditioned Strain")
    ax3.plot(
        t_rel[zoom_w] + (delay_ms / 1000.0), -cond_l1[zoom_w],
        color="royalblue", linestyle="--", lw=1.5,
        label=f"L1 Inverted & Shifted ({delay_ms:+.2f} ms)"
    )
    ax3.set_xlim(-0.15, 0.10)
    ax3.set_ylabel(r"Whitened Strain [$\sigma$]")
    ax3.set_xlabel("Time from Merger [s]")
    ax3.set_title("C. Time-Domain Multi-Detector Coincidence Alignment (35–350 Hz)")
    ax3.grid(True, linestyle=":", alpha=0.6)
    ax3.legend(loc="upper left")

    # Panel D: Wiener Matched Filter SNR Time Series
    zoom_snr = (t_rel >= -2.0) & (t_rel <= 2.0)
    ax4.plot(t_rel[zoom_snr], snr_h1[zoom_snr], color="firebrick", lw=1.2, label=f"H1 SNR (Peak = {peak_h1:.1f})")
    ax4.plot(t_rel[zoom_snr], snr_l1[zoom_snr], color="royalblue", lw=1.2, alpha=0.85, label=f"L1 SNR (Peak = {peak_l1:.1f})")
    ax4.axhline(8.0, color="black", linestyle="--", lw=0.9, alpha=0.7, label="Detection Threshold (8.0)")
    ax4.set_xlim(-2.0, 2.0)
    ax4.set_ylabel("Matched Filter SNR")
    ax4.set_xlabel("Time from Merger [s]")
    ax4.set_title(
        rf"D. GW250114 Wiener Matched Filter Detection (Network SNR = {net_snr:.1f}, $\Delta t = {delay_ms:+.2f}\,\mathrm{{ms}}$)"
    )
    ax4.grid(True, linestyle=":", alpha=0.6)
    ax4.legend(loc="upper right")

    out_file = figures_dir / "gw250114_dsp_dashboard.png"
    print(f"\n[+] Saving final validation dashboard to {out_file}...")
    plt.savefig(out_file, dpi=300, bbox_inches="tight")
    print("[+] Saved successfully!")

    plt.show()


if __name__ == "__main__":
    main()