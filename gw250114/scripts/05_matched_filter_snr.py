"""
Step 5: Optimal Wiener Matched Filtering & Multi-Detector SNR Detection
- Computes noise-weighted cross-correlation in the frequency domain
- Uses complex analytic template projection to maximize SNR across arbitrary coalescence phase
- Extracts peak SNR, merger timestamps, and inter-detector arrival delay (H1 vs. L1)
"""

from pathlib import Path
import h5py
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import welch
from scipy.signal.windows import tukey

# Physical constants (SI units)
G = 6.67430e-11
C = 2.99792458e8
M_SUN = 1.98847e30

# Event parameters (GW250114)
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
    # Read cached HDF5 strain time series and sampling parameters.
    with h5py.File(filepath, "r") as f:
        strain = f["strain/Strain"][:]
        gps_start = f["strain/Strain"].attrs["Xstart"]
        dt = f["strain/Strain"].attrs["Xspacing"]
    time = gps_start + np.arange(len(strain)) * dt
    return time, strain, dt


def generate_inspiral_template(m1_solar, m2_solar, n_samples, dt, f_low=30.0):
    # Step 4 helper: Synthesize time-domain Newtonian quadrupole chirp template.
    t_grid = np.arange(n_samples) * dt

    m_chirp_solar = ((m1_solar * m2_solar) ** (3.0 / 5.0)) / ((m1_solar + m2_solar) ** (1.0 / 5.0))
    t_chirp = (G * m_chirp_solar * M_SUN) / (C ** 3)
    m_total_kg = (m1_solar + m2_solar) * M_SUN
    f_isco = (C ** 3) / ((6.0 ** 1.5) * np.pi * G * m_total_kg)

    # Extend slightly past Newtonian ISCO (~1.8x f_ISCO) to capture late-inspiral/plunge power
    f_end = min(f_isco * 1.8, 250.0)

    tau_start = (5.0 / 256.0) * ((np.pi * f_low) ** (-8.0 / 3.0)) * (t_chirp ** (-5.0 / 3.0))
    tau_end = (5.0 / 256.0) * ((np.pi * f_end) ** (-8.0 / 3.0)) * (t_chirp ** (-5.0 / 3.0))

    # Align coalescence at t = 0 in circular buffer so FFT lag directly maps to merger time
    t_merger = tau_start
    tau = t_merger - t_grid
    active = (tau <= tau_start) & (tau >= tau_end)

    h_template = np.zeros_like(t_grid)
    tau_act = tau[active]
    f_inst = (1.0 / np.pi) * ((5.0 / (256.0 * tau_act)) ** (3.0 / 8.0)) * (t_chirp ** (-5.0 / 8.0))
    phi = -2.0 * ((tau_act / (5.0 * t_chirp)) ** (5.0 / 8.0))
    phi -= phi[-1]

    amp = (f_inst / f_low) ** (2.0 / 3.0)
    window = tukey(len(amp), alpha=0.15)
    h_template[active] = amp * window * np.cos(phi)

    # Shift template so coalescence point sits at index 0 (zero-lag reference)
    merger_idx = int(round(t_merger / dt))
    h_template = np.roll(h_template, -merger_idx)
    return h_template


def compute_matched_filter_snr(strain, template, dt, f_low=35.0, f_high=350.0, seg_duration=4.0):
    """
    Execute complex Wiener matched filter in the frequency domain.

    Returns:
        snr_abs: Magnitude of complex SNR time series |z(t)| / sigma_h
        snr_real: Real quadrature matched-filter SNR Re(z(t)) / sigma_h
    """
    fs = 1.0 / dt
    n_samples = len(strain)
    df = 1.0 / (n_samples * dt)

    # 1. Estimate detector PSD Sn(f) via Welch's method
    nperseg = int(seg_duration * fs)
    freqs_psd, psd = welch(
        strain,
        fs=fs,
        window="hann",
        nperseg=nperseg,
        noverlap=nperseg // 2,
        scaling="density",
    )

    # 2. Remove DC offset, taper edges, and compute FFTs in continuous Fourier units (* dt)
    full_freqs = np.fft.fftfreq(n_samples, d=dt)
    strain_tapered = (strain - np.mean(strain)) * tukey(n_samples, alpha=0.1)
    data_fft = np.fft.fft(strain_tapered) * dt
    tmpl_fft = np.fft.fft(template) * dt
    full_psd = np.interp(np.abs(full_freqs), freqs_psd, psd)

    # 3. Apply passband mask [f_low, f_high] on positive frequencies
    pos_band = (full_freqs >= f_low) & (full_freqs <= f_high)

    # 4. Compute template sensitivity normalization sigma_h
    sigma_h = np.sqrt(4.0 * np.sum((np.abs(tmpl_fft[pos_band]) ** 2) / full_psd[pos_band]) * df)

    # 5. Noise-weighted cross-correlation spectrum
    integrand = np.zeros(n_samples, dtype=np.complex128)
    integrand[pos_band] = 4.0 * (data_fft[pos_band] * np.conj(tmpl_fft[pos_band])) / full_psd[pos_band]

    # 6. Inverse FFT to obtain complex analytic SNR time series
    # np.fft.ifft divides by N; multiplying by (N * df) = 1/dt completes the integral
    z_analytic = np.fft.ifft(integrand) * (n_samples * df)

    snr_complex = z_analytic / sigma_h
    return np.abs(snr_complex), np.real(snr_complex)


def main():
    data_dir, figures_dir = resolve_paths()

    # 1. Load cached H1 and L1 telemetry
    time_h1, strain_h1, dt = load_strain(data_dir / "H1_strain.hdf5")
    time_l1, strain_l1, _ = load_strain(data_dir / "L1_strain.hdf5")

    # 2. Generate zero-lag chirp template
    print("[+] Synthesizing matched-filter chirp template...")
    template = generate_inspiral_template(M1_DET, M2_DET, len(strain_h1), dt, f_low=30.0)

    # 3. Execute Wiener matched filtering on both detectors
    print("[+] Running frequency-domain Wiener matched filter on H1 and L1...")
    snr_h1_abs, snr_h1_real = compute_matched_filter_snr(strain_h1, template, dt)
    snr_l1_abs, snr_l1_real = compute_matched_filter_snr(strain_l1, template, dt)

    # 4. Locate peak detections within +/- 1.0 s of event trigger (ignoring edge wrap-around)
    t_rel = time_h1 - GPS_MERGER
    search_window = (t_rel >= -1.0) & (t_rel <= 1.0)

    idx_h1 = np.where(search_window)[0][np.argmax(snr_h1_abs[search_window])]
    idx_l1 = np.where(search_window)[0][np.argmax(snr_l1_abs[search_window])]

    peak_snr_h1 = snr_h1_abs[idx_h1]
    peak_snr_l1 = snr_l1_abs[idx_l1]
    network_snr = np.sqrt(peak_snr_h1 ** 2 + peak_snr_l1 ** 2)

    t_det_h1 = time_h1[idx_h1]
    t_det_l1 = time_l1[idx_l1]
    delay_ms = (t_det_h1 - t_det_l1) * 1000.0

    print("\n" + "=" * 54)
    print("        WIENER MATCHED FILTER DETECTION REPORT")
    print("=" * 54)
    print(f"H1 Peak SNR (Hanford):     {peak_snr_h1:.2f} sigma  (GPS: {t_det_h1:.4f})")
    print(f"L1 Peak SNR (Livingston):  {peak_snr_l1:.2f} sigma  (GPS: {t_det_l1:.4f})")
    print(f"Combined Network SNR:      {network_snr:.2f} sigma")
    print("-" * 54)
    print(f"Measured Arrival Delay:    {delay_ms:+.2f} ms (H1 - L1)")
    print("Light-Travel Limit:        +/- 10.01 ms (3,002 km baseline)")
    print("=" * 54)

    # 5. Diagnostic Visualization: Full 28s Background vs. Zoomed Coincidence Spike
    fig, axes = plt.subplots(2, 1, figsize=(12, 7), constrained_layout=True)

    # Panel A: Wide view showing background Gaussian noise fluctuations vs. event peak
    wide_mask = (t_rel >= -14.0) & (t_rel <= 14.0)
    axes[0].plot(t_rel[wide_mask], snr_h1_abs[wide_mask], color="firebrick", lw=0.8, alpha=0.85, label=f"H1 SNR (Peak = {peak_snr_h1:.1f})")
    axes[0].plot(t_rel[wide_mask], snr_l1_abs[wide_mask], color="royalblue", lw=0.8, alpha=0.85, label=f"L1 SNR (Peak = {peak_snr_l1:.1f})")
    axes[0].axhline(8.0, color="black", linestyle="--", lw=0.9, alpha=0.7, label="Standard Detection Threshold (8.0)")
    axes[0].set_xlim(-14, 14)
    axes[0].set_ylabel("Matched Filter SNR")
    axes[0].set_title("A. Wiener Matched Filter SNR Time Series (28-Second Window)")
    axes[0].grid(True, linestyle=":", alpha=0.6)
    axes[0].legend(loc="upper right")

    # Panel B: High-resolution zoom (+/- 0.05 s) resolving the inter-site delay
    zoom_mask = (t_rel >= -0.05) & (t_rel <= 0.05)
    axes[1].plot(t_rel[zoom_mask] * 1000.0, snr_h1_abs[zoom_mask], color="firebrick", lw=1.6, label="H1 |SNR| Envelope")
    axes[1].plot(t_rel[zoom_mask] * 1000.0, snr_l1_abs[zoom_mask], color="royalblue", lw=1.6, label="L1 |SNR| Envelope")
    axes[1].axvline((t_det_h1 - GPS_MERGER) * 1000.0, color="firebrick", linestyle=":", lw=1.1)
    axes[1].axvline((t_det_l1 - GPS_MERGER) * 1000.0, color="royalblue", linestyle=":", lw=1.1)
    axes[1].set_xlim(-50, 50)
    axes[1].set_xlabel("Time Relative to Trigger [ms]")
    axes[1].set_ylabel("Matched Filter SNR")
    axes[1].set_title(rf"B. Coincidence Timing Resolution ($\Delta t_{{H1 - L1}} = {delay_ms:+.2f}\,\mathrm{{ms}}$)")
    axes[1].grid(True, linestyle=":", alpha=0.6)
    axes[1].legend(loc="upper right")

    out_file = figures_dir / "05_matched_filter_snr.png"
    print(f"\n[+] Saving plot to {out_file}...")
    plt.savefig(out_file, dpi=300, bbox_inches="tight")
    print(f"[+] Saved {out_file} successfully!")

    plt.show()


if __name__ == "__main__":
    main()