"""
Step 2: Colored Noise Modeling (Welch PSD) & Frequency-Domain Whitening
- Estimates the One-Sided Power Spectral Density Sn(f) using Welch's method
- Normalizes the FFT spectrum by the Amplitude Spectral Density sqrt(Sn(f))
- Converts colored instrumental noise into unit-variance white Gaussian noise
"""

from pathlib import Path
import h5py
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import welch
from scipy.signal.windows import tukey

GPS_MERGER = 1420878141.2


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


def compute_psd_and_whiten(strain, dt, seg_duration=4.0):
    """
    Estimate PSD via Welch's method and whiten strain in the frequency domain.

    Parameters:
        strain: 1D array of raw gravitational wave strain
        dt: Sampling interval in seconds
        seg_duration: Window length in seconds for Welch averaging (4s -> 0.25 Hz resolution)
    """
    fs = 1.0 / dt
    nperseg = int(seg_duration * fs)

    # 1. Estimate One-Sided Power Spectral Density Sn(f) with 50% Hann overlap
    freqs_psd, psd = welch(
        strain,
        fs=fs,
        window="hann",
        nperseg=nperseg,
        noverlap=nperseg // 2,
        scaling="density",
    )

    # 2. Remove the DC offset and taper edges before the FFT to suppress spectral leakage
    strain = strain - np.mean(strain)
    n_samples = len(strain)
    window = tukey(n_samples, alpha=0.1)
    freqs_fft = np.fft.rfftfreq(n_samples, d=dt)
    strain_fft = np.fft.rfft(strain * window)

    # 3. Interpolate PSD onto the exact FFT frequency grid
    psd_interp = np.interp(freqs_fft, freqs_psd, psd)

    # 4. Whiten: divide Fourier coefficients by Amplitude Spectral Density (ASD)
    # Scaling factor sqrt(2 * dt) preserves unit variance (sigma = 1) in time domain
    asd = np.sqrt(psd_interp / (2.0 * dt))
    white_fft = strain_fft / asd
    white_fft[0] = 0.0  # DC bin carries no signal; its ASD is leakage-dominated

    # 5. Inverse FFT back to whitened time series
    white_strain = np.fft.irfft(white_fft, n=n_samples)

    return freqs_psd, np.sqrt(psd), white_strain


def main():
    data_dir, figures_dir = resolve_paths()

    # 1. Load cached H1 and L1 telemetry from Step 1
    time_h1, strain_h1, dt = load_strain(data_dir / "H1_strain.hdf5")
    time_l1, strain_l1, _ = load_strain(data_dir / "L1_strain.hdf5")

    # 2. Estimate noise floor (ASD) and whiten both detectors
    print("[+] Computing Welch PSD and whitening H1 & L1 strain data...")
    freqs_h1, asd_h1, white_h1 = compute_psd_and_whiten(strain_h1, dt)
    freqs_l1, asd_l1, white_l1 = compute_psd_and_whiten(strain_l1, dt)

    # Trim 2 seconds from edges to discard FFT circular wrap-around artifacts
    valid_mask = (time_h1 >= time_h1[0] + 2.0) & (time_h1 <= time_h1[-1] - 2.0)

    print("\n--- Whitening Verification ---")
    print(f"H1 Whitened Mean (target ~0.0):      {np.mean(white_h1[valid_mask]):.4f} sigma")
    print(f"L1 Whitened Mean (target ~0.0):      {np.mean(white_l1[valid_mask]):.4f} sigma")
    print(f"H1 Whitened Noise Std (target ~1.0): {np.std(white_h1[valid_mask]):.4f} sigma")
    print(f"L1 Whitened Noise Std (target ~1.0): {np.std(white_l1[valid_mask]):.4f} sigma")

    # 3. Diagnostic Visualization: ASD Noise Curve & Whitened Time Series
    fig, axes = plt.subplots(2, 1, figsize=(12, 8), constrained_layout=True)

    # Panel A: Amplitude Spectral Density (Detector Sensitivity Curve)
    axes[0].loglog(freqs_h1, asd_h1, color="firebrick", lw=1.1, label="H1 ASD (Hanford)")
    axes[0].loglog(freqs_l1, asd_l1, color="royalblue", lw=1.1, alpha=0.85, label="L1 ASD (Livingston)")
    axes[0].set_xlim(10, 2048)
    axes[0].set_ylim(1e-24, 1e-18)
    axes[0].set_xlabel("Frequency [Hz]")
    axes[0].set_ylabel(r"ASD $\sqrt{S_n(f)}$ [$1/\sqrt{\mathrm{Hz}}$]")
    axes[0].set_title("A. LIGO Detector Noise Floor (Amplitude Spectral Density)")
    axes[0].grid(True, which="both", linestyle=":", alpha=0.5)
    axes[0].legend(loc="upper right")

    # Panel B: Whitened Strain Around Merger Event (t_merger +/- 0.5 s)
    t_rel = time_h1 - GPS_MERGER
    zoom_mask = (t_rel >= -0.5) & (t_rel <= 0.5)

    axes[1].plot(t_rel[zoom_mask], white_h1[zoom_mask], color="firebrick", lw=0.8, alpha=0.85, label="H1 Whitened Strain")
    axes[1].plot(t_rel[zoom_mask], white_l1[zoom_mask], color="royalblue", lw=0.8, alpha=0.85, label="L1 Whitened Strain")
    axes[1].axvline(0.0, color="black", linestyle="--", lw=1.0, alpha=0.7, label="GW250114 Merger")
    axes[1].set_xlim(-0.5, 0.5)
    axes[1].set_xlabel("Time from Merger Event [s]")
    axes[1].set_ylabel(r"Whitened Strain [$\sigma$]")
    axes[1].set_title("B. Frequency-Whitened Time Series (Pre-Bandpass)")
    axes[1].grid(True, linestyle=":", alpha=0.6)
    axes[1].legend(loc="upper right")

    out_file = figures_dir / "02_psd_and_whitening.png"
    print(f"\n[+] Saving plot to {out_file}...")
    plt.savefig(out_file, dpi=300, bbox_inches="tight")
    print(f"[+] Saved {out_file} successfully!")

    plt.show()


if __name__ == "__main__":
    main()