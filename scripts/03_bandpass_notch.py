"""
Step 3: Bandpass & Notch Filtering (Time-Domain Signal Conditioning)
- Applies zero-phase IIR Butterworth bandpass filter (35 Hz - 350 Hz)
- Suppresses 60 Hz AC power grid harmonics via narrowband IIR notch filters
- Reveals the GW150914 chirp waveform and H1/L1 time-delay coincidence
"""

from pathlib import Path
import h5py
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter, iirnotch, sosfiltfilt, tf2sos, welch

GPS_MERGER = 1126259462.42


def resolve_paths():
    """Resolve data/ and figures/ directories relative to project root."""
    current_file = Path(__file__).resolve()
    project_root = (
        current_file.parent.parent
        if current_file.parent.name in ("scripts", "src")
        else current_file.parent
    )
    data_dir = project_root / "data"
    figures_dir = project_root / "figures"
    figures_dir.mkdir(parents = True, exist_ok = True)
    return data_dir, figures_dir


def load_strain(filepath):
    """Read cached HDF5 strain time series and sampling interval."""
    with h5py.File(filepath, "r") as f:
        strain = f["strain/Strain"][:]
        gps_start = f["strain/Strain"].attrs["Xstart"]
        dt = f["strain/Strain"].attrs["Xspacing"]
    time = gps_start + np.arange(len(strain)) * dt
    return time, strain, dt


def whiten_strain(strain, dt, seg_duration=4.0):
    """Step 2 helper: Estimate Welch PSD and whiten strain in frequency domain."""
    fs = 1.0 / dt
    nperseg = int(seg_duration * fs)
    freqs_psd, psd = welch(
        strain,
        fs = fs,
        window = "hann",
        nperseg = nperseg,
        noverlap = nperseg // 2,
        scaling = "density",
    )

    n_samples = len(strain)
    freqs_fft = np.fft.rfftfreq(n_samples, d=dt)
    strain = strain - np.mean(strain)  # remove DC offset before the FFT
    strain_fft = np.fft.rfft(strain)
    psd_interp = np.interp(freqs_fft, freqs_psd, psd)

    asd = np.sqrt(psd_interp / (2.0 * dt))
    white_fft = strain_fft / asd
    white_fft[0] = 0.0  # DC bin carries no signal; its ASD is leakage-dominated
    return np.fft.irfft(white_fft, n=n_samples)


def bandpass_and_notch(white_strain, dt, f_low = 35.0, f_high = 350.0, notch_freqs = (60.0, 120.0, 180.0)):
    """
    Apply zero-phase Butterworth bandpass and narrowband notch filters.
    
    Uses second-order sections (SOS) and forward-backward filtering (sosfiltfilt)
    for numerical stability and zero phase distortion.
    """
    fs = 1.0 / dt

    # 1. Design 4th-order Butterworth bandpass filter (35 Hz - 350 Hz)
    sos_bp = butter(N = 4, Wn = [f_low, f_high], btype = "bandpass", fs = fs, output = "sos")
    filtered = sosfiltfilt(sos_bp, white_strain)

    # 2. Apply zero-phase IIR notch filters to strip AC mains harmonics
    for f0 in notch_freqs:
        b, a = iirnotch(w0 = f0, Q = 30.0, fs = fs)
        sos_notch = tf2sos(b, a)
        filtered = sosfiltfilt(sos_notch, filtered)

    # Normalize conditioned output back to unit standard deviation
    filtered /= np.std(filtered)
    return filtered


def main():
    data_dir, figures_dir = resolve_paths()

    # 1. Load cached H1 and L1 telemetry
    time_h1, strain_h1, dt = load_strain(data_dir / "H1_strain.hdf5")
    time_l1, strain_l1, _ = load_strain(data_dir / "L1_strain.hdf5")

    # 2. Whiten and condition both detector streams
    print("[+] Whitening and applying zero-phase bandpass (35-350 Hz) + notch filters...")
    white_h1 = whiten_strain(strain_h1, dt)
    white_l1 = whiten_strain(strain_l1, dt)

    cond_h1 = bandpass_and_notch(white_h1, dt)
    cond_l1 = bandpass_and_notch(white_l1, dt)

    # 3. Isolate 0.25-second window around GW150914 merger
    t_rel = time_h1 - GPS_MERGER
    zoom_mask = (t_rel >= -0.15) & (t_rel <= 0.10)

    peak_h1 = np.max(np.abs(cond_h1[zoom_mask]))
    peak_l1 = np.max(np.abs(cond_l1[zoom_mask]))

    print("\n--- Conditioned Signal Summary ---")
    print(f"Passband:               35 Hz – 350 Hz (4th-order zero-phase Butterworth)")
    print(f"Notch frequencies:      60 Hz, 120 Hz, 180 Hz (Q = 30)")
    print(f"H1 Peak Excursion:      {peak_h1:.2f} sigma")
    print(f"L1 Peak Excursion:      {peak_l1:.2f} sigma")

    # 4. Diagnostic Visualization: Individual Chirps & Coincidence Overlay
    fig, axes = plt.subplots(3, 1, figsize=(11, 8), sharex=True, constrained_layout=True)

    # Panel A: Hanford (H1) Conditioned Chirp
    axes[0].plot(t_rel[zoom_mask], cond_h1[zoom_mask], color = "firebrick", lw = 1.3, label = "H1 Conditioned (Hanford)")
    axes[0].axhline(0.0, color = "black", linestyle = ":", lw = 0.7)
    axes[0].set_ylabel(r"Strain [$\sigma$]")
    axes[0].set_title("A. LIGO Hanford (H1): Conditioned Gravitational Wave Chirp")
    axes[0].grid(True, linestyle = ":", alpha = 0.6)
    axes[0].legend(loc = "upper left")

    # Panel B: Livingston (L1) Conditioned Chirp
    axes[1].plot(t_rel[zoom_mask], cond_l1[zoom_mask], color = "royalblue", lw = 1.3, label = "L1 Conditioned (Livingston)")
    axes[1].axhline(0.0, color = "black", linestyle = ":", lw = 0.7)
    axes[1].set_ylabel(r"Strain [$\sigma$]")
    axes[1].set_title("B. LIGO Livingston (L1): Conditioned Gravitational Wave Chirp")
    axes[1].grid(True, linestyle = ":", alpha = 0.6)
    axes[1].legend(loc = "upper left")

    # Panel C: Coincidence Overlay (L1 shifted by +6.9 ms and inverted due to detector orientation)
    # Hanford and Livingston arms are rotated ~90 degrees relative to each other, flipping signal polarity
    t_shift = 0.0069  # ~6.9 ms light travel delay from Livingston to Hanford
    axes[2].plot(t_rel[zoom_mask], cond_h1[zoom_mask], color = "firebrick", lw = 1.4, label = "H1 (Hanford)")
    axes[2].plot(
        t_rel[zoom_mask] + t_shift,
        -cond_l1[zoom_mask],
        color = "royalblue",
        linestyle = "--",
        lw = 1.4,
        label = "L1 Inverted & Shifted (+6.9 ms)",
    )
    axes[2].set_xlim(-0.15, 0.10)
    axes[2].set_ylabel(r"Strain [$\sigma$]")
    axes[2].set_xlabel("Time from Merger Event [s]")
    axes[2].set_title("C. Multi-Detector Coincidence Verification (Phase & Delay Alignment)")
    axes[2].grid(True, linestyle = ":", alpha = 0.6)
    axes[2].legend(loc = "upper left")

    out_file = figures_dir / "03_bandpass_notch.png"
    print(f"\n[+] Saving plot to {out_file}...")
    plt.savefig(out_file, dpi = 300, bbox_inches = "tight")
    print(f"[+] Saved {out_file} successfully!")

    plt.show()


if __name__ == "__main__":
    main()