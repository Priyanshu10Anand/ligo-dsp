"""
Step 1: Strain Telemetry Ingestion & Sampling Inspection
- Event: GW150914 (Binary Black Hole Merger)
- Detectors: LIGO Hanford (H1) & LIGO Livingston (L1)
- Data Source: Gravitational Wave Open Science Center (GWOSC)
"""

from pathlib import Path
import urllib.request
import h5py
import matplotlib.pyplot as plt
import numpy as np

# Canonical event metadata
GPS_MERGER = 1126259462.42  # BNS/BBH merger timestamp in GPS seconds
SAMPLE_RATE = 4096          # Nominal telemetry rate in Hz

# 32-second public strain data files from GWOSC (4096 Hz version)
URLS = {
    "H1": "https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126259447-32.hdf5",
    "L1": "https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/L-L1_GWOSC_4KHZ_R1-1126259447-32.hdf5",
}


def resolve_paths():
    # Ensure data/ and figures/ directories exist relative to project root.
    current_file = Path(__file__).resolve()
    project_root = (
        current_file.parent.parent
        if current_file.parent.name in ("scripts", "src")
        else current_file.parent
    )
    data_dir = project_root / "data"
    figures_dir = project_root / "figures"
    data_dir.mkdir(parents = True, exist_ok = True)
    figures_dir.mkdir(parents = True, exist_ok = True)
    return data_dir, figures_dir


def download_strain(detector, data_dir):
    # Download HDF5 strain file from GWOSC if not cached locally.
    target_path = data_dir / f"{detector}_strain.hdf5"
    if not target_path.exists():
        print(f"[+] Downloading {detector} strain telemetry from GWOSC...")
        urllib.request.urlretrieve(URLS[detector], target_path)
        print(f"[+] Download complete: {target_path.name}")
    else:
        print(f"[+] Using cached file: {target_path.name}")
    return target_path


def read_hdf5_strain(filepath):
    # Extract strain time series, GPS start epoch, and time array.
    with h5py.File(filepath, "r") as f:
        strain = f["strain/Strain"][:]
        gps_start = f["strain/Strain"].attrs["Xstart"]
        dt = f["strain/Strain"].attrs["Xspacing"]

    time = gps_start + np.arange(len(strain)) * dt
    return time, strain, dt


def main():
    data_dir, figures_dir = resolve_paths()

    # 1. Download and read H1 and L1 telemetry
    h1_file = download_strain("H1", data_dir)
    l1_file = download_strain("L1", data_dir)

    time_h1, strain_h1, dt = read_hdf5_strain(h1_file)
    time_l1, strain_l1, _ = read_hdf5_strain(l1_file)

    # 2. Print detector telemetry summary
    print("\n--- LIGO Strain Telemetry Summary ---")
    print(f"Sampling interval (dt): {dt:.6e} s ({1.0/dt:.0f} Hz)")
    print(f"Total samples recorded: {len(strain_h1)} points (~{len(strain_h1)*dt:.1f} s)")
    print(f"Time span (GPS):        {time_h1[0]:.2f} to {time_h1[-1]:.2f}")
    print(f"H1 Raw Mean / Std:      {np.mean(strain_h1):.3e} / {np.std(strain_h1):.3e}")
    print(f"L1 Raw Mean / Std:      {np.mean(strain_l1):.3e} / {np.std(strain_l1):.3e}")

    # 3. Time alignment centered around the merger event
    t_rel_h1 = time_h1 - GPS_MERGER
    t_rel_l1 = time_l1 - GPS_MERGER

    # 4. Diagnostic plot: raw unprocessed telemetry across time
    fig, axes = plt.subplots(2, 1, figsize=(12, 6), sharex=True, constrained_layout=True)

    axes[0].plot(t_rel_h1, strain_h1, color = "firebrick", lw = 0.6, label = "H1 Raw Strain (Hanford)")
    axes[0].set_ylabel(r"Strain $h(t)$")
    axes[0].set_title("LIGO Hanford (H1) Raw Telemetry")
    axes[0].grid(True, linestyle = ":", alpha = 0.6)
    axes[0].legend(loc = "upper right")

    axes[1].plot(t_rel_l1, strain_l1, color = "royalblue", lw = 0.6, label = "L1 Raw Strain (Livingston)")
    axes[1].set_ylabel(r"Strain $h(t)$")
    axes[1].set_xlabel("Time from Merger Event [s]")
    axes[1].set_title("LIGO Livingston (L1) Raw Telemetry")
    axes[1].set_xlim(-16, 16)
    axes[1].grid(True, linestyle = ":", alpha = 0.6)
    axes[1].legend(loc = "upper right")

    out_file = figures_dir / "01_raw_strain_telemetry.png"
    print(f"\n[+] Saving plot to {out_file}...")
    plt.savefig(out_file, dpi=300, bbox_inches="tight")
    print(f"[+] Saved {out_file} successfully!")

    plt.show()


if __name__ == "__main__":
    main()