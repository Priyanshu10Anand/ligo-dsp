"""
Step 1: GW250114 Strain Data Ingestion & Slicing (GWOSC)
- Queries the GWOSC archive API for O4b 4 kHz, 4096 s HDF5 files covering GW250114
- Caches raw HDF5 files inside gw250114/data/
- Slices a 32-second window centered on GPS 1420878141.2 into H1_strain.hdf5 & L1_strain.hdf5
"""

import json
from pathlib import Path
import urllib.request
import h5py
import numpy as np

GPS_MERGER = 1420878141.2
HALF_WINDOW = 16.0  # 32-second slice matching the GW250114 pipeline


def fetch_gwosc_4khz_hdf5(detector, gps_time, data_dir):
    """Find and download the 4 kHz, 4096 s HDF5 strain file covering gps_time from GWOSC."""
    data_dir.mkdir(parents=True, exist_ok=True)
    api_url = (
        f"https://gwosc.org/archive/links/O4b_4KHZ_R1/{detector}/"
        f"{int(gps_time) - 10}/{int(gps_time) + 10}/json/"
    )

    req = urllib.request.Request(api_url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        payload = json.loads(resp.read().decode("utf-8"))

    hdf5_url = None
    for entry in payload.get("strain", []):
        if entry.get("format") == "hdf5" and entry.get("sampling_rate") == 4096:
            hdf5_url = entry.get("url")
            break

    if not hdf5_url:
        fallback_url = "https://gwosc.org/eventapi/jsonfull/GWTC-4.0/"
        raise RuntimeError(
            f"Could not locate 4 kHz HDF5 URL for {detector} at GPS {gps_time} via {api_url}. "
            f"Try checking {fallback_url} or downloading manually from gwosc.org."
        )

    filename = hdf5_url.split("/")[-1]
    dst_path = data_dir / filename

    if dst_path.exists():
        print(f"[=] Already cached: {dst_path}")
        return dst_path

    print(f"[+] Downloading {detector} 4 kHz HDF5 from {hdf5_url} ...")
    urllib.request.urlretrieve(hdf5_url, dst_path)
    print(f"[+] Saved to {dst_path}")
    return dst_path


def slice_4096s_to_32s(src_path, dst_path, gps_merger=GPS_MERGER, half_win=HALF_WINDOW):
    """Extract a 32-second segment centered on gps_merger in standard GWOSC HDF5 layout."""
    with h5py.File(src_path, "r") as f_in:
        ds = f_in["strain/Strain"]
        t0 = float(ds.attrs["Xstart"])
        dt = float(ds.attrs["Xspacing"])

        i_start = int(round((gps_merger - half_win - t0) / dt))
        i_end = i_start + int(round((2.0 * half_win) / dt))
        strain_32s = ds[i_start:i_end]
        new_t0 = t0 + i_start * dt

    with h5py.File(dst_path, "w") as f_out:
        grp = f_out.create_group("strain")
        dset = grp.create_dataset("Strain", data=strain_32s, dtype=np.float64)
        dset.attrs["Xstart"] = new_t0
        dset.attrs["Xspacing"] = dt

    print(
        f"[+] Wrote {len(strain_32s)} samples "
        f"({new_t0:.2f} to {new_t0 + len(strain_32s) * dt:.2f}) -> {dst_path}"
    )


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent.parent / "data"

    for det in ("H1", "L1"):
        raw_hdf5 = fetch_gwosc_4khz_hdf5(det, GPS_MERGER, data_dir)
        slice_4096s_to_32s(raw_hdf5, data_dir / f"{det}_strain.hdf5")