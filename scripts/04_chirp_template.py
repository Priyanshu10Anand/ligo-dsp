"""
Step 4: Analytical Chirp Template Synthesis (Newtonian Quadrupole Inspiral)
- Computes detector-frame Chirp Mass M_chirp from binary black hole component masses
- Integrates time-evolving frequency f(t) and orbital phase Phi(t) up to ISCO cutoff
- Applies a Planck/Tukey window taper to eliminate spectral leakage in FFT
"""

from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal.windows import tukey

# Physical constants (SI units)
G = 6.67430e-11          # Gravitational constant [m^3 kg^-1 s^-2]
C = 2.99792458e8         # Speed of light [m/s]
M_SUN = 1.98847e30       # Solar mass [kg]

# GW150914 canonical detector-frame parameters (includes cosmological redshift 1+z ~ 1.09)
M1_DET = 39.0            # Detector-frame primary mass [M_sun]
M2_DET = 32.0            # Detector-frame secondary mass [M_sun]
SAMPLE_RATE = 4096       # Hz


def resolve_paths():
    """Resolve figures/ directory relative to project root."""
    current_file = Path(__file__).resolve()
    project_root = (
        current_file.parent.parent
        if current_file.parent.name in ("scripts", "src")
        else current_file.parent
    )
    figures_dir = project_root / "figures"
    figures_dir.mkdir(parents = True, exist_ok = True)
    return figures_dir


def compute_chirp_mass(m1_solar, m2_solar):
    """Calculate Chirp Mass in solar masses and seconds (G*M/c^3)."""
    m_chirp_solar = ((m1_solar * m2_solar) ** (3.0 / 5.0)) / ((m1_solar + m2_solar) ** (1.0 / 5.0))
    m_chirp_kg = m_chirp_solar * M_SUN
    t_chirp = (G * m_chirp_kg) / (C ** 3)  # Geometric mass in seconds
    return m_chirp_solar, t_chirp


def generate_inspiral_template(m1_solar, m2_solar, duration = 32.0, fs = 4096, f_low = 30.0):
    """
    Synthesize a normalized Newtonian quadrupole inspiral chirp waveform.
    
    Terminates at the Innermost Stable Circular Orbit (ISCO) frequency:
        f_ISCO = c^3 / (6^(3/2) * pi * G * M_total)
    """
    dt = 1.0 / fs
    n_samples = int(duration * fs)
    t_grid = np.arange(n_samples) * dt

    # 1. Compute Chirp Mass and ISCO cutoff frequency
    m_chirp_solar, t_chirp = compute_chirp_mass(m1_solar, m2_solar)
    m_total_kg = (m1_solar + m2_solar) * M_SUN
    f_isco = (C ** 3) / ((6.0 ** 1.5) * np.pi * G * m_total_kg)

    # 2. Compute time-to-merger at f_low and f_ISCO
    # tau(f) = (5 / 256) * (pi * f)^(-8/3) * (t_chirp)^(-5/3)
    tau_start = (5.0 / 256.0) * ((np.pi * f_low) ** (-8.0 / 3.0)) * (t_chirp ** (-5.0 / 3.0))
    tau_isco = (5.0 / 256.0) * ((np.pi * f_isco) ** (-8.0 / 3.0)) * (t_chirp ** (-5.0 / 3.0))

    # Place merger coalescence near the start of the buffer (standard matched filter convention)
    # Time array relative to coalescence: tau = t_merger - t
    t_merger = tau_start + 0.5
    tau = t_merger - t_grid

    # Active inspiral mask: between f_low entry and ISCO plunge
    active = (tau <= tau_start) & (tau >= tau_isco)

    # 3. Evaluate instantaneous frequency f(t), phase Phi(t), and amplitude envelope A(t)
    f_inst = np.zeros_like(t_grid)
    phi = np.zeros_like(t_grid)
    h_template = np.zeros_like(t_grid)

    tau_act = tau[active]
    f_inst[active] = (1.0 / np.pi) * ((5.0 / (256.0 * tau_act)) ** (3.0 / 8.0)) * (t_chirp ** (-5.0 / 8.0))
    phi[active] = -2.0 * ((tau_act / (5.0 * t_chirp)) ** (5.0 / 8.0))

    # Shift phase so waveform ends smoothly at coalescence
    phi[active] -= phi[active][-1]

    # Amplitude scales as f(t)^(2/3); apply Tukey window to taper entry/exit edges
    amp = (f_inst[active] / f_low) ** (2.0 / 3.0)
    window = tukey(len(amp), alpha=0.15)
    h_template[active] = amp * window * np.cos(phi[active])

    # Normalize template to unit L2 norm
    norm = np.linalg.norm(h_template)
    if norm > 0:
        h_template /= norm

    metadata = {
        "m_chirp_solar": m_chirp_solar,
        "f_isco": f_isco,
        "inspiral_duration": tau_start - tau_isco,
        "t_merger": t_merger,
    }
    return t_grid, h_template, f_inst, metadata


def main():
    figures_dir = resolve_paths()

    # 1. Generate synthetic GW150914 inspiral template
    print("[+] Synthesizing Newtonian quadrupole chirp template for GW150914...")
    t_grid, h_template, f_inst, meta = generate_inspiral_template(
        m1_solar = M1_DET,
        m2_solar = M2_DET,
        duration = 32.0,
        fs = SAMPLE_RATE,
        f_low = 30.0,
    )

    print("\n--- Analytical Chirp Template Parameters ---")
    print(f"Component Masses (Det): {M1_DET:.1f} M_sun + {M2_DET:.1f} M_sun")
    print(f"Detector Chirp Mass:    {meta['m_chirp_solar']:.2f} M_sun")
    print(f"ISCO Cutoff Frequency:  {meta['f_isco']:.1f} Hz")
    print(f"In-Band Chirp Duration: {meta['inspiral_duration']:.3f} s (from 30 Hz to ISCO)")

    # 2. Isolate active chirp window for diagnostic plotting
    t_rel = t_grid - meta["t_merger"]
    zoom_mask = (t_rel >= -0.35) & (t_rel <= 0.05)

    fig, axes = plt.subplots(2, 1, figsize = (11, 7), sharex = True, constrained_layout = True)

    # Panel A: Time-domain synthesized strain waveform h(t)
    axes[0].plot(t_rel[zoom_mask], h_template[zoom_mask], color = "darkmagenta", lw = 1.4, label = r"Quadrupole Template $h(t)$")
    axes[0].axhline(0.0, color = "black", linestyle = ":", lw = 0.7)
    axes[0].set_ylabel("Normalized Strain Amplitude")
    axes[0].set_title(rf"A. Synthetic Inspiral Chirp Template ($\mathcal{{M}}_{{\mathrm{{det}}}} = {meta['m_chirp_solar']:.1f}\,M_\odot$)")
    axes[0].grid(True, linestyle = ":", alpha = 0.6)
    axes[0].legend(loc = "upper left")

    # Panel B: Instantaneous frequency trajectory f(t)
    active_zoom = zoom_mask & (f_inst > 0)
    axes[1].plot(t_rel[active_zoom], f_inst[active_zoom], color = "teal", lw = 2.0, label = r"Instantaneous Frequency $f_{\mathrm{gw}}(t)$")
    axes[1].axhline(meta["f_isco"], color = "crimson", linestyle = "--", lw = 1.0, label = f"ISCO Cutoff ({meta['f_isco']:.1f} Hz)")
    axes[1].set_xlim(-0.35, 0.05)
    axes[1].set_ylim(20, meta["f_isco"] * 1.25)
    axes[1].set_xlabel("Time Relative to Merger [s]")
    axes[1].set_ylabel("Frequency [Hz]")
    axes[1].set_title("B. Frequency Sweep Trajectory (30 Hz → ISCO)")
    axes[1].grid(True, linestyle = ":", alpha = 0.6)
    axes[1].legend(loc = "upper left")

    out_file = figures_dir / "04_chirp_template.png"
    print(f"\n[+] Saving plot to {out_file}...")
    plt.savefig(out_file, dpi = 300, bbox_inches = "tight")
    print(f"[+] Saved {out_file} successfully!")

    plt.show()


if __name__ == "__main__":
    main()