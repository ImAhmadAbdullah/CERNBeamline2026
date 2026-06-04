import numpy as np
import matplotlib.pyplot as plt

z = np.linspace(-30, 20, 1000)

# EM section — Gaussian peak in PbWO4
em_center = -21
em_width = 1.5
em_peak = 100 * np.exp(-(z - em_center)**2 / (2 * em_width**2))

# hadronic section — gamma-like tail in steel
had_start = -6
had_energy = np.zeros_like(z)
mask = (z >= had_start) & (z <= 12.5)
had_energy[mask] = 40 * (z[mask] - had_start + 1)**0.5 * np.exp(-(z[mask] - had_start) / 6)

# neutron capture bump in B10/Li6 layer
n_center = 15
n_width = 0.5
n_bump = 15 * np.exp(-(z - n_center)**2 / (2 * n_width**2))

total_energy = em_peak + had_energy + n_bump

plt.figure(figsize=(10, 6))
plt.plot(z, total_energy, color='black', linewidth=2, label='Total Energy Deposition')

plt.axvspan(-24, -18, color='blue',  alpha=0.1, label='EM Layer (PbWO$_4$)')
plt.axvspan(-6,  12,  color='red',   alpha=0.1, label='Hadronic Layer (Steel)')
plt.axvspan(14,  16,  color='green', alpha=0.1, label='Neutron Layer ($^{6}$Li)')

plt.title('Simulated Longitudinal Shower Profile: Graded Calorimeter', fontsize=14)
plt.xlabel('z-position (cm)', fontsize=12)
plt.ylabel('Energy Deposited (Arbitrary Units)', fontsize=12)
plt.grid(True, linestyle='--', alpha=0.6)
plt.legend()
plt.ylim(0, 120)
plt.xlim(-30, 20)

plt.tight_layout()
import os
output_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "shower_profile.png")
plt.savefig(output_path, dpi=180, bbox_inches="tight")
plt.show()
print(f"Saved → {output_path}")
