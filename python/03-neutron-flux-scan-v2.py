import os
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import numpy as np

CSV_FILE = "graded_calorimeter_proposal.csv"

df = pd.read_csv(CSV_FILE, comment=None)
df = df[df["row_type"] == "EVENT"].copy()
df["event_id"] = pd.to_numeric(df["event_id"], errors="coerce")
df["neutron_flux_n_per_cm2_per_spill"] = pd.to_numeric(
    df["neutron_flux_n_per_cm2_per_spill"], errors="coerce"
)
df = df.dropna(subset=["event_id", "neutron_flux_n_per_cm2_per_spill"])
df = df.sort_values("event_id").reset_index(drop=True)

df["running_mean_flux"] = df["neutron_flux_n_per_cm2_per_spill"].expanding().mean()

x        = df["event_id"].values
y        = df["neutron_flux_n_per_cm2_per_spill"].values
coeffs   = np.polyfit(x, y, 1)
best_fit = np.poly1d(coeffs)(x)

C_FLUX    = "#3A7DC9"   # steel blue   – per-spill stems
C_MEAN    = "#E05A2B"   # burnt orange – running mean
C_BESTFIT = "#2CA02C"   # green        – best fit
C_BG      = "#FAFAFA"
C_PANEL   = "#FFFFFF"
C_GRID    = "#E0E4EA"
C_TEXT    = "#1A1A2E"
C_SPINE   = "#CCCCCC"

fig, ax1 = plt.subplots(figsize=(16, 6), facecolor=C_BG)
ax1.set_facecolor(C_PANEL)

ax1.vlines(df["event_id"], 0, df["neutron_flux_n_per_cm2_per_spill"],
           linewidth=0.55, color=C_FLUX, alpha=0.55, zorder=2)
ax1.plot(x, best_fit, color=C_BESTFIT, linewidth=2.2, linestyle="--", zorder=5)

ax2 = ax1.twinx()
ax2.set_facecolor("none")
ax2.plot(df["event_id"], df["running_mean_flux"], color=C_MEAN, linewidth=2.2, zorder=4)

for ax in (ax1, ax2):
    for spine in ax.spines.values():
        spine.set_edgecolor(C_SPINE)
        spine.set_linewidth(0.8)

ax1.tick_params(axis="both", labelcolor=C_FLUX,  labelsize=9, length=4, color=C_SPINE)
ax2.tick_params(axis="y",    labelcolor=C_MEAN,  labelsize=9, length=4, color=C_SPINE)
ax1.tick_params(axis="x",    labelcolor=C_TEXT)

ax1.set_xlabel("Event ID", fontsize=11, color=C_TEXT, labelpad=8)
ax1.set_ylabel("Neutron Flux  (n / cm² / spill)", fontsize=11, color=C_FLUX, labelpad=8)
ax2.set_ylabel("Running Mean Neutron Flux  (n / cm² / spill)", fontsize=11, color=C_MEAN, labelpad=10)

ax1.grid(axis="y", color=C_GRID, linewidth=0.7, linestyle="--", zorder=0)
ax1.set_axisbelow(True)
ax1.set_xlim(df["event_id"].min() - 10, df["event_id"].max() + 10)

fig.suptitle("Neutron Flux per Spill & Running Mean — Event-by-Event",
             fontsize=14, fontweight="bold", color=C_TEXT, y=1.01)

patch_flux = mpatches.Patch(color=C_FLUX, alpha=0.7, label="Neutron flux per spill")
line_mean  = Line2D([0], [0], color=C_MEAN,    linewidth=2.2, label="Running mean flux")
line_fit   = Line2D([0], [0], color=C_BESTFIT, linewidth=2.2, linestyle="--",
                    label=f"Best fit  (slope = {coeffs[0]:+.4f}  n/cm²/spill per event)")

ax1.legend(handles=[patch_flux, line_mean, line_fit],
           loc="upper right", fontsize=9,
           framealpha=0.92, edgecolor=C_SPINE, facecolor=C_PANEL)

plt.tight_layout()
output_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "neutron_flux_plot.png")
plt.savefig(output_path, dpi=180, bbox_inches="tight", facecolor=C_BG)
print(f"Saved → {output_path}")
plt.show()
