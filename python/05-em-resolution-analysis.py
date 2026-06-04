import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
from scipy.stats import linregress

CSV_FILE = "scan_events.csv"

df = pd.read_csv(CSV_FILE)
df.columns = df.columns.str.strip()

geometries = ['uniform', 'graded']

DARK_BG        = '#0D0F14'
PANEL_BG       = '#13161E'
GRID_COLOR     = '#1F2535'
AXIS_COLOR     = '#3A4060'
TEXT_PRIMARY   = '#E8EAF2'
TEXT_SECONDARY = '#7B82A0'
COLOR_UNI      = '#FF4D6D'   # vivid crimson  – uniform baseline
COLOR_GRD      = '#00C8FF'   # electric cyan  – graded optimised
COLOR_DELTA    = '#FFB700'   # amber gold     – improvement
COLOR_UNI_GLOW = '#FF4D6D40'
COLOR_GRD_GLOW = '#00C8FF40'
ACCENT_LINE    = '#2A2F45'

results = {}
energies_list = np.sort(df['beam_energy_MeV'].unique())
inv_sqrt_e = 1.0 / np.sqrt(energies_list)

for geo in geometries:
    geo_df = df[df['geometry'] == geo]
    res_list = []
    cloud_x, cloud_y = [], []

    for E in energies_list:
        data = geo_df[geo_df['beam_energy_MeV'] == E]['edep_em_MeV']
        q_low, q_high = data.quantile([0.00725, 0.99275])
        filtered = data[(data >= q_low) & (data <= q_high)]
        mean, std = filtered.mean(), filtered.std()
        res_list.append(std / mean)

        subset = data.sample(n=min(len(data), 1500), random_state=42)
        cloud_x.extend([1.0 / np.sqrt(E)] * len(subset))
        cloud_y.extend((np.abs(subset - mean) / mean).tolist())

    slope, intercept, r_val, _, _ = linregress(inv_sqrt_e, res_list)
    results[geo] = {
        'res':     np.array(res_list),
        'a':       slope,
        'b':       intercept,
        'r2':      r_val**2,
        'cloud_x': cloud_x,
        'cloud_y': cloud_y,
    }

imp_stoch = (1 - results['graded']['a'] / results['uniform']['a']) * 100
pct_imp   = ((results['uniform']['res'] - results['graded']['res'])
             / results['uniform']['res']) * 100

plt.rcParams.update({
    'font.family':       'monospace',
    'text.color':        TEXT_PRIMARY,
    'axes.labelcolor':   TEXT_PRIMARY,
    'xtick.color':       TEXT_SECONDARY,
    'ytick.color':       TEXT_SECONDARY,
    'figure.facecolor':  DARK_BG,
    'axes.facecolor':    PANEL_BG,
    'axes.edgecolor':    AXIS_COLOR,
    'axes.spines.top':   False,
    'axes.spines.right': False,
    'xtick.labelsize':   10,
    'ytick.labelsize':   10,
    'xtick.major.size':  4,
    'ytick.major.size':  4,
})

fig = plt.figure(figsize=(16, 11), facecolor=DARK_BG)

rng = np.random.default_rng(42)
noise = rng.random((300, 400)) * 0.015
noise_ax = fig.add_axes([0, 0, 1, 1], zorder=0)
noise_ax.imshow(noise, cmap='Blues', aspect='auto', alpha=0.07,
                extent=[0, 1, 0, 1], interpolation='gaussian')
noise_ax.axis('off')

gs = gridspec.GridSpec(
    3, 1,
    height_ratios=[0.07, 2.8, 1],
    hspace=0.0,
    top=0.91, bottom=0.10,
    left=0.08, right=0.95,
)

ax_title = fig.add_subplot(gs[0])
ax1      = fig.add_subplot(gs[1])
ax2      = fig.add_subplot(gs[2], sharex=ax1)

ax_title.set_facecolor(DARK_BG)
for spine in ax_title.spines.values():
    spine.set_visible(False)
ax_title.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)

ax_title.text(
    0.0, 0.5,
    'CALORIMETER RESOLUTION ANALYSIS',
    transform=ax_title.transAxes,
    fontsize=15, fontweight='bold',
    color=TEXT_PRIMARY, va='center', ha='left',
    fontfamily='monospace',
)
ax_title.text(
    0.0, -0.6,
    'Stochastic term comparison · Graded vs Uniform absorber geometry · 98.55 % Gaussian quality cut',
    transform=ax_title.transAxes,
    fontsize=9, color=TEXT_SECONDARY, va='center', ha='left',
    fontfamily='monospace',
)
rule = mpatches.FancyArrowPatch(
    (0, -0.05), (1, -0.05),
    arrowstyle='-',
    color=AXIS_COLOR, linewidth=1,
    transform=ax_title.transAxes, clip_on=False,
)
ax_title.add_patch(rule)

x_fit   = np.linspace(0.038, 0.115, 200)
configs = {
    'uniform': dict(color=COLOR_UNI, glow=COLOR_UNI_GLOW, label='Baseline · Uniform'),
    'graded':  dict(color=COLOR_GRD, glow=COLOR_GRD_GLOW, label='Optimised · Graded'),
}

for geo, cfg in configs.items():
    d   = results[geo]
    col = cfg['color']

    ax1.scatter(d['cloud_x'], d['cloud_y'],
                color=col, s=1.2, alpha=0.15, zorder=1, rasterized=True, linewidths=0)

    for lw, al in [(14, 0.06), (8, 0.10), (4, 0.18)]:
        ax1.plot(x_fit, d['a'] * x_fit + d['b'],
                 color=col, lw=lw, alpha=al, zorder=2, solid_capstyle='round')

    ax1.plot(x_fit, d['a'] * x_fit + d['b'],
             color=col, lw=2.2, zorder=3, solid_capstyle='round',
             label=f"{cfg['label']}  [a={d['a']:.4f}  R²={d['r2']:.4f}]")

    ax1.scatter(inv_sqrt_e, d['res'],
                color=col, s=90, zorder=5, edgecolors=DARK_BG, linewidth=1.4)
    ax1.scatter(inv_sqrt_e, d['res'],
                color='white', s=18, zorder=6, alpha=0.9)

ax1_top = ax1.twiny()
ax1_top.set_xlim(ax1.get_xlim())
ax1_top.tick_params(colors=TEXT_SECONDARY, labelsize=8.5, length=3, direction='out')
ax1_top.set_xlabel('Beam Energy  [MeV]', fontsize=9, color=TEXT_SECONDARY, labelpad=6)
tick_x   = inv_sqrt_e
tick_lbl = [f'{int(E)}' for E in energies_list]
ax1_top.set_xticks(tick_x)
ax1_top.set_xticklabels(tick_lbl, rotation=40, ha='left')
ax1_top.spines['top'].set_color(AXIS_COLOR)
ax1_top.spines['right'].set_visible(False)

y_uni = results['uniform']['a'] * x_fit + results['uniform']['b']
y_grd = results['graded']['a']  * x_fit + results['graded']['b']
ax1.fill_between(x_fit, y_grd, y_uni, color='white', alpha=0.03, zorder=0)

proof = (
    f"  STOCHASTIC TERM (a)\n"
    f"  ─────────────────────\n"
    f"  Uniform  :  {results['uniform']['a']:.4f}\n"
    f"  Graded   :  {results['graded']['a']:.4f}\n"
    f"  ─────────────────────\n"
    f"  Improvement :  {imp_stoch:+.2f} %"
)
ax1.text(
    0.978, 0.965, proof,
    transform=ax1.transAxes,
    fontsize=10.5, color=TEXT_PRIMARY,
    va='top', ha='right', zorder=10,
    fontfamily='monospace',
    bbox=dict(boxstyle='round,pad=0.9', facecolor='#0A0C12',
              edgecolor=COLOR_DELTA, linewidth=1.2, alpha=0.92),
)
ax1.text(
    0.978, 0.745,
    f'  Improvement :  {imp_stoch:+.2f} %',
    transform=ax1.transAxes,
    fontsize=10.5, color=COLOR_DELTA, fontweight='bold',
    va='top', ha='right', zorder=11,
    fontfamily='monospace',
)

ax1.set_ylabel(r'Energy Resolution   $\sigma_E\,/\,E$', fontsize=12, labelpad=10)
ax1.set_ylim(0.115, 0.185)
ax1.yaxis.set_major_formatter(FormatStrFormatter('%.3f'))
ax1.yaxis.set_minor_locator(MultipleLocator(0.002))
ax1.tick_params(axis='both', which='minor', length=2, color=AXIS_COLOR)
ax1.grid(which='major', color=GRID_COLOR, linewidth=0.8, linestyle='-')
ax1.grid(which='minor', color=GRID_COLOR, linewidth=0.4, linestyle=':')
ax1.set_facecolor(PANEL_BG)
ax1.spines['left'].set_color(AXIS_COLOR)
ax1.spines['bottom'].set_color(AXIS_COLOR)
ax1.legend(
    loc='upper left', fontsize=9.5,
    facecolor='#0A0C12', edgecolor=AXIS_COLOR,
    framealpha=0.9, labelcolor=TEXT_PRIMARY,
    borderpad=0.9, labelspacing=0.5,
)
plt.setp(ax1.get_xticklabels(), visible=False)

ax2.fill_between(inv_sqrt_e, pct_imp, 0, color=COLOR_DELTA, alpha=0.12, zorder=1)
for lw, al in [(8, 0.07), (4, 0.14)]:
    ax2.plot(inv_sqrt_e, pct_imp, color=COLOR_DELTA, lw=lw, alpha=al, zorder=2)
ax2.plot(inv_sqrt_e, pct_imp,
         color=COLOR_DELTA, lw=2, zorder=3,
         marker='D', markersize=7,
         markerfacecolor=COLOR_DELTA,
         markeredgecolor=DARK_BG, markeredgewidth=1.2,
         label='Point-by-point improvement')

ax2.axhline(0, color=AXIS_COLOR, linewidth=1, linestyle='--', zorder=0)
mean_imp = pct_imp.mean()
ax2.axhline(mean_imp, color=COLOR_DELTA, linewidth=1, linestyle=':', alpha=0.6, zorder=2)
ax2.text(inv_sqrt_e[-1] + 0.001, mean_imp,
         f'μ = {mean_imp:.2f}%',
         color=COLOR_DELTA, fontsize=8.5, va='center', fontfamily='monospace')

ax2.set_ylabel('Δ Resolution\n[%]', fontsize=10, labelpad=10)
ax2.set_xlabel(
    r'Energy Term   $1/\sqrt{E_\mathrm{beam}}$   [MeV$^{-1/2}$]',
    fontsize=12, labelpad=10,
)
ax2.set_ylim(min(pct_imp) - 3, max(pct_imp) + 4)
ax2.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
ax2.grid(which='major', color=GRID_COLOR, linewidth=0.8)
ax2.set_facecolor(PANEL_BG)
ax2.spines['left'].set_color(AXIS_COLOR)
ax2.spines['bottom'].set_color(AXIS_COLOR)
ax2.legend(
    loc='lower left', fontsize=8.5,
    facecolor='#0A0C12', edgecolor=AXIS_COLOR,
    framealpha=0.9, labelcolor=TEXT_PRIMARY,
)

fig.add_artist(
    plt.Line2D(
        [0.08, 0.95], [0.36, 0.36],
        transform=fig.transFigure,
        color=AXIS_COLOR, linewidth=0.8, linestyle='-',
    )
)

badge_y = 0.025
for x, col, txt in [
    (0.08, COLOR_UNI,   '■  Baseline — Uniform absorber'),
    (0.35, COLOR_GRD,   '■  Optimised — Graded absorber'),
    (0.62, COLOR_DELTA, '◆  Resolution improvement'),
]:
    fig.text(x, badge_y, txt, color=col, fontsize=9,
             fontfamily='monospace', alpha=0.85)

output_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'em_resolution_analysis.png')
plt.savefig(output_path, dpi=300, facecolor=DARK_BG, bbox_inches='tight')
plt.show()
print(f"Stochastic improvement: {imp_stoch:.2f}%")
print(f"Saved → {output_path}")
