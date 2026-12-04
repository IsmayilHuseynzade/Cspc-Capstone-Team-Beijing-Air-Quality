import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import config as cfg

from analyze_data import CORR_DRIVERS, CORR_POLLS, monthly_means

COLORS={"urban": "#c0392b", "suburban": "#2471a3"}
LABELS={"urban": "Urban (8 sites)", "suburban": "Suburban (4 sites)"}
SINGLE_COL, DOUBLE_COL=3.35, 7.0
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, "savefig.bbox": "tight", "savefig.dpi": 300, "pdf.fonttype": 42})

def save_fig(fig, fig_dir, name): # save figure as vector PDF and high-res PNG, then release memory
    for ext in ("pdf", "png"):
        fig.savefig(fig_dir/f"{name}.{ext}")
    plt.close(fig)

def plot_station_box(st_daily, fig_dir): # Fig. 1: daily PM2.5 and O3 box plots across all 12 stations
    order=cfg.URBAN+cfg.SUBURBAN
    fig, axes=plt.subplots(1, 2, figsize=(DOUBLE_COL, 2.4))
    for ax, var in zip(axes, ["PM2.5", "O3"]):
        data=[st_daily.loc[st_daily["station"]==s, var].dropna().to_numpy() for s in order]
        bp=ax.boxplot(data, widths=0.6, patch_artist=True, showfliers=False, medianprops={"color": "k", "lw": 1})
        for patch, s in zip(bp["boxes"], order):
            patch.set_facecolor(COLORS[cfg.STATION_GROUP[s]])
            patch.set_alpha(0.55)
        ax.plot(range(1, len(order)+1), [d.mean() for d in data], "kD", ms=3, label="Mean")
        ax.set_xticks(range(1, len(order)+1))
        ax.set_xticklabels(order, rotation=55, ha="right")
        ax.axvline(len(cfg.URBAN)+0.5, color="grey", ls="--", lw=0.8)
        ax.set_ylabel(f"Daily mean {var} ({cfg.UNITS[var]})")
        ax.set_title(f"{var}: urban (red) vs. suburban (blue)")
        ax.set_ylim(top=ax.get_ylim()[1]*1.12)
    axes[0].legend(loc="upper right", frameon=False, handletextpad=0.2)
    fig.tight_layout()
    save_fig(fig, fig_dir, "fig1_station_distributions")

def plot_seasonal_diffs(tests, fig_dir): # Fig. 2: urban minus suburban mean differences with 95% bootstrap CIs
    vcols={"PM2.5": "#7d3c98", "NO2": "#d68910", "O3": "#17a589"}
    seasons=["ALL"]+cfg.SEASON_ORDER
    w, x=0.26, np.arange(len(seasons))
    fig, ax=plt.subplots(figsize=(SINGLE_COL, 2.2))
    for k, var in enumerate(vcols):
        sub=tests[tests["variable"]==var].set_index("season").loc[seasons]
        err=np.vstack([sub["mean_diff"]-sub["diff_ci_low"], sub["diff_ci_high"]-sub["mean_diff"]])
        ax.bar(x+(k-1)*w, sub["mean_diff"], w, yerr=err, capsize=1.5, color=vcols[var], label=var, error_kw={"lw": 0.7})
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(seasons)
    ax.set_ylabel("Urban − suburban (µg/m³)")
    ax.legend(frameon=False, ncol=3, loc="upper left")
    fig.tight_layout()
    save_fig(fig, fig_dir, "fig2_seasonal_differences")

def plot_seasonal_fit(curves, params, fig_dir): # Fig. 3: daily/monthly series and sinusoidal fits for PM2.5 and O3
    fig, axes=plt.subplots(2, 1, figsize=(DOUBLE_COL, 3.8), sharex=True)
    for ax, var in zip(axes, ["PM2.5", "O3"]):
        for g in cfg.GROUPS:
            sub=curves[(curves["variable"]==var)&(curves["group"]==g)].sort_values("date")
            p=params[(params["level"]=="group")&(params["group"]==g)&(params["variable"]==var)].iloc[0]
            ax.plot(sub["date"], sub["observed"], color=COLORS[g], lw=0.4, alpha=0.35)
            mon=monthly_means(sub.rename(columns={"observed": var}), [var])
            ax.plot(mon["date"], mon[var], "o", color=COLORS[g], ms=2.5, mec="k", mew=0.3)
            ax.plot(sub["date"], sub["fitted"], color=COLORS[g], lw=1.8, label=f"{LABELS[g]}: A = {p['amplitude']:.1f} ± {p['amplitude_err']:.1f}, peak {p['peak_date']}, $R^2$ = {p['r2']:.2f}")
        ax.set_ylabel(f"{var} ({cfg.UNITS[var]})")
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False, ncol=2, handlelength=1.5)
        ax.set_ylim(bottom=0)
    axes[0].set_ylim(top=300)
    axes[1].set_xlabel("Date")
    fig.tight_layout()
    save_fig(fig, fig_dir, "fig3_seasonal_fit")    

def plot_corr_heatmap(corr, fig_dir): # Fig. 4: Spearman rank correlation heatmaps for ALL, DJF, and JJA
    rows=[(p, g) for p in CORR_POLLS for g in cfg.GROUPS]
    panels=[("ALL", "All seasons"), ("DJF", "Winter (DJF)"), ("JJA", "Summer (JJA)")]
    fig, axes=plt.subplots(1, 3, figsize=(DOUBLE_COL, 2.3), sharey=True)
    for ax, (season, title) in zip(axes, panels):
        sub=corr[corr["season"]==season].set_index(["pollutant", "group", "driver"])
        mat=np.array([[sub.loc[(p, g, d), "spearman_r"] for d in CORR_DRIVERS] for p, g in rows])
        sig=np.array([[sub.loc[(p, g, d), "significant_bonferroni"] for d in CORR_DRIVERS] for p, g in rows])
        im=ax.imshow(mat, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                ax.text(j, i, f"{mat[i, j]:+.2f}{'*' if sig[i, j] else ''}", ha="center", va="center", fontsize=6, color="white" if abs(mat[i, j])>0.55 else "black")
        ax.set_xticks(range(len(CORR_DRIVERS)))
        ax.set_xticklabels(CORR_DRIVERS)
        ax.set_title(title)
        ax.spines[:].set_visible(False)
    axes[0].set_yticks(range(len(rows)))
    axes[0].set_yticklabels([f"{p} ({g[0].upper()})" for p, g in rows])
    fig.tight_layout()
    fig.colorbar(im, ax=axes, fraction=0.02, pad=0.01).set_label(r"Spearman $\rho$")
    save_fig(fig, fig_dir, "fig4_correlation_heatmap")