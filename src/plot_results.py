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

def fmt_p(p): # format p-value for LaTeX scientific notation with 1e-300 floor
    if not np.isfinite(p):
        return "--"
    if p<1e-300:
        return r"$<10^{-300}$"
    if p>=0.001:
        return f"${p:.3f}$"
    m, e=f"{p:.1e}".split("e")
    return rf"${m}\times10^{{{int(e)}}}$"

def write_tex(path, lines): # write LaTeX booktabs table lines to disk
    path.write_text("\n".join(lines)+"\n", encoding="utf-8")

def tab_comparison(tests, tab_dir): # write Table 2: four-year urban vs. suburban daily comparison
    names={"PM2.5": r"PM$_{2.5}$ ($\mu$g\,m$^{-3}$)", "NO2": r"NO$_2$ ($\mu$g\,m$^{-3}$)", "O3": r"O$_3$ ($\mu$g\,m$^{-3}$)", "OX_ppb": r"O$_x$ (ppb)"}
    lines=[r"\begin{tabular}{@{}lrrrrr@{}}", r"\toprule", r"Variable & Urban & Suburban & $\Delta$ [95\% CI] & $p_{\mathrm{MWU}}$ & $p_{\mathrm{Wil}}$ \\", r"\midrule"]
    for v, lbl in names.items():
        r=tests[(tests["variable"]==v)&(tests["season"]=="ALL")].iloc[0]
        lines.append(f"{lbl} & ${r['mean_urban']:.1f}\\pm{r['std_urban']:.1f}$ & ${r['mean_suburban']:.1f}\\pm{r['std_suburban']:.1f}$ & ${r['mean_diff']:+.1f}$ [{r['diff_ci_low']:+.1f}, {r['diff_ci_high']:+.1f}] & {fmt_p(r['mannwhitney_p'])} & {fmt_p(r['wilcoxon_p'])} \\\\")
    write_tex(tab_dir/"tab_group_comparison.tex", lines+[r"\bottomrule", r"\end{tabular}"])

def tab_seasonal(params, tab_dir): # write Table 3: sinusoidal fit parameters and daily/monthly R^2
    lines=[r"\begin{tabular}{@{}llrrrrr@{}}", r"\toprule", r"Var. & Group & $A$ & Peak & $b$ (yr$^{-1}$) & $R^2_{\mathrm{d}}$ & $R^2_{\mathrm{m}}$ \\", r"\midrule"]
    grp, mon=params[params["level"]=="group"], params[params["level"]=="group_monthly"]
    for v, tex in (("PM2.5", r"PM$_{2.5}$"), ("O3", r"O$_3$")):
        for g in cfg.GROUPS:
            r=grp[(grp["variable"]==v)&(grp["group"]==g)].iloc[0]
            m=mon[(mon["variable"]==v)&(mon["group"]==g)].iloc[0]
            lines.append(f"{tex} & {g} & ${r['amplitude']:.1f}\\pm{r['amplitude_err']:.1f}$ & {r['peak_date']}\\,($\\pm{r['peak_doy_err']:.0f}$\\,d) & ${r['trend_per_year']:+.1f}\\pm{r['trend_per_year_err']:.1f}$ & {r['r2']:.2f} & {m['r2']:.2f} \\\\")
    write_tex(tab_dir/"tab_seasonal_fit.tex", lines+[r"\bottomrule", r"\end{tabular}"])

def tab_normality(norm, tab_dir): # write Table 1: Shapiro-Wilk W and p for raw and log daily series
    lines=[r"\begin{tabular}{@{}llrrrr@{}}", r"\toprule", r"Var. & Group & $W_{\mathrm{raw}}$ & $p_{\mathrm{raw}}$ & $W_{\log}$ & $p_{\log}$ \\", r"\midrule"]
    for v, tex in (("PM2.5", r"PM$_{2.5}$"), ("O3", r"O$_3$")):
        for g in cfg.GROUPS:
            s=norm[(norm["variable"]==v)&(norm["group"]==g)].set_index("transform")
            lines.append(f"{tex} & {g} & {s.loc['raw', 'W']:.3f} & {fmt_p(s.loc['raw', 'p_value'])} & {s.loc['log', 'W']:.3f} & {fmt_p(s.loc['log', 'p_value'])} \\\\")
    write_tex(tab_dir/"tab_normality.tex", lines+[r"\bottomrule", r"\end{tabular}"])

def build_metrics(overview, summary, norm, tests, params, corr): # consolidate all paper metrics into one long CSV
    rows=[]
    def add(cat, metric, val, g="", v="", s="", unc=np.nan, p=np.nan, note=""): # append one normalized metric record
        rows.append({"category": cat, "group": g, "variable": v, "season": s, "metric": metric, "value": val, "uncertainty": unc, "p_value": p, "note": note})
    for _, r in overview.iterrows():
        add("dataset", r["quantity"], r["value"])
    for _, r in summary[summary["level"].isin(["group", "all"])].iterrows():
        add("hourly_summary", "mean", r["mean"], r["name"], r["variable"], unc=r["std"], note=f"std; n={r['n']}")
        add("hourly_summary", "median", r["median"], r["name"], r["variable"])
    for _, r in norm.iterrows():
        add("normality", f"shapiro_W_{r['transform']}", r["W"], r["group"], r["variable"], p=r["p_value"], note=f"n={r['n']}")
    for _, r in tests.iterrows():
        add("group_test", "mean_urban", r["mean_urban"], "urban", r["variable"], r["season"], unc=r["std_urban"], note="std")
        add("group_test", "mean_suburban", r["mean_suburban"], "suburban", r["variable"], r["season"], unc=r["std_suburban"], note="std")
        add("group_test", "mean_diff_urban_minus_suburban", r["mean_diff"], "", r["variable"], r["season"], unc=r["diff_se_boot"], p=r["wilcoxon_p"], note=f"95% CI [{r['diff_ci_low']:.3f}, {r['diff_ci_high']:.3f}]; Wilcoxon ({r['alternative']}); n={r['n_days']}")
        add("group_test", "rel_diff_pct", r["rel_diff_pct"], "", r["variable"], r["season"])
        add("group_test", "mannwhitney_U", r["mannwhitney_U"], "", r["variable"], r["season"], p=r["mannwhitney_p"], note=r["alternative"])
    for _, r in params.iterrows():
        cat="seasonal_fit_daily" if r["level"]=="group" else "seasonal_fit_monthly"
        for m in ("c0", "trend_per_year", "amplitude", "phase", "peak_doy"):
            add(cat, m, r[m], r["group"], r["variable"], unc=r[f"{m}_err"], note=f"peak {r['peak_date']}" if m=="peak_doy" else "")
        add(cat, "r2", r["r2"], r["group"], r["variable"])
        add(cat, "rmse", r["rmse"], r["group"], r["variable"])
    for _, r in corr.iterrows():
        add("correlation", f"spearman_{r['driver']}", r["spearman_r"], r["group"], r["pollutant"], r["season"], p=r["spearman_p"], note=f"n={r['n']}")
    return pd.DataFrame(rows)


def main(argv=None): # CLI entry point: render all 4 figures and 3 LaTeX tables
    p=argparse.ArgumentParser(description="Generate figures and LaTeX tables.")
    p.add_argument("--results-dir", type=Path, default=cfg.RESULTS_DIR)
    args=p.parse_args(argv)
    inter, tabs, figs=args.results_dir/"intermediate", args.results_dir/"tables", args.results_dir/"figures"
    figs.mkdir(parents=True, exist_ok=True)
    st_daily=pd.read_csv(inter/"daily_station_means.csv", parse_dates=["date"])
    curves=pd.read_csv(inter/"seasonal_fit_curves.csv", parse_dates=["date"])
    overview=pd.read_csv(tabs/"dataset_overview.csv")
    summary=pd.read_csv(tabs/"summary_statistics.csv")
    norm=pd.read_csv(tabs/"normality_tests.csv")
    tests=pd.read_csv(tabs/"group_comparison_tests.csv")
    params=pd.read_csv(tabs/"seasonal_fit_params.csv")
    corr=pd.read_csv(tabs/"correlations.csv")
    plot_station_box(st_daily, figs)
    plot_seasonal_diffs(tests, figs)
    plot_seasonal_fit(curves, params, figs)
    plot_corr_heatmap(corr, figs)
    tab_comparison(tests, tabs)
    tab_seasonal(params, tabs)
    tab_normality(norm, tabs)
    build_metrics(overview, summary, norm, tests, params, corr).to_csv(args.results_dir/"metrics_summary.csv", index=False)
    print(f"[plot] wrote 4 figures to {figs}, 3 LaTeX tables, and metrics_summary.csv")

if __name__=="__main__":
    main()    