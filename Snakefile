# Snakemake pipeline: raw PRSA CSVs in data/ -> figures, tables, and metrics_summary.csv.
import sys
from pathlib import Path

RAW_FILES=sorted(str(p) for p in Path("data").glob("*.csv"))
FIGURES=["fig1_station_distributions", "fig2_seasonal_differences", "fig3_seasonal_fit", "fig4_correlation_heatmap"]
TEX_TABLES=["tab_group_comparison", "tab_seasonal_fit", "tab_normality"]

rule all:
    input:
        expand("results/figures/{fig}.{ext}", fig=FIGURES, ext=["pdf", "png"]),
        expand("results/tables/{tab}.tex", tab=TEX_TABLES),
        "results/metrics_summary.csv",
        "results/tables/summary_statistics.csv",
        "results/tables/missing_values.csv",
        "results/tables/dataset_overview.csv",
        "results/tables/normality_tests.csv",
        "results/tables/group_comparison_tests.csv",
        "results/tables/seasonal_fit_params.csv",
        "results/tables/correlations.csv",

rule clean_data:
    input:
        raw=RAW_FILES,
        script="src/clean_data.py",
        config="src/config.py",
    output:
        daily="results/intermediate/daily_station_means.csv",
        missing="results/tables/missing_values.csv",
        summary="results/tables/summary_statistics.csv",
        overview="results/tables/dataset_overview.csv",
    shell:
        '"{sys.executable}" {input.script}'

rule analyze_data:
    input:
        daily="results/intermediate/daily_station_means.csv",
        script="src/analyze_data.py",
        config="src/config.py",
    output:
        curves="results/intermediate/seasonal_fit_curves.csv",
        normality="results/tables/normality_tests.csv",
        tests="results/tables/group_comparison_tests.csv",
        params="results/tables/seasonal_fit_params.csv",
        corr="results/tables/correlations.csv",
    shell:
        '"{sys.executable}" {input.script}'

rule plot_results:
    input:
        station_daily="results/intermediate/daily_station_means.csv",
        curves="results/intermediate/seasonal_fit_curves.csv",
        overview="results/tables/dataset_overview.csv",
        summary="results/tables/summary_statistics.csv",
        normality="results/tables/normality_tests.csv",
        tests="results/tables/group_comparison_tests.csv",
        params="results/tables/seasonal_fit_params.csv",
        corr="results/tables/correlations.csv",
        script="src/plot_results.py",
        config="src/config.py",
    output:
        expand("results/figures/{fig}.{ext}", fig=FIGURES, ext=["pdf", "png"]),
        expand("results/tables/{tab}.tex", tab=TEX_TABLES),
        metrics="results/metrics_summary.csv",
    shell:
        '"{sys.executable}" {input.script}'
