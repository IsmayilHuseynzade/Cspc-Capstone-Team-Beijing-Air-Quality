# Urban vs. Suburban PM2.5 and O3 in Beijing (2013–2017)

**Course:** Computer Science for Physics and Chemistry — UFAZ Capstone Project
**Repository:** <https://github.com/IsmayilHuseynzade/Cspc-Capstone-Team-Beijing-Air-Quality>

## Overview

Reproducible study comparing fine particulate matter ($\mathrm{PM}_{2.5}$) and surface ozone ($\mathrm{O}_3$) between Beijing's **eight urban monitoring sites** (*Aotizhongxin, Dongsi, Guanyuan, Gucheng, Nongzhanguan, Tiantan, Wanliu, Wanshouxigong*) and **four suburban/background sites** (*Changping, Dingling, Huairou, Shunyi*) over 1 March 2013 – 28 February 2017.

Using core course methods (Shapiro–Wilk normality tests, Mann–Whitney U and paired Wilcoxon tests, moving-block bootstrap confidence intervals, non-linear least-squares sinusoidal curve fitting, and Spearman rank correlations), we test four hypotheses:

1. **Urban $\mathrm{PM}_{2.5}$ excess** — daily urban $\mathrm{PM}_{2.5}$ exceeds suburban levels by $+12.4\;\mu\mathrm{g\,m^{-3}}$ ($+17.4\%$, Wilcoxon $p = 2.2\times10^{-137}$).
2. **Urban $\mathrm{O}_3$ deficit (NO titration)** — daily urban $\mathrm{O}_3$ is lower by $-5.2\;\mu\mathrm{g\,m^{-3}}$ ($-8.5\%$, $p = 8.3\times10^{-72}$) alongside $+20.5\;\mu\mathrm{g\,m^{-3}}$ higher urban $\mathrm{NO}_2$, while total oxidant $\mathrm{O}_x = \mathrm{O}_3 + \mathrm{NO}_2$ remains $+8.3\;\mathrm{ppb}$ higher in the city.
3. **Anti-phased seasonal cycles** — sinusoidal fits peak on **17 June $\pm$ 1 d** for $\mathrm{O}_3$ ($R^2 = 0.61$ daily, $0.93$ monthly) versus **late December / early January** for $\mathrm{PM}_{2.5}$, with opposing trends ($\approx -3.4$ to $-3.7$ vs. $+3.5\;\mu\mathrm{g\,m^{-3}\,yr^{-1}}$ in the city).
4. **Meteorological coupling** — winter $\mathrm{PM}_{2.5}$ tracks low wind speed (Spearman $\rho = -0.73$) and high dew point ($\rho = +0.76$); year-round $\mathrm{O}_3$ tracks air temperature ($\rho = +0.74$).

## Dataset

* **Source:** Beijing Multi-Site Air-Quality Data Set (PRSA, 2013–2017), UCI ML Repository: <https://archive.ics.uci.edu/dataset/501/beijing+multi+site+air+quality+data>
* **Citation:** S. Zhang *et al.*, "Cautionary Tales on Air-Quality Improvement in Beijing," *Proc. R. Soc. A*, vol. 473, no. 2205, 20170457, 2017.
* **Size:** 12 CSV files in [`data/`](data/), each with 35,064 hourly rows (`2013-03-01 00:00` to `2017-02-28 23:00`; **420,768 rows** total), committed for offline reproducibility.
* **Variables:** `year, month, day, hour`; six pollutants (`PM2.5, PM10, SO2, NO2, CO, O3` in $\mu\mathrm{g\,m^{-3}}$); five meteorological variables (`TEMP` °C, `PRES` hPa, `DEWP` °C, `RAIN` mm, `WSPM` $\mathrm{m\,s^{-1}}$), wind direction `wd`, and `station`. Missing entries are encoded as `NA` ($1.56\%$ of numeric cells).

## Repository Layout

```text
Cspc-Capstone-Team-Beijing/
├── README.md                  project documentation
├── environment.yml            pinned conda environment
├── Snakefile                  end-to-end Snakemake pipeline
├── LICENSE                    MIT licence for code (data: CC BY 4.0)
├── .gitignore
├── data/                      12 raw PRSA station CSV files
├── src/
│   ├── config.py              paths, station groups, units, constants
│   ├── clean_data.py          stage 1: load, clean, QC tables, daily station means
│   ├── analyze_data.py        stage 2: Shapiro-Wilk, MWU/Wilcoxon, bootstrap, curve_fit, Spearman
│   └── plot_results.py        stage 3: fig1..fig4, LaTeX tables, metrics_summary.csv
├── tests/
│   ├── conftest.py
│   └── test_analysis.py       15 pytest unit & integration tests
├── results/
│   ├── figures/               fig1..fig4 (.pdf and .png)
│   ├── tables/                CSV tables + booktabs .tex tables for the paper
│   └── metrics_summary.csv    consolidated numerical summary
├── paper/
│   └── main.tex               LaTeX source of the paper (acmart sigconf)
└── references/                project handout and original paper template
```

## Setup and Reproduction

### 1. Create and activate the conda environment

Dependencies are pinned in [`environment.yml`](environment.yml) (`python=3.11.9`, `numpy=1.26.4`, `scipy=1.13.1`, `pandas=2.2.2`, `matplotlib=3.8.4`, `pytest=8.2.2`, `snakemake-minimal=8.16.0`):

```bash
conda env create -f environment.yml
conda activate cspc-beijing-aq
```

### 2. Run the tests

```bash
pytest -v
```

### 3. Reproduce all tables and figures

```bash
snakemake --cores 1
```

Runs `src/clean_data.py` → `src/analyze_data.py` → `src/plot_results.py`, generating `results/figures/fig1..fig4.{pdf,png}`, `results/tables/`, and `results/metrics_summary.csv`. To force a full rebuild:

```bash
snakemake --cores 1 --forceall
```

### 4. Compile the paper

```bash
cd paper && pdflatex main.tex && pdflatex main.tex
```

## Team Contributions

| Team Member | Specialty | Main Contributions |
|---|---|---|
| Ismayil Huseynzade | Petroleum Engineering | Project lead, research design, pipeline integration (`src/clean_data.py`, `src/analyze_data.py`), manuscript coordination |
| Yusif Mammadzada | Geoscience | Meteorological correlation analysis, physical/chemical interpretation ($\mathrm{NO}$ titration, $\mathrm{O}_x$), Related Work & Discussion |
| Abdul Nasirov | Computer Science | Repository architecture, Snakemake workflow (`Snakefile`), conda environment pinning (`environment.yml`) |
| Omar Najafov | Computer Science | Seasonal sinusoidal curve fitting (`scipy.optimize.curve_fit`), initial-guess solver, Methods section |
| Rafig Hasanli | Computer Science | Matplotlib visualisations (`src/plot_results.py`), `booktabs` LaTeX tables, Results section, manuscript formatting |
| Tamerlan Mirzazada | Computer Science | Statistical testing (`shapiro`, Mann–Whitney, Wilcoxon, block bootstrap), `pytest` suite (`tests/test_analysis.py`), Data section |

## License

Source code is released under the [MIT License](LICENSE). The PRSA dataset in `data/` was collected by the Beijing Municipal Environmental Monitoring Center and the China Meteorological Administration and is distributed via UCI under CC BY 4.0.