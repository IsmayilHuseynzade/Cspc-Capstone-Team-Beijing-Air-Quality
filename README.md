# Urban vs. Suburban PM2.5 and O3 in Beijing (2013–2017)

**Course:** Computer Science for Physics and Chemistry — UFAZ Capstone Project
**Repository:** [<https://github.com/IsmayilHuseynzade/Cspc-Capstone-Team-Beijing>](https://github.com/IsmayilHuseynzade/Cspc-Capstone-Team-Beijing-Air-Quality)

## Dataset

* **Source:** Beijing Multi-Site Air-Quality Data Set (PRSA, 2013–2017), UCI ML Repository: <https://archive.ics.uci.edu/dataset/501/beijing+multi+site+air+quality+data>
* **Citation:** S. Zhang *et al.*, "Cautionary Tales on Air-Quality Improvement in Beijing," *Proc. R. Soc. A*, vol. 473, no. 2205, 20170457, 2017.
* **Size:** 12 CSV files in [`data/`](data/), each with 35,064 hourly rows (`2013-03-01 00:00` to `2017-02-28 23:00`; **420,768 rows** total), committed for offline reproducibility.
* **Variables:** `year, month, day, hour`; six pollutants (`PM2.5, PM10, SO2, NO2, CO, O3` in $\mu\mathrm{g\,m^{-3}}$); five meteorological variables (`TEMP` °C, `PRES` hPa, `DEWP` °C, `RAIN` mm, `WSPM` $\mathrm{m\,s^{-1}}$), wind direction `wd`, and `station`. Missing entries are encoded as `NA` ($1.56\%$ of numeric cells).