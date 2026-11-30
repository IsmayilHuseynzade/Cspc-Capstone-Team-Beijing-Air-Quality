# Shared configuration for the Beijing urban vs. suburban air-quality pipeline.
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent
DATA_DIR=ROOT/"data"
RESULTS_DIR=ROOT/"results"
INTER_DIR=RESULTS_DIR/"intermediate"
TABLES_DIR=RESULTS_DIR/"tables"
FIGURES_DIR=RESULTS_DIR/"figures"

NA_TOKENS=["NA"]
URBAN=["Aotizhongxin", "Dongsi", "Guanyuan", "Gucheng", "Nongzhanguan", "Tiantan", "Wanliu", "Wanshouxigong"]
SUBURBAN=["Changping", "Dingling", "Huairou", "Shunyi"]
STATION_GROUP={**{s: "urban" for s in URBAN}, **{s: "suburban" for s in SUBURBAN}}
GROUPS=["urban", "suburban"]

COLUMNS=["No", "year", "month", "day", "hour", "PM2.5", "PM10", "SO2", "NO2", "CO", "O3", "TEMP", "PRES", "DEWP", "RAIN", "wd", "WSPM", "station"]
POLLUTANTS=["PM2.5", "PM10", "SO2", "NO2", "CO", "O3"]
METEO=["TEMP", "PRES", "DEWP", "RAIN", "WSPM"]
NUMERIC_COLS=POLLUTANTS+METEO
UNITS={**{p: "µg/m³" for p in POLLUTANTS}, "TEMP": "°C", "PRES": "hPa", "DEWP": "°C", "RAIN": "mm", "WSPM": "m/s"}

MIN_HOURS=18        # minimum valid hourly readings per calendar day (75%)
METEO_INTERP_H=3    # max consecutive interior missing hours to interpolate in meteo
MIN_STATION_FRAC=0.5

PERIOD_DAYS=365.25
T0="2013-03-01"
SEASONS={12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA", 8: "JJA", 9: "SON", 10: "SON", 11: "SON"}
SEASON_ORDER=["DJF", "MAM", "JJA", "SON"]
CORR_SEASONS=["ALL", "DJF", "JJA"]
SEED=20130301
N_BOOT=5000
BLOCK_DAYS=7
ALPHA=0.05