#!/usr/bin/env python3
"""
OCEAN STATION
One file that pulls live ocean, tide, current, atmosphere and radar data into a single
SQLite database, and keeps every raw download in a dated archive.

SOURCES
  NOAA NDBC buoys .......... wave height, period, direction, wind, pressure, full wave spectrum
  NOAA CO-OPS tide gauges .. measured and predicted water level, high/low tides
  NOAA CO-OPS currents ..... live current meters and tidal current predictions at inlets and bays
  HF radar (Doppler) ....... hourly surface current map of the whole coast, from shore radars
  Jet stream ............... upper-air winds at 250 and 300 hPa from the GFS model (Open-Meteo)
  NEXRAD (Doppler) ......... national weather radar composite, plus optional raw radar volumes
  NASA ..................... ICESat-2 lidar and SWOT satellite passes over the area
  Moon ..................... phase, distance, pull, calculated locally
  USGS earthquakes ......... every quake worldwide M4.5+, and M2.5+ in the area, within minutes
  NOAA DART buoys .......... deep-ocean seafloor pressure sensors built to catch tsunamis
  EarthScope seismometers .. hourly ground-noise spectra: the hum ocean waves put into the rock

BUILT ON TOP
  Swell forecast ........... predicts what reaches each buoy from what passed the others,
                             then grades itself against what arrived and against doing nothing
  Tsunami chain ............ quake -> predicted vs actual arrival at DART buoys and tide gauges
  Seismic hum vs waves ..... does inland ground hum track offshore swell, at double frequency?

SETUP
  Python 3.10+, numpy 2.0+    pip install pandas numpy requests pillow
  Optional, for NASA downloads: free token at https://urs.earthdata.nasa.gov
      export EARTHDATA_TOKEN=...

COMMANDS
  python ocean_station.py live              run every feed on its own schedule, forever
  python ocean_station.py once              run every feed one time
  python ocean_station.py <feed>            run one feed: buoys tides currents hfradar jet radar
                                            tsunami seismic swell nasa conditions
  python ocean_station.py report            swell forecast skill, swell on the way, hum vs waves,
                                            big quakes, tsunami arrivals
  python ocean_station.py match --hours 1   buoy readings near each satellite pass
  python ocean_station.py status            row counts and latest time for every table
  python ocean_station.py pack --day 2026-11-10    bundle one day's raw archive into a .tar.gz
  python ocean_station.py selftest          offline test of every parser and calculation

Edit the CONFIG section below to change the area, stations and schedules.
Everything lands in ocean.db and archive/YYYY/MM/DD/<feed>/ next to this file.
"""
import argparse
import gzip
import json
import math
import os
import re
import sqlite3
import sys
import tarfile
import tempfile
import time as _time
import xml.etree.ElementTree as ET
from io import BytesIO, StringIO

import numpy as np
import pandas as pd
import requests

# =====================================================================================
# CONFIG
# =====================================================================================

HERE = os.path.dirname(os.path.abspath(__file__))
DB_PATH = os.environ.get("OCEAN_DB", os.path.join(HERE, "ocean.db"))
ARCHIVE_DIR = os.environ.get("OCEAN_ARCHIVE", os.path.join(HERE, "archive"))
ARCHIVE_RAW = True  # save every raw download, gzipped, under ARCHIVE_DIR

# Area of interest: west, south, east, north (degrees). Starter area: Cape Hatteras region.
BBOX = (-80.0, 30.0, -65.0, 42.0)

# NDBC buoys (https://www.ndbc.noaa.gov). A cluster, so swells can be followed buoy to buoy.
BUOYS = ["41001", "41002", "41004", "41008", "41025", "44014", "44025"]

# CO-OPS tide gauges (https://tidesandcurrents.noaa.gov). Each buoy pairs with the nearest.
TIDE_STATIONS = ["8651370", "8638610", "8656483", "8665530", "8670870", "8531680"]
TIDE_DATUM = "MLLW"

# Current stations are found automatically inside BBOX. Cap how many get pulled per run.
MAX_CURRENT_METERS = 12
MAX_CURRENT_PREDICTION_STATIONS = 12
CURRENT_PAIR_MAX_KM = 40  # a tide gauge only uses a current station this close

# Ebb direction (degrees, direction the outgoing current flows toward) per tide gauge.
# Used only when no current station is close enough. Otherwise assumed gauge -> buoy (seaward).
EBB_DIRECTION = {}
SURGE_ALERT_M = 0.30
OPPOSED_ANGLE_DEG = 120

# HF radar surface currents on NOAA CoastWatch ERDDAP. ucsdHfrE6 = East Coast and Gulf, 6 km, hourly.
# West Coast: ucsdHfrW6. Hawaii: ucsdHfrH6. Alaska: ucsdHfrA6 (check coverage on ERDDAP).
ERDDAP = "https://coastwatch.pfeg.noaa.gov/erddap/griddap"
HFR_DATASET = "ucsdHfrE6"
HFR_STRIDE = 3   # take every 3rd grid point (about 17 km). 1 = full 6 km grid, 9x the data.
HFR_HOURS = 6    # hours of history pulled each run, so gaps fill in

# Jet stream grid (wider than BBOX: storms are steered from far upstream)
JET_BBOX = (-110.0, 20.0, -40.0, 60.0)
JET_STEP_DEG = 5.0
JET_LEVELS_HPA = [250, 300]
JET_MIN_MS = 30.0   # winds this fast or faster count as jet stream
OPEN_METEO = "https://api.open-meteo.com/v1/gfs"

# NEXRAD national composite from Iowa Environmental Mesonet: base reflectivity, every 5 min.
RADAR_PNG = "https://mesonet.agron.iastate.edu/data/gis/images/4326/USCOMP/n0q_0.png"
RADAR_WLD = "https://mesonet.agron.iastate.edu/data/gis/images/4326/USCOMP/n0q_0.wld"
RADAR_DBZ_SCALE, RADAR_DBZ_OFFSET = 0.5, -32.0   # dBZ = pixel * scale + offset; pixel 0 = no data
RADAR_ARCHIVE_EVERY_MIN = 30   # radar stats are stored every run; the image itself every 30 minutes
# Raw radar volumes (Level II) from the NOAA open data bucket. About 10 MB each, every 5 minutes
# per radar, so this is off by default. Decoding needs Py-ART (pip install arm_pyart).
NEXRAD_LEVEL2 = False
NEXRAD_BUCKET = "https://unidata-nexrad-level2.s3.amazonaws.com"
NEXRAD_RADARS = ["KMHX", "KAKQ", "KLTX", "KDOX"]

# NASA satellite products. Confirm short names at https://search.earthdata.nasa.gov
CMR_URL = "https://cmr.earthdata.nasa.gov/search/granules.json"
EARTHDATA_TOKEN = os.environ.get("EARTHDATA_TOKEN")
NASA_PRODUCTS = {
    "ATL12": "ICESat-2 lidar, ocean surface height",
    "ATL03": "ICESat-2 lidar, raw photons (shallow water)",
    "SWOT_L2_LR_SSH_2.0": "SWOT wide swath sea surface height",
}
NASA_DOWNLOAD = False

# Earthquakes (USGS) and tsunami chain (DART deep-ocean pressure buoys + tide gauges)
USGS_EVENTS = "https://earthquake.usgs.gov/fdsnws/event/1/query"
QUAKE_MIN_MAG_WORLD = 4.5      # worldwide
QUAKE_MIN_MAG_AREA = 2.5       # inside BBOX
QUAKE_DAYS = 7
TSUNAMI_MIN_MAG = 6.5          # quakes this big and this shallow get an arrival watch
TSUNAMI_MAX_DEPTH_KM = 100
TSUNAMI_MAX_KM = 15000
DART_RESIDUAL_M = 0.03         # DART buoys trigger themselves at 3 cm; same threshold here
GAUGE_RESIDUAL_M = 0.10
DEEP_OCEAN_M = 4000            # assumed ocean depth along the path when predicting arrival

# Seismic hum (microseism): hourly ground-noise spectra from EarthScope MUSTANG
FDSN_STATION = "https://service.iris.edu/fdsnws/station/1/query"
MUSTANG_PSD = "https://service.iris.edu/mustang/noise-psd/1/query"
SEISMIC_NETWORKS = "IU,US,N4"
SEISMIC_CHANNEL = "BHZ"
SEISMIC_STATIONS_MAX = 6
SEISMIC_MAX_KM = 400           # from the nearest buoy
SEISMIC_DAYS = 4               # spectra post with about a day's delay, so look back a few days
PRIMARY_BAND_HZ = (0.05, 0.10)     # hum at the same frequency as the swell (waves hitting the shore)
SECONDARY_BAND_HZ = (0.10, 0.35)   # hum at double the swell frequency (opposing waves at sea)

# Swell forecast: buoy to buoy
SWELL_MAX_FREQ_HZ = 0.15       # periods longer than about 6.7 s count as swell
SWELL_MAX_ANGLE_DEG = 45       # swell must be heading within this angle of the next buoy
SWELL_MATCH_MIN = 45
SWELL_DAYS = 7

# How often each feed runs in live mode (minutes). Sources update at roughly these rates.
SCHEDULE = {
    "radar": 10, "tsunami": 15, "currents": 30, "buoys": 30, "conditions": 30,
    "tides": 60, "hfradar": 60, "swell": 60, "jet": 180, "seismic": 360, "nasa": 720,
}

USER_AGENT = "ocean-station/1.0 (personal research)"
HTTP_TIMEOUT, HTTP_RETRIES = 45, 3

# =====================================================================================
# PLUMBING: HTTP, archive, database
# =====================================================================================


def http_get(url, params=None, headers=None, archive=None):
    """GET with retries. archive=(feed, name, ext) saves the raw body. Returns Response or None on 404."""
    h = {"User-Agent": USER_AGENT, **(headers or {})}
    last = None
    for attempt in range(HTTP_RETRIES):
        try:
            r = requests.get(url, params=params, headers=h, timeout=HTTP_TIMEOUT)
            if r.status_code == 404:
                return None
            r.raise_for_status()
            if archive and ARCHIVE_RAW:
                if len(archive) > 3 and archive[3] == "delta":
                    archive_save_delta(*archive[:3], r.text)
                else:
                    archive_save(*archive, r.content)
            return r
        except requests.RequestException as e:
            last = e
            _time.sleep(2 ** attempt)
    raise RuntimeError(f"GET failed after {HTTP_RETRIES} tries: {url} ({last})")


def archive_save(feed, name, ext, content, when=None):
    when = when or pd.Timestamp.now(tz="UTC")
    d = os.path.join(ARCHIVE_DIR, when.strftime("%Y/%m/%d"), feed)
    os.makedirs(d, exist_ok=True)
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
    path = os.path.join(d, f"{safe}_{when:%H%M%S}.{ext}.gz")
    with gzip.open(path, "wb") as fh:
        fh.write(content if isinstance(content, bytes) else content.encode())
    return path


def archive_save_delta(feed, name, ext, text, when=None):
    """For NOAA files that repeat weeks of history on every download: archive only the lines
    that weren't in the previous download (plus the header). One copy of the last download is
    kept under archive/_last/ to compare against. Returns the path, or None if nothing was new."""
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
    last_dir = os.path.join(ARCHIVE_DIR, "_last", feed)
    os.makedirs(last_dir, exist_ok=True)
    last_path = os.path.join(last_dir, f"{safe}.{ext}")
    prev = set()
    if os.path.exists(last_path):
        with open(last_path, encoding="utf-8", errors="replace") as fh:
            prev = set(fh.read().splitlines())
    lines = text.splitlines()
    header = [l for l in lines if l.startswith("#")]
    new = [l for l in lines if l.strip() and not l.startswith("#") and l not in prev]
    with open(last_path + ".tmp", "w", encoding="utf-8") as fh:
        fh.write(text)
    os.replace(last_path + ".tmp", last_path)
    if not new:
        return None
    return archive_save(feed, name, ext, "\n".join(header + new) + "\n", when=when)


def archive_size_mb():
    total = 0
    for root, _, files in os.walk(ARCHIVE_DIR):
        total += sum(os.path.getsize(os.path.join(root, f)) for f in files)
    return total / 1e6


def archive_pack(day):
    day = pd.Timestamp(day)
    src = os.path.join(ARCHIVE_DIR, day.strftime("%Y/%m/%d"))
    if not os.path.isdir(src):
        raise SystemExit(f"Nothing archived for {day:%Y-%m-%d}")
    out = os.path.join(ARCHIVE_DIR, f"ocean_{day:%Y%m%d}.tar.gz")
    with tarfile.open(out, "w:gz") as tar:
        tar.add(src, arcname=day.strftime("%Y-%m-%d"))
    return out


SCHEMA = """
CREATE TABLE IF NOT EXISTS stations (station_id TEXT PRIMARY KEY, name TEXT, lat REAL, lon REAL,
    owner TEXT, type TEXT, has_met INTEGER);
CREATE TABLE IF NOT EXISTS met_obs (station_id TEXT, time TEXT,
    wind_dir_deg REAL, wind_speed_ms REAL, gust_ms REAL, wave_height_m REAL, dominant_period_s REAL,
    avg_period_s REAL, wave_dir_deg REAL, pressure_hpa REAL, air_temp_c REAL, water_temp_c REAL,
    dewpoint_c REAL, visibility_nmi REAL, pressure_tendency_hpa REAL, tide_ft REAL,
    PRIMARY KEY (station_id, time));
CREATE TABLE IF NOT EXISTS spectra (station_id TEXT, time TEXT, freq_hz REAL, energy_m2_hz REAL,
    mean_dir_deg REAL, sep_freq_hz REAL, PRIMARY KEY (station_id, time, freq_hz));
CREATE TABLE IF NOT EXISTS spectrum_summary (station_id TEXT, time TEXT, hm0_m REAL,
    peak_period_s REAL, mean_period_s REAL, peak_dir_deg REAL, PRIMARY KEY (station_id, time));

CREATE TABLE IF NOT EXISTS tide_stations (tide_station_id TEXT PRIMARY KEY, name TEXT, lat REAL, lon REAL);
CREATE TABLE IF NOT EXISTS water_levels (tide_station_id TEXT, time TEXT, predicted_m REAL,
    observed_m REAL, PRIMARY KEY (tide_station_id, time));
CREATE TABLE IF NOT EXISTS tide_high_low (tide_station_id TEXT, time TEXT, predicted_m REAL,
    hi_lo TEXT, PRIMARY KEY (tide_station_id, time));

CREATE TABLE IF NOT EXISTS current_stations (current_station_id TEXT, kind TEXT, name TEXT,
    lat REAL, lon REAL, PRIMARY KEY (current_station_id, kind));
CREATE TABLE IF NOT EXISTS currents_obs (current_station_id TEXT, time TEXT, bin INTEGER,
    speed_cms REAL, dir_deg REAL, PRIMARY KEY (current_station_id, time, bin));
CREATE TABLE IF NOT EXISTS current_predictions (current_station_id TEXT, time TEXT, bin INTEGER,
    velocity_major_cms REAL, flood_dir_deg REAL, ebb_dir_deg REAL, depth_m REAL,
    PRIMARY KEY (current_station_id, time, bin));

CREATE TABLE IF NOT EXISTS hf_currents (time TEXT, lat REAL, lon REAL, u_ms REAL, v_ms REAL,
    speed_ms REAL, toward_deg REAL, PRIMARY KEY (time, lat, lon));

CREATE TABLE IF NOT EXISTS jet_wind (time TEXT, level_hpa INTEGER, lat REAL, lon REAL,
    speed_ms REAL, from_deg REAL, PRIMARY KEY (time, level_hpa, lat, lon));
CREATE TABLE IF NOT EXISTS jet_summary (time TEXT, level_hpa INTEGER, max_speed_ms REAL,
    max_lat REAL, max_lon REAL, axis_lat_over_area REAL, jet_over_area INTEGER,
    PRIMARY KEY (time, level_hpa));

CREATE TABLE IF NOT EXISTS radar_composite (time TEXT PRIMARY KEY, max_dbz REAL,
    frac_ge_20 REAL, frac_ge_35 REAL, frac_ge_50 REAL, archived_png TEXT);
CREATE TABLE IF NOT EXISTS nexrad_files (radar TEXT, key TEXT PRIMARY KEY, time TEXT,
    size_mb REAL, local_path TEXT);

CREATE TABLE IF NOT EXISTS granules (granule_id TEXT PRIMARY KEY, product TEXT, title TEXT,
    time_start TEXT, time_end TEXT, bbox TEXT, data_url TEXT, size_mb REAL, local_path TEXT);

CREATE TABLE IF NOT EXISTS moon_hourly (time TEXT PRIMARY KEY, moon_phase_angle_deg REAL,
    moon_illumination REAL, moon_age_days REAL, moon_phase TEXT, moon_distance_km REAL,
    moon_declination_deg REAL, moon_pull_rel REAL, spring_tide INTEGER, neap_tide INTEGER,
    perigean INTEGER, king_tide_window INTEGER);

CREATE TABLE IF NOT EXISTS buoy_pairs (station_id TEXT PRIMARY KEY, tide_station_id TEXT,
    tide_distance_km REAL, current_station_id TEXT, current_distance_km REAL, ebb_dir_deg REAL);
CREATE TABLE IF NOT EXISTS conditions (station_id TEXT, time TEXT, tide_station_id TEXT,
    wave_height_m REAL, dominant_period_s REAL, wave_dir_deg REAL, observed_m REAL,
    predicted_m REAL, surge_m REAL, surge_alert INTEGER, tide_stage TEXT, current_phase TEXT,
    current_source TEXT, current_cms REAL, swell_vs_ebb_angle REAL, swell_vs_ebb INTEGER,
    hf_speed_ms REAL, hf_toward_deg REAL, jet_axis_lat REAL, jet_max_ms REAL,
    radar_max_dbz REAL, hum_secondary_db REAL, swell_forecast_m REAL, moon_phase TEXT, moon_illumination REAL, moon_distance_km REAL,
    moon_declination_deg REAL, moon_pull_rel REAL, spring_tide INTEGER, neap_tide INTEGER,
    king_tide_window INTEGER, PRIMARY KEY (station_id, time));

CREATE TABLE IF NOT EXISTS quakes (quake_id TEXT PRIMARY KEY, time TEXT, lat REAL, lon REAL,
    depth_km REAL, mag REAL, mag_type TEXT, place TEXT, usgs_tsunami_flag INTEGER, alert TEXT, url TEXT);
CREATE TABLE IF NOT EXISTS dart_stations (station_id TEXT PRIMARY KEY, name TEXT, lat REAL, lon REAL);
CREATE TABLE IF NOT EXISTS dart_obs (station_id TEXT, time TEXT, meas_type INTEGER, height_m REAL,
    residual_m REAL, PRIMARY KEY (station_id, time));
CREATE TABLE IF NOT EXISTS tsunami_watch (quake_id TEXT, station_id TEXT, kind TEXT, distance_km REAL,
    predicted_arrival TEXT, observed_arrival TEXT, peak_amp_m REAL, error_min REAL,
    event_mode INTEGER, PRIMARY KEY (quake_id, station_id));

CREATE TABLE IF NOT EXISTS seismic_stations (seis_id TEXT PRIMARY KEY, lat REAL, lon REAL,
    nearest_buoy TEXT, distance_km REAL);
CREATE TABLE IF NOT EXISTS seismic_psd (seis_id TEXT, time TEXT, freq_hz REAL, power_db REAL,
    PRIMARY KEY (seis_id, time, freq_hz));
CREATE TABLE IF NOT EXISTS seismic_hum (seis_id TEXT, time TEXT, primary_db REAL, secondary_db REAL,
    secondary_peak_hz REAL, PRIMARY KEY (seis_id, time));

CREATE TABLE IF NOT EXISTS swell_forecast (down_id TEXT, up_id TEXT, valid_time TEXT, lead_hr REAL,
    n_bins INTEGER, predicted_m REAL, observed_m REAL, persistence_m REAL,
    PRIMARY KEY (down_id, up_id, valid_time));
CREATE TABLE IF NOT EXISTS swell_skill (down_id TEXT, up_id TEXT, n INTEGER, bias_m REAL, mae_m REAL,
    r REAL, persistence_mae_m REAL, beats_persistence INTEGER, computed_at TEXT,
    PRIMARY KEY (down_id, up_id));

CREATE TABLE IF NOT EXISTS job_runs (job TEXT PRIMARY KEY, last_run TEXT, last_status TEXT);

CREATE INDEX IF NOT EXISTS ix_met_time ON met_obs(time);
CREATE INDEX IF NOT EXISTS ix_wl_time ON water_levels(time);
CREATE INDEX IF NOT EXISTS ix_hf_time ON hf_currents(time);
CREATE INDEX IF NOT EXISTS ix_cp_time ON current_predictions(time);
"""


def db_connect(path=DB_PATH):
    con = sqlite3.connect(path, timeout=60)
    con.execute("PRAGMA journal_mode=WAL")
    con.executescript(SCHEMA)
    return con


def _as_int_bool(v):
    return int(v) if isinstance(v, (bool, np.bool_)) else v


def upsert(con, table, df, replace=False):
    """Insert rows. replace=True overwrites matching keys; otherwise duplicates are skipped."""
    if df is None or len(df) == 0:
        return 0
    df = df.copy()
    for c in df.columns:
        if pd.api.types.is_datetime64_any_dtype(df[c]):
            df[c] = df[c].dt.strftime("%Y-%m-%dT%H:%M:%SZ")
        elif df[c].dtype == bool:
            df[c] = df[c].astype(int)
        elif df[c].dtype == object:
            df[c] = df[c].map(_as_int_bool)
    df = df.astype(object).where(df.notna(), None)
    cols = list(df.columns)
    verb = "INSERT OR REPLACE" if replace else "INSERT OR IGNORE"
    sql = f"{verb} INTO {table} ({','.join(cols)}) VALUES ({','.join('?' * len(cols))})"
    before = con.total_changes
    con.executemany(sql, df.itertuples(index=False, name=None))
    con.commit()
    return con.total_changes - before


def query(con, sql, params=()):
    return pd.read_sql_query(sql, con, params=params)


# =====================================================================================
# GEOMETRY
# =====================================================================================


def haversine_km(lat1, lon1, lat2, lon2):
    p = np.pi / 180
    a = (np.sin((lat2 - lat1) * p / 2) ** 2
         + np.cos(lat1 * p) * np.cos(lat2 * p) * np.sin((lon2 - lon1) * p / 2) ** 2)
    return 12742 * np.arcsin(np.sqrt(a))


def bearing_deg(lat1, lon1, lat2, lon2):
    p = np.pi / 180
    y = np.sin((lon2 - lon1) * p) * np.cos(lat2 * p)
    x = (np.cos(lat1 * p) * np.sin(lat2 * p)
         - np.sin(lat1 * p) * np.cos(lat2 * p) * np.cos((lon2 - lon1) * p))
    return (np.arctan2(y, x) / p) % 360


def _ns(s):
    """One time precision everywhere (pandas 3 can mix microseconds and nanoseconds)."""
    return pd.to_datetime(s, utc=True).astype("datetime64[ns, UTC]")


def angle_between(a, b):
    d = np.abs((np.asarray(a, float) - np.asarray(b, float)) % 360)
    return np.minimum(d, 360 - d)


def in_bbox(lat, lon, bbox=BBOX):
    w, s, e, n = bbox
    return (lat >= s) & (lat <= n) & (lon >= w) & (lon <= e)


# =====================================================================================
# BUOYS (NOAA NDBC)
# =====================================================================================

NDBC_BASE = "https://www.ndbc.noaa.gov/data/realtime2"
NDBC_STATIONS_XML = "https://www.ndbc.noaa.gov/activestations.xml"
MISSING = {"MM", "999", "999.0", "99.0", "99.00", "9999.0"}
MET_COLUMNS = {
    "WDIR": "wind_dir_deg", "WSPD": "wind_speed_ms", "GST": "gust_ms", "WVHT": "wave_height_m",
    "DPD": "dominant_period_s", "APD": "avg_period_s", "MWD": "wave_dir_deg",
    "PRES": "pressure_hpa", "ATMP": "air_temp_c", "WTMP": "water_temp_c", "DEWP": "dewpoint_c",
    "VIS": "visibility_nmi", "PTDY": "pressure_tendency_hpa", "TIDE": "tide_ft",
}
_SPEC_PAIR = re.compile(r"([-\d.]+)\s*\(\s*([\d.]+)\s*\)")


def parse_ndbc_stations(text):
    rows = []
    for s in ET.fromstring(text).iter("station"):
        a = s.attrib
        rows.append({"station_id": a.get("id", "").upper(), "name": a.get("name"),
                     "lat": float(a["lat"]) if a.get("lat") else None,
                     "lon": float(a["lon"]) if a.get("lon") else None,
                     "owner": a.get("owner"), "type": a.get("type"), "has_met": a.get("met") == "y"})
    return pd.DataFrame(rows)


def parse_met(text, station_id):
    lines = [l for l in text.splitlines() if l.strip()]
    if len(lines) < 3:
        return pd.DataFrame()
    header = lines[0].split()
    df = pd.read_csv(StringIO("\n".join(lines[2:])), sep=r"\s+", names=header, dtype=str)
    df = df.replace(list(MISSING), np.nan)
    t = pd.to_datetime(dict(year=df["#YY"].astype(int), month=df["MM"].astype(int),
                            day=df["DD"].astype(int), hour=df["hh"].astype(int),
                            minute=df["mm"].astype(int)), utc=True)
    out = pd.DataFrame({"station_id": station_id, "time": t})
    for raw, nice in MET_COLUMNS.items():
        out[nice] = pd.to_numeric(df[raw], errors="coerce") if raw in df else np.nan
    return out


def _parse_spectral(text, station_id, value_name):
    rows = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split()
        t = pd.Timestamp(year=int(parts[0]), month=int(parts[1]), day=int(parts[2]),
                         hour=int(parts[3]), minute=int(parts[4]), tz="UTC")
        rest = " ".join(parts[5:])
        head = rest[:rest.find("(")].split()
        sep = None
        if len(head) >= 2:  # an extra number before the first pair is the separation frequency
            try:
                sep = float(head[0])
                rest = rest[len(rest.split(None, 1)[0]):]
            except ValueError:
                pass
        for val, freq in _SPEC_PAIR.findall(rest):
            v = float(val)
            rows.append({"station_id": station_id, "time": t, "freq_hz": float(freq),
                         value_name: np.nan if v >= 999 else v, "sep_freq_hz": sep})
    return pd.DataFrame(rows)


def parse_spectrum(text, station_id):
    return _parse_spectral(text, station_id, "energy_m2_hz")


def parse_spec_direction(text, station_id):
    return _parse_spectral(text, station_id, "mean_dir_deg").drop(columns=["sep_freq_hz"], errors="ignore")


def summarize_spectrum(spec):
    """Wave height Hm0 = 4*sqrt(total energy), peak and mean period, from the spectrum."""
    out = []
    for (sid, t), g in spec.dropna(subset=["energy_m2_hz"]).groupby(["station_id", "time"]):
        g = g.sort_values("freq_hz")
        f, e = g["freq_hz"].to_numpy(), g["energy_m2_hz"].to_numpy()
        if len(f) < 2:
            continue
        m0, m1 = np.trapezoid(e, f), np.trapezoid(e * f, f)
        peak = g.loc[g["energy_m2_hz"].idxmax()]
        out.append({"station_id": sid, "time": t,
                    "hm0_m": 4 * np.sqrt(m0) if m0 > 0 else np.nan,
                    "peak_period_s": 1 / peak["freq_hz"] if peak["freq_hz"] > 0 else np.nan,
                    "mean_period_s": m0 / m1 if m1 > 0 else np.nan,
                    "peak_dir_deg": peak.get("mean_dir_deg", np.nan)})
    return pd.DataFrame(out)


def run_buoys(con):
    r = http_get(NDBC_STATIONS_XML, archive=("buoys", "activestations", "xml"))
    if r is not None:
        st = parse_ndbc_stations(r.text)
        upsert(con, "stations", st[st["station_id"].isin(BUOYS)], replace=True)
    for sid in BUOYS:
        try:
            met = spec = pd.DataFrame()
            r = http_get(f"{NDBC_BASE}/{sid}.txt", archive=("buoys", f"{sid}_met", "txt", "delta"))
            if r is not None:
                met = parse_met(r.text, sid)
            r = http_get(f"{NDBC_BASE}/{sid}.data_spec", archive=("buoys", f"{sid}_spec", "txt", "delta"))
            if r is not None:
                spec = parse_spectrum(r.text, sid)
                d = http_get(f"{NDBC_BASE}/{sid}.swdir", archive=("buoys", f"{sid}_swdir", "txt", "delta"))
                if d is not None and not spec.empty:
                    spec = spec.merge(parse_spec_direction(d.text, sid),
                                      on=["station_id", "time", "freq_hz"], how="left")
                if "mean_dir_deg" not in spec:
                    spec["mean_dir_deg"] = np.nan
            n1 = upsert(con, "met_obs", met)
            n2 = upsert(con, "spectra", spec)
            if not spec.empty:
                upsert(con, "spectrum_summary", summarize_spectrum(spec))
            print(f"  buoy {sid}: {n1} new readings, {n2} new spectrum points")
        except Exception as e:
            print(f"  buoy {sid}: FAILED {e}", file=sys.stderr)


# =====================================================================================
# TIDES AND CURRENTS (NOAA CO-OPS)
# =====================================================================================

COOPS = "https://api.tidesandcurrents.noaa.gov/api/prod/datagetter"
COOPS_META = "https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi"


def coops_request(station, product, start, end, archive_name=None, **extra):
    params = {"station": station, "product": product,
              "begin_date": start.strftime("%Y%m%d %H:%M"), "end_date": end.strftime("%Y%m%d %H:%M"),
              "units": "metric", "time_zone": "gmt", "format": "json",
              "application": "ocean_station", **extra}
    if product in ("water_level", "predictions"):
        params["datum"] = TIDE_DATUM
    arch = ("tides" if product in ("water_level", "predictions") else "currents",
            archive_name or f"{station}_{product}", "json")
    r = http_get(COOPS, params=params, archive=arch)
    js = r.json() if r is not None else {}
    return {} if "error" in js else js


def _chunks(start, end, days):
    start, end = pd.Timestamp(start), pd.Timestamp(end)
    while start < end:
        stop = min(start + pd.Timedelta(days=days), end)
        yield start, stop
        start = stop


def parse_coops_series(js, value_name, key):
    rows = js.get(key) or []
    if not rows:
        return pd.DataFrame(columns=["time", value_name])
    df = pd.DataFrame(rows)
    out = pd.DataFrame({"time": pd.to_datetime(df["t"], utc=True),
                        value_name: pd.to_numeric(df["v"], errors="coerce")})
    if "type" in df:
        out["hi_lo"] = df["type"]
    return out


def parse_coops_station_meta(js):
    s = (js.get("stations") or [{}])[0]
    return {"tide_station_id": str(s.get("id")), "name": s.get("name"),
            "lat": float(s["lat"]), "lon": float(s["lng"])}


def parse_coops_station_list(js, kind):
    rows = []
    for s in js.get("stations") or []:
        try:
            rows.append({"current_station_id": str(s["id"]), "kind": kind, "name": s.get("name"),
                         "lat": float(s["lat"]), "lon": float(s["lng"])})
        except (KeyError, TypeError, ValueError):
            continue
    df = pd.DataFrame(rows)
    return df[in_bbox(df["lat"], df["lon"])].drop_duplicates("current_station_id") if not df.empty else df


def _pick(d, *names):
    for n in names:
        if n in d and d[n] not in (None, ""):
            return d[n]
    return None


def parse_currents_obs(js, station):
    rows = []
    for d in js.get("data") or []:
        rows.append({"current_station_id": station,
                     "time": pd.Timestamp(_pick(d, "t", "Time"), tz="UTC"),
                     "bin": int(float(_pick(d, "b", "bin", "Bin") or 0)),
                     "speed_cms": pd.to_numeric(_pick(d, "s", "Speed"), errors="coerce"),
                     "dir_deg": pd.to_numeric(_pick(d, "d", "Direction"), errors="coerce")})
    return pd.DataFrame(rows)


def parse_current_predictions(js, station):
    """Velocity_Major: positive = flood (incoming), negative = ebb (outgoing), cm/s in metric."""
    block = js.get("current_predictions") or {}
    cp = block.get("cp") if isinstance(block, dict) else block
    rows = []
    for d in cp or []:
        rows.append({"current_station_id": station,
                     "time": pd.Timestamp(_pick(d, "Time", "t"), tz="UTC"),
                     "bin": int(float(_pick(d, "Bin", "bin") or 0)),
                     "velocity_major_cms": pd.to_numeric(_pick(d, "Velocity_Major", "v"), errors="coerce"),
                     "flood_dir_deg": pd.to_numeric(_pick(d, "meanFloodDir"), errors="coerce"),
                     "ebb_dir_deg": pd.to_numeric(_pick(d, "meanEbbDir"), errors="coerce"),
                     "depth_m": pd.to_numeric(_pick(d, "Depth"), errors="coerce")})
    return pd.DataFrame(rows)


def run_tides(con, days=2):
    end = pd.Timestamp.now(tz="UTC").floor("h") + pd.Timedelta(days=2)
    start = end - pd.Timedelta(days=days + 2)
    metas = []
    for tid in TIDE_STATIONS:
        try:
            r = http_get(f"{COOPS_META}/stations/{tid}.json")
            if r is not None:
                metas.append(parse_coops_station_meta(r.json()))
            obs, pred, hl = [], [], []
            for a, b in _chunks(start, end, 30):
                obs.append(parse_coops_series(coops_request(tid, "water_level", a, b), "observed_m", "data"))
                pred.append(parse_coops_series(coops_request(tid, "predictions", a, b, interval="6"),
                                               "predicted_m", "predictions"))
                hl.append(parse_coops_series(coops_request(tid, "predictions", a, b, interval="hilo",
                                                           archive_name=f"{tid}_hilo"),
                                             "predicted_m", "predictions"))
            o, p = pd.concat(obs), pd.concat(pred)
            wl = p.merge(o, on="time", how="outer").sort_values("time").drop_duplicates("time")
            wl.insert(0, "tide_station_id", tid)
            hl = pd.concat(hl)
            hl.insert(0, "tide_station_id", tid)
            n1 = upsert(con, "water_levels", wl.dropna(subset=["time"]), replace=True)
            n2 = upsert(con, "tide_high_low", hl.dropna(subset=["time"]), replace=True)
            print(f"  tide {tid}: {n1} water level rows, {n2} highs/lows")
        except Exception as e:
            print(f"  tide {tid}: FAILED {e}", file=sys.stderr)
    if metas:
        upsert(con, "tide_stations", pd.DataFrame(metas), replace=True)
    upsert(con, "moon_hourly", moon_hourly(start, end + pd.Timedelta(days=28)), replace=True)


def discover_current_stations(con):
    have = query(con, "SELECT * FROM current_stations")
    if not have.empty:
        return have
    frames = []
    for kind, typ in (("meter", "currents"), ("prediction", "currentpredictions")):
        r = http_get(f"{COOPS_META}/stations.json", params={"type": typ},
                     archive=("currents", f"stations_{typ}", "json"))
        if r is not None:
            frames.append(parse_coops_station_list(r.json(), kind))
    st = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    upsert(con, "current_stations", st, replace=True)
    return st


def _nearest_to_tide_gauges(stations, tide_st, limit):
    """Current stations closest to the tide gauges in use (that's where pairing needs them)."""
    if stations.empty or tide_st.empty:
        return stations.head(limit)
    d = np.min([haversine_km(stations["lat"].to_numpy(), stations["lon"].to_numpy(), t.lat, t.lon)
                for t in tide_st.itertuples()], axis=0)
    return stations.assign(_d=d).sort_values("_d").head(limit).drop(columns="_d")


def run_currents(con):
    st = discover_current_stations(con)
    if st.empty:
        print("  currents: no stations found in area")
        return
    tide_st = query(con, "SELECT * FROM tide_stations")
    end = pd.Timestamp.now(tz="UTC").floor("h") + pd.Timedelta(days=1)
    start = end - pd.Timedelta(days=2)
    meters = _nearest_to_tide_gauges(st[st["kind"] == "meter"], tide_st, MAX_CURRENT_METERS)
    preds = _nearest_to_tide_gauges(st[st["kind"] == "prediction"], tide_st, MAX_CURRENT_PREDICTION_STATIONS)
    for sid in meters["current_station_id"]:
        try:
            js = coops_request(sid, "currents", start, min(end, pd.Timestamp.now(tz="UTC")))
            n = upsert(con, "currents_obs", parse_currents_obs(js, sid))
            print(f"  current meter {sid}: {n} new readings")
        except Exception as e:
            print(f"  current meter {sid}: FAILED {e}", file=sys.stderr)
    for sid in preds["current_station_id"]:
        try:
            js = coops_request(sid, "currents_predictions", start, end, interval="6")
            n = upsert(con, "current_predictions", parse_current_predictions(js, sid), replace=True)
            print(f"  current prediction {sid}: {n} rows")
        except Exception as e:
            print(f"  current prediction {sid}: FAILED {e}", file=sys.stderr)


# =====================================================================================
# HF RADAR SURFACE CURRENTS (Doppler, from shore)
# =====================================================================================


def hfradar_url(start, end, bbox=BBOX, stride=HFR_STRIDE, dataset=HFR_DATASET):
    w, s, e, n = bbox
    t = f"[({start:%Y-%m-%dT%H:00:00Z}):1:({end:%Y-%m-%dT%H:00:00Z})]"
    sp = f"[({s}):{stride}:({n})][({w}):{stride}:({e})]"
    return f"{ERDDAP}/{dataset}.csv?water_u{t}{sp},water_v{t}{sp}"


def parse_hfradar_csv(text):
    df = pd.read_csv(StringIO(text), skiprows=[1])  # second line holds units
    df = df.rename(columns={"latitude": "lat", "longitude": "lon", "water_u": "u_ms", "water_v": "v_ms"})
    df = df.dropna(subset=["u_ms", "v_ms"])
    df["time"] = pd.to_datetime(df["time"], utc=True)
    df["speed_ms"] = np.hypot(df["u_ms"], df["v_ms"]).round(3)
    df["toward_deg"] = (np.degrees(np.arctan2(df["u_ms"], df["v_ms"])) % 360).round(1)
    df[["lat", "lon"]] = df[["lat", "lon"]].round(4)
    return df[["time", "lat", "lon", "u_ms", "v_ms", "speed_ms", "toward_deg"]]


def run_hfradar(con):
    # Ask ERDDAP for the dataset's latest time first, so the request never runs past the end.
    end = pd.Timestamp.now(tz="UTC").floor("h") - pd.Timedelta(hours=2)
    try:
        r = http_get(f"{ERDDAP}/{HFR_DATASET}.csv?time[(last)]")
        if r is not None:
            end = pd.Timestamp(r.text.splitlines()[-1].strip()).tz_convert("UTC")
    except Exception:
        pass
    start = end - pd.Timedelta(hours=HFR_HOURS - 1)
    r = http_get(hfradar_url(start, end), archive=("hfradar", HFR_DATASET, "csv"))
    if r is None:
        print("  hf radar: no data returned")
        return
    df = parse_hfradar_csv(r.text)
    n = upsert(con, "hf_currents", df, replace=True)
    print(f"  hf radar: {n} grid cells through {end:%Y-%m-%d %H:%M}Z, "
          f"fastest {df['speed_ms'].max():.2f} m/s" if len(df) else "  hf radar: empty")


# =====================================================================================
# JET STREAM (GFS upper-air wind via Open-Meteo)
# =====================================================================================


def jet_grid(bbox=JET_BBOX, step=JET_STEP_DEG):
    w, s, e, n = bbox
    lats = np.arange(s, n + 1e-9, step)
    lons = np.arange(w, e + 1e-9, step)
    return [(float(a), float(o)) for a in lats for o in lons]


def parse_open_meteo(js, points, levels=JET_LEVELS_HPA):
    blocks = js if isinstance(js, list) else [js]
    frames = []
    for (lat, lon), b in zip(points, blocks):
        h = b.get("hourly") or {}
        if "time" not in h:
            continue
        t = pd.to_datetime(h["time"], utc=True)
        for lev in levels:
            sp, dr = h.get(f"wind_speed_{lev}hPa"), h.get(f"wind_direction_{lev}hPa")
            if sp is None:
                continue
            frames.append(pd.DataFrame({"time": t, "level_hpa": lev, "lat": lat, "lon": lon,
                                        "speed_ms": pd.to_numeric(sp, errors="coerce"),
                                        "from_deg": pd.to_numeric(dr, errors="coerce")}))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def jet_summary(wind, area=BBOX):
    """Per hour and level: strongest wind and where, plus the jet's latitude above the area
    (latitude of the fastest wind along each longitude crossing the area, averaged)."""
    out = []
    w, s, e, n = area
    for (t, lev), g in wind.dropna(subset=["speed_ms"]).groupby(["time", "level_hpa"]):
        top = g.loc[g["speed_ms"].idxmax()]
        over = g[(g["lon"] >= w) & (g["lon"] <= e)]
        axis = []
        for _, col in over.groupby("lon"):
            c = col.loc[col["speed_ms"].idxmax()]
            if c["speed_ms"] >= JET_MIN_MS:
                axis.append(c["lat"])
        axis_lat = float(np.mean(axis)) if axis else np.nan
        out.append({"time": t, "level_hpa": int(lev), "max_speed_ms": float(top["speed_ms"]),
                    "max_lat": float(top["lat"]), "max_lon": float(top["lon"]),
                    "axis_lat_over_area": axis_lat,
                    "jet_over_area": bool(axis) and s - 5 <= axis_lat <= n + 5})
    return pd.DataFrame(out)


def run_jet(con):
    pts = jet_grid()
    hourly = ",".join(f"wind_speed_{l}hPa,wind_direction_{l}hPa" for l in JET_LEVELS_HPA)
    frames = []
    for i in range(0, len(pts), 50):  # keep URLs a sane length
        chunk = pts[i:i + 50]
        params = {"latitude": ",".join(str(p[0]) for p in chunk),
                  "longitude": ",".join(str(p[1]) for p in chunk),
                  "hourly": hourly, "wind_speed_unit": "ms", "timezone": "GMT",
                  "past_days": 1, "forecast_days": 3}
        r = http_get(OPEN_METEO, params=params, archive=("jet", f"gfs_upper_{i}", "json"))
        if r is not None:
            frames.append(parse_open_meteo(r.json(), chunk))
    wind = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    if wind.empty:
        print("  jet: no data")
        return
    upsert(con, "jet_wind", wind, replace=True)
    summ = jet_summary(wind)
    upsert(con, "jet_summary", summ, replace=True)
    now = summ[summ["time"] <= pd.Timestamp.now(tz="UTC")].sort_values("time").tail(1)
    if not now.empty:
        r0 = now.iloc[0]
        print(f"  jet: {len(wind)} grid values. Now: max {r0.max_speed_ms:.0f} m/s at "
              f"{r0.max_lat:.0f}N {abs(r0.max_lon):.0f}W, axis over area at "
              f"{r0.axis_lat_over_area:.1f}N")


# =====================================================================================
# WEATHER RADAR (NEXRAD Doppler)
# =====================================================================================


def parse_world_file(text):
    a, d, b, e, c, f = (float(v) for v in text.split()[:6])
    return {"dx": a, "dy": e, "x0": c, "y0": f}  # pixel centers: lon = x0 + col*dx, lat = y0 + row*dy


def radar_stats(png_bytes, wld, bbox=BBOX):
    from PIL import Image
    img = Image.open(BytesIO(png_bytes))
    w, s, e, n = bbox
    c0 = max(0, int((w - wld["x0"]) / wld["dx"]))
    c1 = min(img.width, int(math.ceil((e - wld["x0"]) / wld["dx"])) + 1)
    r0 = max(0, int((n - wld["y0"]) / wld["dy"]))
    r1 = min(img.height, int(math.ceil((s - wld["y0"]) / wld["dy"])) + 1)
    crop = img.crop((c0, r0, c1, r1))
    px = np.asarray(crop if crop.mode in ("P", "L") else crop.convert("L")).astype(float)
    valid = px > 0
    dbz = np.where(valid, px * RADAR_DBZ_SCALE + RADAR_DBZ_OFFSET, np.nan)
    total = px.size or 1
    buf = BytesIO()
    crop.save(buf, format="PNG")
    return {"max_dbz": float(np.nanmax(dbz)) if valid.any() else np.nan,
            "frac_ge_20": float(np.sum(dbz >= 20) / total),
            "frac_ge_35": float(np.sum(dbz >= 35) / total),
            "frac_ge_50": float(np.sum(dbz >= 50) / total)}, buf.getvalue()


def parse_s3_listing(xml_text, radar):
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    root = ET.fromstring(xml_text)
    rows = []
    for c in root.findall("s3:Contents", ns) or root.findall("Contents"):
        key = (c.find("s3:Key", ns) if c.find("s3:Key", ns) is not None else c.find("Key")).text
        size = c.find("s3:Size", ns) if c.find("s3:Size", ns) is not None else c.find("Size")
        m = re.search(rf"{radar}(\d{{8}})_(\d{{6}})", key)
        if not m or key.endswith("_MDM"):
            continue
        rows.append({"radar": radar, "key": key,
                     "time": pd.Timestamp(f"{m.group(1)}T{m.group(2)}", tz="UTC"),
                     "size_mb": round(int(size.text) / 1e6, 2)})
    return pd.DataFrame(rows)


def run_radar(con):
    png = http_get(RADAR_PNG)
    wld = http_get(RADAR_WLD)
    if png is None or wld is None:
        print("  radar: composite not available")
        return
    valid = pd.Timestamp(png.headers.get("Last-Modified") or pd.Timestamp.now(tz="UTC"))
    valid = (valid.tz_convert("UTC") if valid.tzinfo else valid.tz_localize("UTC")).floor("min")
    stats, crop_png = radar_stats(png.content, parse_world_file(wld.text))
    keep_png = ARCHIVE_RAW and valid.minute % RADAR_ARCHIVE_EVERY_MIN < SCHEDULE["radar"]
    path = archive_save("radar", "n0q_area", "png", crop_png, when=valid) if keep_png else None
    upsert(con, "radar_composite", pd.DataFrame([{"time": valid, **stats, "archived_png": path}]),
           replace=True)
    print(f"  radar {valid:%H:%M}Z: max {stats['max_dbz']:.0f} dBZ, "
          f"{stats['frac_ge_35']:.1%} of area at storm strength (35+ dBZ)")
    if not NEXRAD_LEVEL2:
        return
    day = pd.Timestamp.now(tz="UTC")
    for radar in NEXRAD_RADARS:
        try:
            r = http_get(NEXRAD_BUCKET, params={"list-type": "2", "prefix": f"{day:%Y/%m/%d}/{radar}/"})
            files = parse_s3_listing(r.text, radar) if r is not None else pd.DataFrame()
            if files.empty:
                continue
            newest = files.sort_values("time").iloc[-1]
            if query(con, "SELECT 1 FROM nexrad_files WHERE key=?", (newest.key,)).empty:
                body = http_get(f"{NEXRAD_BUCKET}/{newest.key}").content
                d = os.path.join(ARCHIVE_DIR, f"{newest.time:%Y/%m/%d}", "nexrad", radar)
                os.makedirs(d, exist_ok=True)
                p = os.path.join(d, newest.key.rsplit("/", 1)[-1])
                with open(p, "wb") as fh:
                    fh.write(body)
                upsert(con, "nexrad_files", pd.DataFrame([{**newest.to_dict(), "local_path": p}]))
                print(f"  nexrad {radar}: saved {newest.time:%H:%M}Z volume ({newest.size_mb} MB)")
        except Exception as e:
            print(f"  nexrad {radar}: FAILED {e}", file=sys.stderr)


# =====================================================================================
# NASA SATELLITE PASSES
# =====================================================================================


def parse_granules(feed_json, product):
    rows = []
    for e in feed_json.get("feed", {}).get("entry", []):
        links = [l["href"] for l in e.get("links", [])
                 if l.get("rel", "").endswith("/data#") and l.get("href", "").startswith("http")]
        rows.append({"granule_id": e.get("id"), "product": product, "title": e.get("title"),
                     "time_start": e.get("time_start"), "time_end": e.get("time_end"),
                     "bbox": (e.get("boxes") or [None])[0], "data_url": links[0] if links else None,
                     "size_mb": float(e["granule_size"]) if e.get("granule_size") else None})
    df = pd.DataFrame(rows)
    if not df.empty:
        for c in ["time_start", "time_end"]:
            df[c] = pd.to_datetime(df[c], utc=True, errors="coerce")
    return df


def run_nasa(con, days=7):
    end = pd.Timestamp.now(tz="UTC")
    start = end - pd.Timedelta(days=days)
    for product, desc in NASA_PRODUCTS.items():
        try:
            frames = []
            for page in range(1, 11):
                r = http_get(CMR_URL, params={
                    "short_name": product, "bounding_box": ",".join(str(v) for v in BBOX),
                    "temporal": f"{start.isoformat()},{end.isoformat()}",
                    "page_size": 200, "page_num": page, "sort_key": "start_date"})
                df = parse_granules(r.json(), product) if r is not None else pd.DataFrame()
                if df.empty:
                    break
                frames.append(df)
                if len(df) < 200:
                    break
            g = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
            print(f"  nasa {product} ({desc}): {len(g)} passes, {upsert(con, 'granules', g)} new")
        except Exception as e:
            print(f"  nasa {product}: FAILED {e}", file=sys.stderr)
    if NASA_DOWNLOAD and EARTHDATA_TOKEN:
        todo = query(con, "SELECT granule_id, data_url, time_start FROM granules "
                          "WHERE local_path IS NULL AND data_url IS NOT NULL")
        for gid, url, ts in todo.itertuples(index=False):
            d = os.path.join(ARCHIVE_DIR, pd.Timestamp(ts).strftime("%Y/%m/%d"), "nasa")
            os.makedirs(d, exist_ok=True)
            path = os.path.join(d, url.rsplit("/", 1)[-1])
            r = http_get(url, headers={"Authorization": f"Bearer {EARTHDATA_TOKEN}"})
            with open(path, "wb") as fh:
                fh.write(r.content)
            con.execute("UPDATE granules SET local_path=? WHERE granule_id=?", (path, gid))
            con.commit()
            print(f"  nasa: downloaded {os.path.basename(path)}")


# =====================================================================================
# MOON (calculated locally, Astronomical Almanac low-precision formulas)
# =====================================================================================

PHASES = ["New", "Waxing Crescent", "First Quarter", "Waxing Gibbous",
          "Full", "Waning Gibbous", "Last Quarter", "Waning Crescent"]


def moon_state(times):
    times = pd.DatetimeIndex(pd.to_datetime(times, utc=True))
    jd = times.to_julian_date().to_numpy()
    T, n = (jd - 2451545.0) / 36525, jd - 2451545.0
    D = np.pi / 180
    s = lambda a: np.sin(a * D)
    c = lambda a: np.cos(a * D)
    lam = (218.32 + 481267.881 * T + 6.29 * s(135.0 + 477198.87 * T) - 1.27 * s(259.3 - 413335.36 * T)
           + 0.66 * s(235.7 + 890534.22 * T) + 0.21 * s(269.9 + 954397.74 * T)
           - 0.19 * s(357.5 + 35999.05 * T) - 0.11 * s(186.5 + 966404.03 * T)) % 360
    beta = (5.13 * s(93.3 + 483202.02 * T) + 0.28 * s(228.2 + 960400.89 * T)
            - 0.28 * s(318.3 + 6003.15 * T) - 0.17 * s(217.6 - 407332.21 * T))
    par = (0.9508 + 0.0518 * c(135.0 + 477198.87 * T) + 0.0095 * c(259.3 - 413335.36 * T)
           + 0.0078 * c(235.7 + 890534.22 * T) + 0.0028 * c(269.9 + 954397.74 * T))
    dist = 6378.14 / np.sin(par * D)
    g = 357.528 + 0.9856003 * n
    sun_lam = (280.460 + 0.9856474 * n + 1.915 * s(g) + 0.020 * s(2 * g)) % 360
    eps = 23.439 - 0.0000004 * n
    dec = np.arcsin(s(beta) * c(eps) + c(beta) * s(eps) * s(lam)) / D
    elong = (lam - sun_lam) % 360               # 0 new, 180 full
    off_axis = np.minimum(elong % 180, 180 - elong % 180)
    perigean = dist < 362000
    spring = off_axis <= 25
    return pd.DataFrame({
        "time": times, "moon_phase_angle_deg": elong.round(2),
        "moon_illumination": ((1 - np.cos(elong * D)) / 2).round(4),
        "moon_age_days": (elong / 360 * 29.530589).round(2),
        "moon_phase": np.array(PHASES)[(((elong + 22.5) % 360) // 45).astype(int)],
        "moon_distance_km": dist.round(0), "moon_declination_deg": dec.round(2),
        "moon_pull_rel": ((385000.6 / dist) ** 3).round(4),
        "spring_tide": spring, "neap_tide": np.abs(off_axis - 90) <= 25,
        "perigean": perigean, "king_tide_window": spring & perigean})


def moon_hourly(start, end):
    return moon_state(pd.date_range(pd.Timestamp(start).floor("h"), end, freq="h", tz="UTC"))


# =====================================================================================
# SWELL FORECAST: predict what arrives at each buoy from what passed the others
# =====================================================================================
#
# In deep water, swell energy at frequency f travels at the group speed  cg = g / (4 pi f).
# Long-period swell outruns short-period swell. For each spectrum bin seen at an upstream
# buoy, heading toward a downstream buoy, the arrival time is distance along the path / cg.
# Each prediction is graded against what the downstream buoy actually measured, and against
# "persistence" (just assuming nothing changes), which is the bar any forecast has to beat.
#
# Simplifications, stated so the misses can be read honestly: straight-line deep-water travel,
# no energy loss from spreading or wind, and upstream directions are mean directions per bin.

G = 9.81


def _bandwidths(freqs):
    f = np.sort(np.unique(np.round(freqs, 4)))
    return dict(zip(f, np.gradient(f))) if len(f) > 1 else {f[0]: 0.01} if len(f) else {}


def _hm0(e, bw):
    m0 = float(np.sum(np.asarray(e) * np.asarray(bw)))
    return 4 * math.sqrt(m0) if m0 > 0 else np.nan


def swell_forecast(spec, buoys, now=None, horizon_hr=36):
    now = now or pd.Timestamp.now(tz="UTC")
    sw = spec.dropna(subset=["energy_m2_hz"]).copy()
    sw = sw[sw["freq_hz"] <= SWELL_MAX_FREQ_HZ]
    if sw.empty:
        return pd.DataFrame()
    sw["time"] = _ns(sw["time"])
    sw["freq_hz"] = sw["freq_hz"].round(4)
    pos = buoys.dropna(subset=["lat"]).set_index("station_id")
    out = []
    for down in sw["station_id"].unique():
        if down not in pos.index:
            continue
        d = sw[sw["station_id"] == down]
        bw = _bandwidths(d["freq_hz"])
        piv = d.pivot_table(index="time", columns="freq_hz", values="energy_m2_hz").sort_index()
        last_obs = piv.index.max()
        future = pd.date_range(last_obs.ceil("h") + pd.Timedelta(hours=1),
                               now.ceil("h") + pd.Timedelta(hours=horizon_hr), freq="h")
        targets = pd.DataFrame({"time": piv.index.append(future)}).drop_duplicates().sort_values("time")
        for up in sw["station_id"].unique():
            if up == down or up not in pos.index:
                continue
            u = sw[(sw["station_id"] == up)].dropna(subset=["mean_dir_deg"])
            if u.empty:
                continue
            a, b = pos.loc[up], pos.loc[down]
            dist = float(haversine_km(a.lat, a.lon, b.lat, b.lon))
            brg = float(bearing_deg(a.lat, a.lon, b.lat, b.lon))
            ang = angle_between((u["mean_dir_deg"] + 180) % 360, brg)
            u = u[ang <= SWELL_MAX_ANGLE_DEG].copy()
            if u.empty:
                continue
            proj_m = dist * 1000 * np.cos(np.radians(ang[ang <= SWELL_MAX_ANGLE_DEG]))
            cg = G / (4 * np.pi * u["freq_hz"])
            u["lead_hr"] = proj_m / cg / 3600
            u["arrival"] = u["time"] + pd.to_timedelta(u["lead_hr"], unit="h")
            preds = []
            for f, g in u.groupby("freq_hz"):
                g = g[["arrival", "energy_m2_hz", "lead_hr"]].rename(columns={"arrival": "time"})
                m = _asof(targets, g, SWELL_MATCH_MIN)
                preds.append(m.assign(freq_hz=f).dropna(subset=["energy_m2_hz"]))
            if not preds:
                continue
            P = pd.concat(preds)
            for t, g in P.groupby("time"):
                bins = [f for f in g["freq_hz"] if f in bw]
                if len(bins) < 3:
                    continue
                gg = g.set_index("freq_hz").loc[bins]
                w = [bw[f] for f in bins]
                lead = float(gg["lead_hr"].median())
                obs = per = np.nan
                if t in piv.index:
                    obs = _hm0(piv.loc[t, bins].fillna(0), w)
                ti = piv.index.get_indexer([t - pd.Timedelta(hours=lead)], method="nearest",
                                           tolerance=pd.Timedelta(minutes=SWELL_MATCH_MIN))[0]
                if ti >= 0:
                    per = _hm0(piv.iloc[ti][bins].fillna(0), w)
                out.append({"down_id": down, "up_id": up, "valid_time": t, "lead_hr": round(lead, 2),
                            "n_bins": len(bins), "predicted_m": _hm0(gg["energy_m2_hz"], w),
                            "observed_m": obs, "persistence_m": per})
    return pd.DataFrame(out)


def swell_skill(fc):
    rows = []
    g_all = fc.dropna(subset=["predicted_m", "observed_m", "persistence_m"])
    for (down, up), g in g_all.groupby(["down_id", "up_id"]):
        if len(g) < 3:
            continue
        err = g["predicted_m"] - g["observed_m"]
        mae, pmae = float(err.abs().mean()), float((g["persistence_m"] - g["observed_m"]).abs().mean())
        r = float(np.corrcoef(g["predicted_m"], g["observed_m"])[0, 1]) if g["observed_m"].std() > 0 else np.nan
        rows.append({"down_id": down, "up_id": up, "n": len(g), "bias_m": round(float(err.mean()), 3),
                     "mae_m": round(mae, 3), "r": round(r, 3), "persistence_mae_m": round(pmae, 3),
                     "beats_persistence": mae < pmae, "computed_at": pd.Timestamp.now(tz="UTC")})
    return pd.DataFrame(rows)


def run_swell(con):
    since = (pd.Timestamp.now(tz="UTC") - pd.Timedelta(days=SWELL_DAYS)).strftime("%Y-%m-%dT%H:%M:%SZ")
    spec = query(con, "SELECT * FROM spectra WHERE time >= ?", (since,))
    buoys = query(con, "SELECT station_id, lat, lon FROM stations")
    fc = swell_forecast(spec, buoys)
    if fc.empty:
        print("  swell: not enough spectra with direction yet")
        return
    upsert(con, "swell_forecast", fc, replace=True)
    sk = swell_skill(fc)
    upsert(con, "swell_skill", sk, replace=True)
    ahead = fc[fc["valid_time"] > pd.Timestamp.now(tz="UTC")]
    print(f"  swell: {len(fc)} predictions, {len(ahead)} still in the future")
    if not sk.empty:
        print(f"  swell: {int(sk['beats_persistence'].sum())} of {len(sk)} buoy pairs beat persistence")


# =====================================================================================
# EARTHQUAKES AND TSUNAMI CHAIN: quake -> DART deep-ocean buoys -> coastal tide gauges
# =====================================================================================
#
# A tsunami is a shallow-water wave even in the deep ocean, so it travels at sqrt(g * depth):
# about 700 km/h over 4 km of water. Arrival predictions here assume a straight path over
# DEEP_OCEAN_M of water and ignore land in the way, so they're first-guess times, and the
# coastal ones are "not before" times (the shelf slows the wave down at the end).


def parse_usgs_geojson(js):
    rows = []
    for f in js.get("features") or []:
        p, c = f.get("properties") or {}, (f.get("geometry") or {}).get("coordinates") or [None] * 3
        rows.append({"quake_id": f.get("id"), "time": pd.Timestamp(p.get("time"), unit="ms", tz="UTC"),
                     "lat": c[1], "lon": c[0], "depth_km": c[2], "mag": p.get("mag"),
                     "mag_type": p.get("magType"), "place": p.get("place"),
                     "usgs_tsunami_flag": int(p.get("tsunami") or 0), "alert": p.get("alert"),
                     "url": p.get("url")})
    return pd.DataFrame(rows)


def parse_dart(text, station_id):
    rows = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        p = line.split()
        if len(p) < 8:
            continue
        h = float(p[7])
        if h >= 9999:
            continue
        rows.append({"station_id": station_id,
                     "time": pd.Timestamp(year=int(p[0]), month=int(p[1]), day=int(p[2]), hour=int(p[3]),
                                          minute=int(p[4]), second=int(float(p[5])), tz="UTC"),
                     "meas_type": int(p[6]), "height_m": h})
    return pd.DataFrame(rows)


def dart_residual(df, window_hr=3.0):
    """Water column height minus the tide, from a local quadratic fit over +/- window_hr.
    Tsunami periods (minutes to an hour) stand out; the tide (12.4 h) is removed."""
    df = df.sort_values("time").copy()
    t = (df["time"] - df["time"].iloc[0]).dt.total_seconds().to_numpy() / 3600
    h = df["height_m"].to_numpy()
    res = np.full(len(h), np.nan)
    lo = hi = 0
    for i in range(len(t)):
        while t[lo] < t[i] - window_hr:
            lo += 1
        while hi < len(t) and t[hi] <= t[i] + window_hr:
            hi += 1
        if hi - lo >= 6:
            tt = t[lo:hi] - t[i]
            c = np.polyfit(tt, h[lo:hi], 2)
            res[i] = h[i] - c[-1]
    df["residual_m"] = np.round(res, 4)
    return df


def tsunami_travel(dist_km, depth_m=DEEP_OCEAN_M):
    return pd.Timedelta(seconds=dist_km * 1000 / math.sqrt(G * depth_m))


def tsunami_watch(quakes, dart_meta, dart_obs, tide_meta, levels):
    big = quakes[(quakes["mag"] >= TSUNAMI_MIN_MAG) & (quakes["depth_km"] <= TSUNAMI_MAX_DEPTH_KM)]
    rows = []
    if big.empty:
        return pd.DataFrame()
    gauges = pd.DataFrame()
    if levels is not None and not levels.empty:
        lv = levels.dropna(subset=["observed_m", "predicted_m"]).copy()
        lv["time"] = pd.to_datetime(lv["time"], utc=True)
        parts = []
        for tid, g in lv.groupby("tide_station_id"):
            g = g.sort_values("time").set_index("time")
            r = g["observed_m"] - g["predicted_m"]
            parts.append(pd.DataFrame({"station_id": tid,
                                       "residual_m": (r - r.rolling("3h", center=True).mean()).to_numpy(),
                                       "meas_type": 0}, index=g.index).reset_index())
        gauges = pd.concat(parts) if parts else pd.DataFrame()
    obs = {"dart": dart_obs.assign(time=pd.to_datetime(dart_obs["time"], utc=True)) if dart_obs is not None
           and not dart_obs.empty else pd.DataFrame(), "tide": gauges}
    sites = []
    if dart_meta is not None:
        sites += [("dart", r.station_id, r.lat, r.lon) for r in dart_meta.itertuples()]
    if tide_meta is not None:
        sites += [("tide", r.tide_station_id, r.lat, r.lon) for r in tide_meta.itertuples()]
    for q in big.itertuples():
        qt = pd.Timestamp(q.time)
        for kind, sid, lat, lon in sites:
            dist = float(haversine_km(q.lat, q.lon, lat, lon))
            if dist > TSUNAMI_MAX_KM:
                continue
            pred = qt + tsunami_travel(dist)
            row = {"quake_id": q.quake_id, "station_id": sid, "kind": kind, "distance_km": round(dist, 0),
                   "predicted_arrival": pred, "observed_arrival": None, "peak_amp_m": np.nan,
                   "error_min": np.nan, "event_mode": False}
            o = obs[kind]
            if not o.empty:
                s = o[(o["station_id"] == sid) & (o["time"] >= pred - pd.Timedelta(minutes=30))
                      & (o["time"] <= pred + pd.Timedelta(hours=3))]
                thr = DART_RESIDUAL_M if kind == "dart" else GAUGE_RESIDUAL_M
                hit = s[s["residual_m"].abs() >= thr]
                if kind == "dart":
                    row["event_mode"] = bool((s["meas_type"] > 1).any())
                if not hit.empty:
                    first = hit["time"].min()
                    row.update(observed_arrival=first, peak_amp_m=round(float(s["residual_m"].abs().max()), 3),
                               error_min=round((first - pred).total_seconds() / 60, 1))
            rows.append(row)
    return pd.DataFrame(rows)


def run_tsunami(con):
    end = pd.Timestamp.now(tz="UTC")
    start = end - pd.Timedelta(days=QUAKE_DAYS)
    frames = []
    for params in ({"minmagnitude": QUAKE_MIN_MAG_WORLD},
                   {"minmagnitude": QUAKE_MIN_MAG_AREA, "minlatitude": BBOX[1], "maxlatitude": BBOX[3],
                    "minlongitude": BBOX[0], "maxlongitude": BBOX[2]}):
        r = http_get(USGS_EVENTS, params={"format": "geojson", "starttime": start.isoformat(),
                                          "endtime": end.isoformat(), "orderby": "time", **params},
                     archive=("quakes", f"usgs_m{params['minmagnitude']}", "json"))
        if r is not None:
            frames.append(parse_usgs_geojson(r.json()))
    quakes = pd.concat(frames).drop_duplicates("quake_id") if frames else pd.DataFrame()
    n = upsert(con, "quakes", quakes, replace=True)
    print(f"  quakes: {len(quakes)} in the last {QUAKE_DAYS} days ({n} new or updated)")

    dart_meta = query(con, "SELECT * FROM dart_stations")
    if dart_meta.empty:
        r = http_get(NDBC_STATIONS_XML)
        if r is not None:
            root = ET.fromstring(r.text)
            dart_meta = pd.DataFrame([{"station_id": s.get("id").upper(), "name": s.get("name"),
                                       "lat": float(s.get("lat")), "lon": float(s.get("lon"))}
                                      for s in root.iter("station") if s.get("dart") == "y"])
            upsert(con, "dart_stations", dart_meta, replace=True)
    for sid in dart_meta["station_id"] if not dart_meta.empty else []:
        try:
            r = http_get(f"{NDBC_BASE}/{sid}.dart", archive=("dart", sid, "txt", "delta"))
            if r is None:
                continue
            d = parse_dart(r.text, sid)
            d = d[d["time"] >= end - pd.Timedelta(days=QUAKE_DAYS)]
            if not d.empty:
                upsert(con, "dart_obs", dart_residual(d), replace=True)
        except Exception as e:
            print(f"  dart {sid}: FAILED {e}", file=sys.stderr)
    since = start.strftime("%Y-%m-%dT%H:%M:%SZ")
    dobs = query(con, "SELECT * FROM dart_obs WHERE time >= ?", (since,))
    print(f"  dart: {dart_meta.shape[0]} deep-ocean stations, {len(dobs)} readings this week, "
          f"{int((dobs['meas_type'] > 1).sum()) if not dobs.empty else 0} in event mode")
    watch = tsunami_watch(quakes, dart_meta, dobs, query(con, "SELECT * FROM tide_stations"),
                          query(con, "SELECT * FROM water_levels WHERE time >= ?", (since,)))
    if not watch.empty:
        upsert(con, "tsunami_watch", watch, replace=True)
        seen = watch.dropna(subset=["observed_arrival"])
        print(f"  tsunami watch: {watch['quake_id'].nunique()} qualifying quakes, "
              f"{len(seen)} stations saw a signal")
        if not seen.empty:
            print(seen[["quake_id", "station_id", "kind", "distance_km", "error_min", "peak_amp_m"]]
                  .to_string(index=False))


# =====================================================================================
# SEISMIC HUM: the ground shaking from ocean waves, measured inland
# =====================================================================================
#
# Swell pushing on the seafloor shakes the continent. Primary hum is at the swell's own
# frequency (waves hitting shallow coast). Secondary hum, the stronger one, is at DOUBLE the
# swell frequency (waves meeting waves at sea). So a 10 s swell should show up near 0.2 Hz.


def parse_fdsn_station_text(text):
    rows = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        p = [x.strip() for x in line.split("|")]
        if len(p) < 6:
            continue
        loc = p[2] or "--"
        rows.append({"seis_id": f"{p[0]}.{p[1]}.{loc}.{p[3]}", "net": p[0], "sta": p[1], "loc": loc,
                     "lat": float(p[4]), "lon": float(p[5])})
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    rank = df["loc"].map({"00": 0, "--": 1, "10": 2}).fillna(3)
    return df.assign(_r=rank).sort_values("_r").drop_duplicates(["net", "sta"]).drop(columns="_r")


_PSD_START = re.compile(r"start\w*\s*[:=]\s*(\S+)", re.I)
_NUM_PAIR = re.compile(r"^\s*([-+\d.eE]+)\s*[, \t]\s*([-+\d.eE]+)\s*$")


def parse_mustang_psd(text, seis_id):
    """MUSTANG noise-psd text: a header naming each hour's start time, then frequency, power(dB) lines."""
    rows, t = [], None
    for line in text.splitlines():
        m = _PSD_START.search(line)
        if m and (line.lstrip().startswith("#") or "start" in line.lower()):
            try:
                ts = pd.Timestamp(m.group(1).rstrip(","))
                t = ts.tz_localize("UTC") if ts.tzinfo is None else ts.tz_convert("UTC")
            except ValueError:
                pass
            continue
        m = _NUM_PAIR.match(line)
        if m and t is not None:
            rows.append({"seis_id": seis_id, "time": t, "freq_hz": round(float(m.group(1)), 6),
                         "power_db": float(m.group(2))})
    return pd.DataFrame(rows)


def hum_bands(psd):
    out = []
    for (sid, t), g in psd.groupby(["seis_id", "time"]):
        g = g.sort_values("freq_hz")
        f, p = g["freq_hz"].to_numpy(), 10 ** (g["power_db"].to_numpy() / 10)

        def band(lo, hi):
            m = (f >= lo) & (f <= hi)
            if m.sum() < 2:
                return np.nan, np.nan
            return 10 * np.log10(np.trapezoid(p[m], f[m])), f[m][np.argmax(p[m])]
        pdb, _ = band(*PRIMARY_BAND_HZ)
        sdb, speak = band(*SECONDARY_BAND_HZ)
        out.append({"seis_id": sid, "time": t, "primary_db": round(pdb, 2) if pdb == pdb else np.nan,
                    "secondary_db": round(sdb, 2) if sdb == sdb else np.nan, "secondary_peak_hz": speak})
    return pd.DataFrame(out)


def run_seismic(con):
    st = query(con, "SELECT * FROM seismic_stations")
    buoys = query(con, "SELECT station_id, lat, lon FROM stations").dropna(subset=["lat"])
    if st.empty:
        if buoys.empty:
            print("  seismic: need buoy positions first (run buoys)")
            return
        pad = SEISMIC_MAX_KM / 111
        r = http_get(FDSN_STATION, params={
            "network": SEISMIC_NETWORKS, "channel": SEISMIC_CHANNEL, "level": "channel", "format": "text",
            "minlatitude": buoys["lat"].min() - pad, "maxlatitude": buoys["lat"].max() + pad,
            "minlongitude": buoys["lon"].min() - pad * 1.3, "maxlongitude": buoys["lon"].max() + pad * 1.3,
            "endafter": pd.Timestamp.now(tz="UTC").strftime("%Y-%m-%dT%H:%M:%S")},
            archive=("seismic", "stations", "txt"))
        cand = parse_fdsn_station_text(r.text) if r is not None else pd.DataFrame()
        if cand.empty:
            print("  seismic: no stations found")
            return
        d = np.array([haversine_km(c.lat, c.lon, buoys["lat"].to_numpy(), buoys["lon"].to_numpy())
                      for c in cand.itertuples()])
        cand["distance_km"] = d.min(axis=1).round(0)
        cand["nearest_buoy"] = buoys["station_id"].to_numpy()[d.argmin(axis=1)]
        st = cand[cand["distance_km"] <= SEISMIC_MAX_KM].sort_values("distance_km").head(SEISMIC_STATIONS_MAX)
        st = st[["seis_id", "lat", "lon", "nearest_buoy", "distance_km"]]
        upsert(con, "seismic_stations", st, replace=True)
    end = pd.Timestamp.now(tz="UTC").floor("D") + pd.Timedelta(days=1)
    start = end - pd.Timedelta(days=SEISMIC_DAYS)
    for sid in st["seis_id"]:
        try:
            r = http_get(MUSTANG_PSD, params={"target": f"{sid}.M", "starttime": f"{start:%Y-%m-%dT%H:%M:%S}",
                                              "endtime": f"{end:%Y-%m-%dT%H:%M:%S}", "format": "text"},
                         archive=("seismic", f"psd_{sid}", "txt"))
            psd = parse_mustang_psd(r.text, sid) if r is not None else pd.DataFrame()
            if psd.empty:
                print(f"  seismic {sid}: no spectra yet for this window")
                continue
            upsert(con, "seismic_psd", psd, replace=True)
            hum = hum_bands(psd)
            upsert(con, "seismic_hum", hum, replace=True)
            print(f"  seismic {sid}: {len(hum)} hourly spectra through {hum['time'].max():%Y-%m-%d %H:%M}Z")
        except Exception as e:
            print(f"  seismic {sid}: FAILED {e}", file=sys.stderr)


def hum_vs_waves(hum, summ):
    """How well does inland ground hum track offshore wave energy? Also checks the
    double-frequency rule: hum peak frequency / swell peak frequency should sit near 2."""
    if hum.empty or summ.empty:
        return pd.DataFrame()
    s = summ.dropna(subset=["hm0_m"]).copy()
    s["time"] = pd.to_datetime(s["time"], utc=True).dt.floor("h")
    waves = s.groupby("time").agg(hm0=("hm0_m", "mean"), tp=("peak_period_s", "median")).reset_index()
    rows = []
    for sid, g in hum.groupby("seis_id"):
        g = g.copy()
        g["time"] = pd.to_datetime(g["time"], utc=True).dt.floor("h")
        m = g.merge(waves, on="time").dropna(subset=["secondary_db", "hm0"])
        if len(m) < 6:
            continue
        r = float(np.corrcoef(m["secondary_db"], 20 * np.log10(m["hm0"]))[0, 1])
        ratio = (m["secondary_peak_hz"] * m["tp"]).median()
        rows.append({"seis_id": sid, "hours": len(m), "corr_with_wave_height": round(r, 3),
                     "hum_to_swell_freq_ratio": round(float(ratio), 2)})
    return pd.DataFrame(rows)


# =====================================================================================
# CONDITIONS: every buoy reading joined with tide, current, HF radar, jet, radar, moon
# =====================================================================================


def pair_buoys(buoys, tide_st, current_pred_st):
    rows = []
    for b in buoys.dropna(subset=["lat"]).itertuples():
        d = haversine_km(b.lat, b.lon, tide_st["lat"].to_numpy(), tide_st["lon"].to_numpy())
        t = tide_st.iloc[int(np.argmin(d))]
        row = {"station_id": b.station_id, "tide_station_id": t["tide_station_id"],
               "tide_distance_km": round(float(d.min()), 1), "current_station_id": None,
               "current_distance_km": None,
               "ebb_dir_deg": EBB_DIRECTION.get(t["tide_station_id"],
                                                round(float(bearing_deg(t["lat"], t["lon"], b.lat, b.lon)), 1))}
        if current_pred_st is not None and not current_pred_st.empty:
            dc = haversine_km(t["lat"], t["lon"], current_pred_st["lat"].to_numpy(),
                              current_pred_st["lon"].to_numpy())
            if dc.min() <= CURRENT_PAIR_MAX_KM:
                row["current_station_id"] = current_pred_st.iloc[int(np.argmin(dc))]["current_station_id"]
                row["current_distance_km"] = round(float(dc.min()), 1)
        rows.append(row)
    return pd.DataFrame(rows)


def _asof(left, right, tol_min):
    left, right = left.assign(time=_ns(left["time"])), right.assign(time=_ns(right["time"]))
    return pd.merge_asof(left.sort_values("time"), right.sort_values("time"), on="time",
                         direction="nearest", tolerance=pd.Timedelta(minutes=tol_min))


def build_conditions(met, pairs, levels, cpred=None, hf=None, jet=None, radar=None, buoys=None,
                     hum=None, seis_st=None, swell=None):
    if met.empty or pairs.empty:
        return pd.DataFrame()
    df = met.merge(pairs, on="station_id", how="inner")
    df["time"] = pd.to_datetime(df["time"], utc=True)
    parts = []

    for (tid, cid), g in df.groupby(["tide_station_id", df["current_station_id"].fillna("")]):
        lv = levels[levels["tide_station_id"] == tid].copy()
        if lv.empty:
            g = g.assign(observed_m=np.nan, predicted_m=np.nan, tide_rate_m_hr=np.nan)
        else:
            lv["time"] = pd.to_datetime(lv["time"], utc=True)
            lv = lv.sort_values("time").set_index("time")
            p = lv["predicted_m"].dropna()
            hrs = p.index.to_series().diff().dt.total_seconds() / 3600
            lv["tide_rate_m_hr"] = (p.diff() / hrs).rolling(3, center=True, min_periods=1).mean() \
                .reindex(lv.index)
            g = _asof(g, lv.reset_index()[["time", "observed_m", "predicted_m", "tide_rate_m_hr"]], 30)
        g = g.assign(current_cms=np.nan, station_ebb_dir=np.nan)
        if cid and cpred is not None and not cpred.empty:
            c = cpred[cpred["current_station_id"] == cid].copy()
            if not c.empty:
                c["time"] = pd.to_datetime(c["time"], utc=True)
                c = c.sort_values("bin").drop_duplicates("time")  # shallowest bin per time
                c = c.rename(columns={"velocity_major_cms": "_v", "ebb_dir_deg": "_ebb"})[["time", "_v", "_ebb"]]
                g = _asof(g.drop(columns=["current_cms", "station_ebb_dir"]), c, 20) \
                    .rename(columns={"_v": "current_cms", "_ebb": "station_ebb_dir"})
        parts.append(g)
    df = pd.concat(parts, ignore_index=True)

    df["surge_m"] = (df["observed_m"] - df["predicted_m"]).round(3)
    df["surge_alert"] = df["surge_m"] > SURGE_ALERT_M
    df["tide_stage"] = np.select([df["tide_rate_m_hr"] > 0.01, df["tide_rate_m_hr"] < -0.01],
                                 ["rising", "falling"], "slack")
    df.loc[df["tide_rate_m_hr"].isna(), "tide_stage"] = None

    # Current phase: from a real current station when one is paired, else estimated from the tide
    from_station = df["current_cms"].notna()
    est = df["tide_stage"].map({"rising": "flood", "falling": "ebb", "slack": "slack"})
    real = np.select([df["current_cms"] > 10, df["current_cms"] < -10], ["flood", "ebb"], "slack")
    df["current_phase"] = np.where(from_station, real, est)
    df["current_source"] = np.where(from_station, "current station",
                                    np.where(est.notna(), "tide estimate", None))
    ebb_dir = df["station_ebb_dir"].where(df["station_ebb_dir"].notna(), df["ebb_dir_deg"])
    travel = (df["wave_dir_deg"] + 180) % 360  # buoys report direction waves come FROM
    df["swell_vs_ebb_angle"] = angle_between(travel, ebb_dir)
    df["swell_vs_ebb"] = (df["current_phase"] == "ebb") & (df["swell_vs_ebb_angle"] > OPPOSED_ANGLE_DEG)

    # HF radar: nearest grid cell to each buoy, within 30 km and 90 minutes
    df["hf_speed_ms"] = np.nan
    df["hf_toward_deg"] = np.nan
    if hf is not None and not hf.empty and buoys is not None:
        hf = hf.copy()
        hf["time"] = pd.to_datetime(hf["time"], utc=True)
        for sid, idx in df.groupby("station_id").groups.items():
            b = buoys[buoys["station_id"] == sid]
            if b.empty or pd.isna(b.iloc[0]["lat"]):
                continue
            cells = hf[["lat", "lon"]].drop_duplicates()
            d = haversine_km(b.iloc[0]["lat"], b.iloc[0]["lon"], cells["lat"].to_numpy(), cells["lon"].to_numpy())
            if d.min() > 30:
                continue
            cell = cells.iloc[int(np.argmin(d))]
            series = hf[(hf["lat"] == cell["lat"]) & (hf["lon"] == cell["lon"])][["time", "speed_ms", "toward_deg"]]
            m = _asof(df.loc[idx, ["time"]].reset_index(), series, 90).set_index("index")
            df.loc[m.index, "hf_speed_ms"] = m["speed_ms"]
            df.loc[m.index, "hf_toward_deg"] = m["toward_deg"]

    # Jet stream position and radar intensity at the time of each reading
    df["jet_axis_lat"] = np.nan
    df["jet_max_ms"] = np.nan
    if jet is not None and not jet.empty:
        j = jet[jet["level_hpa"] == JET_LEVELS_HPA[0]].copy()
        j["time"] = pd.to_datetime(j["time"], utc=True)
        j = j.rename(columns={"axis_lat_over_area": "_ax", "max_speed_ms": "_mx"})[["time", "_ax", "_mx"]]
        m = _asof(df[["time"]].reset_index(), j, 90).set_index("index")
        df.loc[m.index, "jet_axis_lat"] = m["_ax"]
        df.loc[m.index, "jet_max_ms"] = m["_mx"]
    df["radar_max_dbz"] = np.nan
    if radar is not None and not radar.empty:
        rd = radar[["time", "max_dbz"]].copy()
        rd["time"] = pd.to_datetime(rd["time"], utc=True)
        m = _asof(df[["time"]].reset_index(), rd, 20).set_index("index")
        df.loc[m.index, "radar_max_dbz"] = m["max_dbz"]

    # Seismic hum from the seismometer paired with this buoy (nearest), within 90 minutes
    df["hum_secondary_db"] = np.nan
    if hum is not None and not hum.empty and seis_st is not None and not seis_st.empty:
        hm = hum.copy()
        hm["time"] = pd.to_datetime(hm["time"], utc=True)
        for sid, idx in df.groupby("station_id").groups.items():
            ss = seis_st[seis_st["nearest_buoy"] == sid].sort_values("distance_km")
            ss = ss if not ss.empty else seis_st.sort_values("distance_km")
            series = hm[hm["seis_id"] == ss.iloc[0]["seis_id"]][["time", "secondary_db"]]
            if series.empty:
                continue
            m = _asof(df.loc[idx, ["time"]].reset_index(), series, 90).set_index("index")
            df.loc[m.index, "hum_secondary_db"] = m["secondary_db"]

    # Swell forecast for this buoy at this time, averaged over the upstream buoys that predicted it
    df["swell_forecast_m"] = np.nan
    if swell is not None and not swell.empty:
        sf = swell.dropna(subset=["predicted_m"]).copy()
        sf["valid_time"] = pd.to_datetime(sf["valid_time"], utc=True)
        sf = sf.groupby(["down_id", "valid_time"])["predicted_m"].mean().reset_index()
        for sid, idx in df.groupby("station_id").groups.items():
            series = sf[sf["down_id"] == sid].rename(columns={"valid_time": "time"})[["time", "predicted_m"]]
            if series.empty:
                continue
            m = _asof(df.loc[idx, ["time"]].reset_index(), series, 45).set_index("index")
            df.loc[m.index, "swell_forecast_m"] = m["predicted_m"]

    mo = moon_state(df["time"]).drop(columns="time").reset_index(drop=True)
    df = pd.concat([df.reset_index(drop=True), mo], axis=1)
    keep = ["station_id", "time", "tide_station_id", "wave_height_m", "dominant_period_s",
            "wave_dir_deg", "observed_m", "predicted_m", "surge_m", "surge_alert", "tide_stage",
            "current_phase", "current_source", "current_cms", "swell_vs_ebb_angle", "swell_vs_ebb",
            "hf_speed_ms", "hf_toward_deg", "jet_axis_lat", "jet_max_ms", "radar_max_dbz",
            "hum_secondary_db", "swell_forecast_m", "moon_phase", "moon_illumination", "moon_distance_km", "moon_declination_deg",
            "moon_pull_rel", "spring_tide", "neap_tide", "king_tide_window"]
    return df[keep]


def run_conditions(con, days=7):
    buoys = query(con, "SELECT station_id, lat, lon FROM stations")
    tide_st = query(con, "SELECT * FROM tide_stations")
    if buoys.empty or tide_st.empty:
        print("  conditions: need buoys and tides first")
        return
    cps = query(con, "SELECT * FROM current_stations WHERE kind='prediction'")
    pairs = pair_buoys(buoys, tide_st, cps)
    upsert(con, "buoy_pairs", pairs, replace=True)
    since = (pd.Timestamp.now(tz="UTC") - pd.Timedelta(days=days)).strftime("%Y-%m-%dT%H:%M:%SZ")
    q = lambda t: query(con, f"SELECT * FROM {t} WHERE time >= ?", (since,))
    sw = query(con, "SELECT * FROM swell_forecast WHERE valid_time >= ?", (since,))
    cond = build_conditions(q("met_obs"), pairs, q("water_levels"), q("current_predictions"),
                            q("hf_currents"), q("jet_summary"), q("radar_composite"), buoys,
                            q("seismic_hum"), query(con, "SELECT * FROM seismic_stations"), sw)
    n = upsert(con, "conditions", cond, replace=True)
    print(f"  conditions: {n} rows")
    if cond.empty:
        return
    flags = cond[cond["surge_alert"] | cond["swell_vs_ebb"] | cond["king_tide_window"]]
    if not flags.empty:
        cols = ["station_id", "time", "wave_height_m", "surge_m", "current_phase", "current_source",
                "swell_vs_ebb", "moon_phase", "king_tide_window"]
        print("  Flagged readings (latest 15):")
        print(flags.sort_values("time").tail(15)[cols].to_string(index=False))


def run_match(con, hours):
    df = query(con, """
        SELECT g.product, g.title, g.time_start, m.station_id, m.time,
               m.wave_height_m, m.dominant_period_s, m.wave_dir_deg
        FROM granules g JOIN met_obs m
          ON ABS(julianday(m.time) - julianday(g.time_start)) * 24 <= ?
        ORDER BY g.time_start, m.station_id""", (hours,))
    print(df.to_string(index=False) if not df.empty else "No overlaps yet.")
    return df


def run_status(con):
    tables = [r[0] for r in con.execute(
        "SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")]
    for t in tables:
        cols = [r[1] for r in con.execute(f"PRAGMA table_info({t})")]
        tc = "time" if "time" in cols else ("time_start" if "time_start" in cols else None)
        n = con.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
        last = con.execute(f"SELECT MAX({tc}) FROM {t}").fetchone()[0] if tc else ""
        print(f"  {t:22s} {n:>10,} rows   {last or ''}")
    db_mb = os.path.getsize(DB_PATH) / 1e6 if os.path.exists(DB_PATH) else 0
    print(f"\n  database {db_mb:,.1f} MB, raw archive {archive_size_mb():,.1f} MB")


# =====================================================================================
# RUNNER
# =====================================================================================

def run_report(con):
    print("\nSWELL FORECAST SKILL (lower error is better; persistence = assume nothing changes)")
    sk = query(con, "SELECT * FROM swell_skill ORDER BY mae_m")
    print(sk.drop(columns="computed_at").to_string(index=False) if not sk.empty else "  none yet")
    ahead = query(con, "SELECT down_id, valid_time, ROUND(AVG(predicted_m),2) AS predicted_m, "
                       "COUNT(*) AS from_buoys FROM swell_forecast WHERE valid_time > ? "
                       "GROUP BY down_id, valid_time ORDER BY valid_time LIMIT 20",
                  (pd.Timestamp.now(tz="UTC").strftime("%Y-%m-%dT%H:%M:%SZ"),))
    print("\nSWELL ON THE WAY (next 20)")
    print(ahead.to_string(index=False) if not ahead.empty else "  none")

    print("\nSEISMIC HUM VS WAVES (ratio near 2.0 confirms the double-frequency rule)")
    hv = hum_vs_waves(query(con, "SELECT * FROM seismic_hum"), query(con, "SELECT * FROM spectrum_summary"))
    print(hv.to_string(index=False) if not hv.empty else "  need at least 6 overlapping hours")

    print("\nBIG QUAKES THIS WEEK")
    qk = query(con, f"SELECT time, mag, depth_km, place, usgs_tsunami_flag FROM quakes "
                    f"WHERE mag >= {TSUNAMI_MIN_MAG - 0.5} ORDER BY time DESC LIMIT 10")
    print(qk.to_string(index=False) if not qk.empty else "  none")
    print("\nTSUNAMI WATCH (signals seen; error = observed minus predicted arrival)")
    tw = query(con, "SELECT quake_id, station_id, kind, distance_km, predicted_arrival, error_min, "
                    "peak_amp_m, event_mode FROM tsunami_watch WHERE observed_arrival IS NOT NULL "
                    "ORDER BY predicted_arrival DESC LIMIT 20")
    print(tw.to_string(index=False) if not tw.empty else "  no tsunami signals")


JOBS = {"buoys": run_buoys, "tides": run_tides, "currents": run_currents, "hfradar": run_hfradar,
        "jet": run_jet, "radar": run_radar, "tsunami": run_tsunami, "seismic": run_seismic,
        "swell": run_swell, "nasa": run_nasa, "conditions": run_conditions}
ORDER = ["buoys", "tides", "currents", "hfradar", "jet", "radar", "tsunami", "seismic", "swell",
         "nasa", "conditions"]


def run_job(con, name):
    print(f"[{pd.Timestamp.now(tz='UTC'):%Y-%m-%d %H:%M:%S}Z] {name}")
    status = "ok"
    try:
        JOBS[name](con)
    except Exception as e:
        status = f"failed: {e}"
        print(f"  {name}: FAILED {e}", file=sys.stderr)
    upsert(con, "job_runs", pd.DataFrame([{"job": name, "last_run": pd.Timestamp.now(tz="UTC"),
                                            "last_status": status[:500]}]), replace=True)


def run_live(con):
    print(f"Live mode. Database {DB_PATH}, archive {ARCHIVE_DIR}. Ctrl+C to stop.")
    while True:
        runs = query(con, "SELECT job, last_run FROM job_runs").set_index("job")["last_run"]
        now = pd.Timestamp.now(tz="UTC")
        for name in ORDER:
            last = pd.Timestamp(runs[name]) if name in runs else None
            if last is None or (now - last) >= pd.Timedelta(minutes=SCHEDULE[name]):
                run_job(con, name)
        _time.sleep(60)


# =====================================================================================
# SELF TEST (no internet)
# =====================================================================================


def selftest():
    ok = lambda cond, msg: (_ for _ in ()).throw(AssertionError(msg)) if not cond else None
    print("Self test, offline\n")

    # Buoys
    met_txt = """#YY  MM DD hh mm WDIR WSPD GST  WVHT   DPD   APD MWD   PRES  ATMP  WTMP  DEWP  VIS PTDY  TIDE
#yr  mo dy hr mn degT m/s  m/s     m   sec   sec degT   hPa  degC  degC  degC  nmi  hPa    ft
2026 11 10 03 00 230  8.0 10.0   2.1     9   6.1  90 1015.2  14.1  22.3  10.0   MM -0.8    MM
2026 11 10 09 00 220  6.5  8.5   2.0     9   6.0  90 1015.6  14.4  22.4  10.2   MM   MM    MM
2026 11 10 09 10 220  6.5  8.5    MM    MM    MM  MM 1015.6  14.4  22.4  10.2   MM   MM    MM
"""
    met = parse_met(met_txt, "44014")
    ok(len(met) == 3 and met["wave_height_m"].isna().sum() == 1, "met parse")
    f = np.round(np.arange(0.02, 0.485, 0.01), 3)
    e = f ** -5 * np.exp(-1.25 * (0.1 / f) ** 4)
    e *= (2.0 / 4) ** 2 / np.trapezoid(e, f)
    spec = parse_spectrum("2026 11 10 03 00 9.999 " + " ".join(f"{v:.3f} ({x:.3f})" for v, x in zip(e, f)), "44014")
    sm = summarize_spectrum(spec.assign(mean_dir_deg=90.0))
    ok(abs(sm["hm0_m"].iloc[0] - 2.0) < 0.05, "spectrum wave height")
    print(f"  buoys: spectrum wave height {sm['hm0_m'].iloc[0]:.3f} m (expected 2.000)")

    # Moon vs almanac
    worst = 0
    for when, target in [("2000-01-06 18:14", 0), ("2024-04-08 18:21", 0),
                         ("2024-10-17 11:26", 180), ("2025-03-14 06:55", 180)]:
        t0 = pd.Timestamp(when, tz="UTC")
        ts = pd.date_range(t0 - pd.Timedelta(hours=12), t0 + pd.Timedelta(hours=12), freq="5min")
        off = np.abs(((moon_state(ts)["moon_phase_angle_deg"] - target + 180) % 360) - 180)
        worst = max(worst, abs((ts[int(off.argmin())] - t0).total_seconds()) / 3600)
    ok(worst < 1.0, "moon timing")
    print(f"  moon: new/full moon within {worst * 60:.0f} min of almanac on 4 known dates")

    # Tides, current predictions, pairing, conditions
    tide_meta = parse_coops_station_meta({"stations": [{"id": 8651370, "name": "Duck", "lat": 36.183, "lng": -75.747}]})
    cps = parse_coops_station_list({"stations": [
        {"id": "ACT1234", "name": "Inlet near Duck", "lat": 36.20, "lng": -75.76},
        {"id": "FAR0001", "name": "Out of area", "lat": 50.0, "lng": -10.0}]}, "prediction")
    ok(len(cps) == 1, "current station bbox filter")
    buoys = pd.DataFrame([{"station_id": "44014", "lat": 36.18, "lon": -74.84}])
    pairs = pair_buoys(buoys, pd.DataFrame([tide_meta]), cps)
    ok(pairs["current_station_id"].iloc[0] == "ACT1234", "current pairing")
    t = pd.date_range("2026-11-10 00:00", periods=240, freq="6min", tz="UTC")
    hrs = (t - t[0]).total_seconds() / 3600
    pred = 0.6 + 0.5 * np.cos(2 * np.pi * hrs / 12.42)
    levels = pd.DataFrame({"tide_station_id": "8651370", "time": t, "predicted_m": pred, "observed_m": pred + 0.4})
    # Real current lags the tide; make the 03:00 reading ebb and 09:00 flood
    cp_js = {"current_predictions": {"cp": [
        {"Time": "2026-11-10 03:00", "Velocity_Major": -45.2, "meanFloodDir": 270, "meanEbbDir": 85, "Bin": "1", "Depth": "3"},
        {"Time": "2026-11-10 09:00", "Velocity_Major": 38.0, "meanFloodDir": 270, "meanEbbDir": 85, "Bin": "1", "Depth": "3"}]}}
    cpred = parse_current_predictions(cp_js, "ACT1234")
    obs = parse_currents_obs({"data": [{"t": "2026-11-10 03:00", "s": "45.2", "d": "85", "b": "1"}]}, "X")
    ok(obs["speed_cms"].iloc[0] == 45.2, "current meter parse")

    hf_csv = ("time,latitude,longitude,water_u,water_v\nUTC,degrees_north,degrees_east,m s-1,m s-1\n"
              "2026-11-10T03:00:00Z,36.17,-74.85,0.30,0.40\n2026-11-10T03:00:00Z,36.33,-74.85,NaN,NaN\n"
              "2026-11-10T09:00:00Z,36.17,-74.85,-0.1,0.0\n")
    hf = parse_hfradar_csv(hf_csv)
    ok(len(hf) == 2 and abs(hf["speed_ms"].iloc[0] - 0.5) < 1e-6, "hf radar parse")
    ok(abs(hf["toward_deg"].iloc[0] - 36.9) < 0.1, "hf radar direction")

    pts = [(30.0, -75.0), (35.0, -75.0), (40.0, -75.0)]
    om = [{"hourly": {"time": ["2026-11-10T03:00", "2026-11-10T09:00"],
                      "wind_speed_250hPa": [20, 22], "wind_direction_250hPa": [270, 270]}},
          {"hourly": {"time": ["2026-11-10T03:00", "2026-11-10T09:00"],
                      "wind_speed_250hPa": [58, 61], "wind_direction_250hPa": [260, 255]}},
          {"hourly": {"time": ["2026-11-10T03:00", "2026-11-10T09:00"],
                      "wind_speed_250hPa": [35, 33], "wind_direction_250hPa": [280, 280]}}]
    wind = parse_open_meteo(om, pts, levels=[250])
    js = jet_summary(wind)
    ok(len(wind) == 6 and js["axis_lat_over_area"].iloc[0] == 35.0 and js["jet_over_area"].iloc[0], "jet")
    print(f"  jet: axis found at {js['axis_lat_over_area'].iloc[0]:.0f}N, {js['max_speed_ms'].iloc[0]:.0f} m/s")

    from PIL import Image
    arr = np.zeros((100, 200), dtype=np.uint8)
    arr[40:50, 80:90] = int((55 + 32) / 0.5)   # a 55 dBZ storm cell
    arr[60:80, 20:60] = int((25 + 32) / 0.5)   # light rain
    im = Image.fromarray(arr, mode="L").convert("P")
    im.putpalette([v for i in range(256) for v in (i, i, i)])
    buf = BytesIO()
    im.save(buf, format="PNG")
    wld = parse_world_file("0.1\n0\n0\n-0.1\n-80.0\n42.0\n")   # 0.1 deg pixels, covers the area
    rstats, _ = radar_stats(buf.getvalue(), wld)
    ok(abs(rstats["max_dbz"] - 55) <= 0.5 and rstats["frac_ge_50"] > 0, "radar decode")
    print(f"  radar: decoded max {rstats['max_dbz']:.1f} dBZ (expected 55)")
    radar = pd.DataFrame([{"time": pd.Timestamp("2026-11-10 03:05", tz="UTC"), "max_dbz": rstats["max_dbz"]}])

    s3 = ('<?xml version="1.0"?><ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/">'
          '<Contents><Key>2026/11/10/KMHX/KMHX20261110_225012_V06</Key><Size>9876543</Size></Contents>'
          '<Contents><Key>2026/11/10/KMHX/KMHX20261110_225012_V06_MDM</Key><Size>1000</Size></Contents>'
          '</ListBucketResult>')
    lst = parse_s3_listing(s3, "KMHX")
    ok(len(lst) == 1 and lst["time"].iloc[0].minute == 50, "nexrad listing")

    # ---- Swell forecast: downstream buoy sees exactly what the physics says it should ----
    sb = pd.DataFrame([{"station_id": "UP", "lat": 34.0, "lon": -71.75},
                       {"station_id": "DN", "lat": 34.0, "lon": -75.0}])
    sdist = float(haversine_km(34.0, -71.75, 34.0, -75.0))
    sang = float(angle_between(270, bearing_deg(34.0, -71.75, 34.0, -75.0)))
    sf = np.round(np.arange(0.05, 0.145, 0.01), 4)
    st_times = pd.date_range("2026-11-06", "2026-11-10", freq="h", tz="UTC")
    tc = pd.Timestamp("2026-11-08", tz="UTC")
    pulse = lambda t: 0.2 + np.exp(-(((t - tc) / pd.Timedelta(hours=8)) ** 2))
    amp = lambda f: 2.0 * np.exp(-((f - 0.08) / 0.03) ** 2)
    rows = []
    for t in st_times:
        for f in list(sf) + [0.25]:   # 0.25 Hz is local wind chop, must be ignored
            lag = pd.Timedelta(hours=sdist * 1000 * math.cos(math.radians(sang)) / (G / (4 * math.pi * f)) / 3600)
            rows.append({"station_id": "UP", "time": t, "freq_hz": f, "energy_m2_hz": amp(f) * pulse(t), "mean_dir_deg": 90.0})
            rows.append({"station_id": "DN", "time": t, "freq_hz": f, "energy_m2_hz": amp(f) * pulse(t - lag), "mean_dir_deg": 90.0})
    sspec = pd.DataFrame(rows)
    fc = swell_forecast(sspec, sb, now=pd.Timestamp("2026-11-10", tz="UTC"), horizon_hr=24)
    sk = swell_skill(fc)
    ok(set(fc["down_id"]) == {"DN"}, "swell only flows toward DN")
    s0 = sk.iloc[0]
    ok(s0.r > 0.97 and s0.beats_persistence and abs(s0.bias_m) < 0.05, f"swell skill {s0.to_dict()}")
    ok(fc[fc["valid_time"] > pd.Timestamp("2026-11-10", tz="UTC")]["predicted_m"].notna().any(), "swell future")
    print(f"  swell: {sdist:.0f} km apart, leads {fc['lead_hr'].min():.0f}-{fc['lead_hr'].max():.0f} h, "
          f"r={s0.r:.3f}, error {s0.mae_m:.3f} m vs persistence {s0.persistence_mae_m:.3f} m")

    # ---- Tsunami chain ----
    q = parse_usgs_geojson({"features": [{"id": "us7000test", "geometry": {"coordinates": [-60.0, 30.0, 20.0]},
        "properties": {"mag": 7.6, "time": int(pd.Timestamp("2026-11-09 12:00", tz="UTC").timestamp() * 1000),
                       "place": "test quake, central Atlantic", "tsunami": 1, "magType": "Mww"}}]})
    ok(q["mag"].iloc[0] == 7.6 and q["depth_km"].iloc[0] == 20.0, "usgs parse")
    dmeta = pd.DataFrame([{"station_id": "44402", "name": "test DART", "lat": 39.4, "lon": -70.9}])
    qt = q["time"].iloc[0]
    d_pred = qt + tsunami_travel(float(haversine_km(30.0, -60.0, 39.4, -70.9)))
    lines = ["#YY  MM DD hh mm ss T   HEIGHT", "#yr  mo dy hr mn  s -      m"]
    t_tide = lambda t: 5200 + 0.6 * math.cos(2 * math.pi * (t - qt).total_seconds() / 3600 / 12.42)
    burst0 = d_pred + pd.Timedelta(minutes=6)
    for t in pd.date_range(qt - pd.Timedelta(hours=12), qt + pd.Timedelta(hours=24), freq="15min"):
        if burst0 - pd.Timedelta(minutes=10) <= t <= burst0 + pd.Timedelta(minutes=50):
            continue
        lines.append(f"{t:%Y %m %d %H %M %S} 1 {t_tide(t):.3f}")
    for t in pd.date_range(burst0 - pd.Timedelta(minutes=10), burst0 + pd.Timedelta(minutes=50), freq="1min"):
        s = (t - burst0).total_seconds() / 60
        bump = 0.08 * math.sin(2 * math.pi * s / 20) if 0 <= s <= 40 else 0.0
        lines.append(f"{t:%Y %m %d %H %M %S} 2 {t_tide(t) + bump:.3f}")
    lines.append(f"{qt:%Y %m %d %H %M %S} 1 9999.000")
    dobs = dart_residual(parse_dart("\n".join(lines), "44402"))
    ok(dobs["height_m"].max() < 9000, "dart missing value")
    # Tide gauge with a 25 cm wave arriving 20 minutes after the deep-water estimate
    g_pred = qt + tsunami_travel(float(haversine_km(30.0, -60.0, tide_meta["lat"], tide_meta["lon"])))
    gt = pd.date_range(g_pred - pd.Timedelta(hours=8), g_pred + pd.Timedelta(hours=8), freq="6min", tz="UTC")
    gp = 0.6 + 0.5 * np.cos(2 * np.pi * (gt - gt[0]).total_seconds() / 3600 / 12.42)
    gs = ((gt - g_pred).total_seconds() / 60).to_numpy() - 20
    glv = pd.DataFrame({"tide_station_id": "8651370", "time": gt, "predicted_m": gp,
                        "observed_m": gp + np.where((gs >= 0) & (gs <= 60), 0.25 * np.sin(2 * np.pi * gs / 30), 0)})
    tw = tsunami_watch(q, dmeta, dobs, pd.DataFrame([tide_meta]), glv).set_index("station_id")
    ok(tw.loc["44402", "event_mode"] and 5 <= tw.loc["44402", "error_min"] <= 12, f"dart arrival {tw.loc['44402'].to_dict()}")
    ok(18 <= tw.loc["8651370", "error_min"] <= 30, f"gauge arrival {tw.loc['8651370'].to_dict()}")
    print(f"  tsunami: DART caught it {tw.loc['44402', 'error_min']:.0f} min after prediction "
          f"({tw.loc['44402', 'peak_amp_m'] * 100:.0f} cm), tide gauge {tw.loc['8651370', 'error_min']:.0f} min after")

    # ---- Seismic hum ----
    stx = ("#Network | Station | Location | Channel | Latitude | Longitude | Elevation | Depth | Azimuth | Dip | "
           "SensorDescription | Scale | ScaleFreq | ScaleUnits | SampleRate | StartTime | EndTime\n"
           "US|CBN||BHZ|38.2057|-77.3734|90|0|0|-90|STS-2|1E9|1|M/S|40|2000-01-01T00:00:00|\n"
           "US|CBN|10|BHZ|38.2057|-77.3734|90|0|0|-90|STS-2|1E9|1|M/S|40|2000-01-01T00:00:00|\n"
           "IU|HRV|00|BHZ|42.5064|-71.5583|200|0|0|-90|STS-1|1E9|1|M/S|20|2000-01-01T00:00:00|\n")
    sst = parse_fdsn_station_text(stx)
    ok(set(sst["seis_id"]) == {"US.CBN.--.BHZ", "IU.HRV.00.BHZ"}, "fdsn station parse")
    fr = np.round(np.logspace(-2, 0, 60), 5)
    psd_txt = ["# Network: US", "# Station: CBN"]
    hum_hours = pd.date_range("2026-11-10 00:00", periods=8, freq="h", tz="UTC")
    for i, t in enumerate(hum_hours):
        psd_txt += [f"# start: {t:%Y-%m-%dT%H:%M:%S}.000000Z", f"# end: {t + pd.Timedelta(hours=1):%Y-%m-%dT%H:%M:%S}.000000Z",
                    "# frequency(Hz), power(dB)"]
        psd_txt += [f"{f:.5f}, {-170 + (20 + 2 * i) * math.exp(-((f - 0.2) / 0.03) ** 2):.2f}" for f in fr]
    psd = parse_mustang_psd("\n".join(psd_txt), "US.CBN.--.BHZ")
    ok(psd["time"].nunique() == 8 and len(psd) == 480, "mustang parse")
    hum = hum_bands(psd)
    ok(abs(hum["secondary_peak_hz"].iloc[0] - 0.2) < 0.02, "hum peak")
    wsum = pd.DataFrame({"station_id": "44014", "time": hum_hours,
                         "hm0_m": [10 ** ((20 + 2 * i) / 20 / 10) for i in range(8)], "peak_period_s": 10.0})
    hv = hum_vs_waves(hum, wsum).iloc[0]
    ok(hv.corr_with_wave_height > 0.95 and 1.8 <= hv.hum_to_swell_freq_ratio <= 2.2, f"hum vs waves {hv.to_dict()}")
    print(f"  seismic hum: tracks wave height r={hv.corr_with_wave_height:.2f}, "
          f"hum at {hv.hum_to_swell_freq_ratio:.2f}x the swell frequency")

    seis_st = pd.DataFrame([{"seis_id": "US.CBN.--.BHZ", "lat": 38.2, "lon": -77.4, "nearest_buoy": "44014", "distance_km": 270}])
    hum_c = hum.assign(time=pd.to_datetime(["2026-11-10 03:00"] * len(hum), utc=True)).head(1)
    swell_c = pd.DataFrame([{"down_id": "44014", "valid_time": pd.Timestamp("2026-11-10 03:00", tz="UTC"), "predicted_m": 1.8}])
    cond = build_conditions(met, pairs, levels, cpred, hf, js, radar, buoys, hum_c, seis_st, swell_c)
    ok(cond.iloc[0]["hum_secondary_db"] == hum_c["secondary_db"].iloc[0] and cond.iloc[0]["swell_forecast_m"] == 1.8,
       "hum and swell in conditions")
    r3, r9 = cond.iloc[0], cond.iloc[1]
    ok(r3.current_source == "current station" and r3.current_phase == "ebb" and r3.swell_vs_ebb, "ebb vs swell")
    ok(r9.current_phase == "flood" and not r9.swell_vs_ebb, "flood")
    ok(abs(r3.surge_m - 0.4) < 0.01 and r3.surge_alert, "surge")
    ok(abs(r3.hf_speed_ms - 0.5) < 1e-6 and r3.jet_axis_lat == 35.0 and r3.radar_max_dbz > 50, "joins")
    print(f"  conditions: ebb {abs(r3.current_cms):.0f} cm/s against swell, surge {r3.surge_m:.2f} m, "
          f"HF current {r3.hf_speed_ms:.2f} m/s, jet at {r3.jet_axis_lat:.0f}N, radar {r3.radar_max_dbz:.0f} dBZ")

    gr = parse_granules({"feed": {"entry": [{"id": "G1", "title": "ATL12_x.h5",
        "time_start": "2026-11-10T03:10:00Z", "time_end": "2026-11-10T03:15:00Z",
        "links": [{"rel": "http://esipfed.org/ns/fedsearch/1.1/data#", "href": "https://x/ATL12_x.h5"}]}]}}, "ATL12")

    global ARCHIVE_DIR
    old_arch = ARCHIVE_DIR
    with tempfile.TemporaryDirectory() as d:
        ARCHIVE_DIR = os.path.join(d, "archive")
        con = db_connect(os.path.join(d, "t.db"))
        upsert(con, "stations", buoys.assign(name="VA Beach"), replace=True)
        ok(upsert(con, "met_obs", met) == 3 and upsert(con, "met_obs", met) == 0, "dedupe")
        for tbl, frame in [("water_levels", levels), ("current_predictions", cpred), ("hf_currents", hf),
                           ("jet_wind", wind), ("jet_summary", js), ("radar_composite", radar),
                           ("granules", gr), ("conditions", cond), ("buoy_pairs", pairs),
                           ("quakes", q), ("dart_stations", dmeta), ("dart_obs", dobs),
                           ("tsunami_watch", tw.reset_index()), ("seismic_stations", seis_st),
                           ("seismic_psd", psd), ("seismic_hum", hum), ("swell_forecast", fc),
                           ("swell_skill", sk),
                           ("moon_hourly", moon_hourly("2026-11-01", "2026-12-01"))]:
            ok(upsert(con, tbl, frame, replace=True) > 0, f"store {tbl}")
        ok(len(run_match(con, 0.5)) == 1, "satellite match")
        p = archive_save("buoys", "44014_met", "txt", met_txt, when=pd.Timestamp("2026-11-10 03:00", tz="UTC"))
        with gzip.open(p, "rt") as fh:
            ok(fh.read() == met_txt, "archive roundtrip")
        pk = archive_pack("2026-11-10")
        ok(os.path.getsize(pk) > 0, "pack")
        # Delta archive: second download repeats history plus one new line; only the new line is kept
        hdr = "#YY MM DD hh mm WVHT\n#yr mo dy hr mn m\n"
        first = hdr + "2026 11 10 03 00 2.1\n2026 11 10 02 00 2.0\n"
        second = hdr + "2026 11 10 04 00 2.3\n2026 11 10 03 00 2.1\n2026 11 10 02 00 2.0\n"
        t1, t2 = pd.Timestamp("2026-11-10 03:05", tz="UTC"), pd.Timestamp("2026-11-10 04:05", tz="UTC")
        ok(archive_save_delta("buoys", "TEST_met", "txt", first, when=t1) is not None, "delta first")
        p2 = archive_save_delta("buoys", "TEST_met", "txt", second, when=t2)
        with gzip.open(p2, "rt") as fh:
            kept = fh.read()
        ok(kept == hdr + "2026 11 10 04 00 2.3\n", f"delta keeps only new lines: {kept!r}")
        ok(archive_save_delta("buoys", "TEST_met", "txt", second, when=t2) is None, "delta nothing new")
        con.close()
    ARCHIVE_DIR = old_arch
    print("\n  database: every table stores and de-duplicates; archive saves and packs")
    print("\nALL CHECKS PASSED")


# =====================================================================================


def main():
    p = argparse.ArgumentParser(description="Ocean Station: live ocean, tide, current, jet stream and radar archive")
    p.add_argument("command", choices=["live", "once", "match", "status", "report", "pack", "selftest", *JOBS])
    p.add_argument("--hours", type=float, default=1.0, help="match window")
    p.add_argument("--day", help="day to pack, YYYY-MM-DD")
    a = p.parse_args()
    if a.command == "selftest":
        return selftest()
    if a.command == "pack":
        print(archive_pack(a.day or pd.Timestamp.now(tz="UTC").strftime("%Y-%m-%d")))
        return
    con = db_connect()
    if a.command == "live":
        run_live(con)
    elif a.command == "once":
        for name in ORDER:
            run_job(con, name)
    elif a.command == "match":
        run_match(con, a.hours)
    elif a.command == "status":
        run_status(con)
    elif a.command == "report":
        run_report(con)
    else:
        run_job(con, a.command)


if __name__ == "__main__":
    main()
