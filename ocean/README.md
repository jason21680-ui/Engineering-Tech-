# Ocean Station

[Live Ocean Station app](https://oceanstation.floot.app/)


Ocean Station stores coastal observations in SQLite and keeps raw downloads in a dated archive. Its default region includes Cape Hatteras. The project asks whether observations at one buoy help predict swell at another.

## Try the offline test

From this folder with Python 3.10 or later, preferably in a virtual environment, run

```sh
python3 -m pip install -r requirements.txt
python3 ocean_station.py selftest
```

The local test passed with fixture data, including database deduplication and archive packing. Live feed availability and forecast performance remain unverified. Treat all outputs as research data. Use official warning services for safety decisions.

## Collect observations

```sh
python3 ocean_station.py buoys
python3 ocean_station.py status
```

These commands require internet access for acquisition. The script lists the other feeds and schedules at the top. Keep the local database, archive and credentials private. Optional NASA file downloads are disabled by default. The offline test requires no token.
