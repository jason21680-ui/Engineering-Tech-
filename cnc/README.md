# Probe repeatability at one target

Five synthetic readings cluster above a 50 mm target. Can the readings agree with each other while missing the target?

Run from this folder with Python 3.

```sh
python3 repeatability.py synthetic.csv
```

| Statistic | Result | Interpretation |
| --- | ---: | --- |
| Mean signed error | +2.000 µm | Average reading minus nominal |
| Sample standard deviation | 0.707 µm | Spread around the sample mean |
| Range | 2.000 µm | Highest minus lowest reading |

The average and the range happen to match here. Adding 0.001 mm to every reading increases the average error by 1 µm and leaves both measures of spread unchanged.

The CSV uses millimetres. Keep the target, axis, approach direction and setup fixed within a series. This offline teaching example sends no controller commands. It cannot separate probe, machine, thermal and reference errors or establish a correction.
