"""Summarize repeated measurements at one target in mm. Read-only, offline."""
import csv
import math
import statistics
import sys


def summary(values):
    if len(values) < 2 or not all(math.isfinite(x) for x in values):
        raise ValueError("Expected at least two finite signed errors")
    return statistics.mean(values), statistics.stdev(values), max(values)-min(values)


if __name__ == "__main__":
    with open(sys.argv[1], newline="", encoding="utf-8-sig") as source:
        rows = list(csv.DictReader(source))
    if len({float(r["target_mm"]) for r in rows}) != 1:
        raise ValueError("Use a single target per run")
    errors = [1000*(float(r["measured_mm"])-float(r["target_mm"])) for r in rows]
    print("Samples:", len(errors))
    for label, value in zip(("Mean signed error", "Sample standard deviation", "Range"),
                            summary(errors)):
        print(f"{label}: {value:.3f} µm")
