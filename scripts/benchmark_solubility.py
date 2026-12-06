"""Run: PYTHONPATH=src python scripts/benchmark_solubility.py DATA_DIR OUTPUT_DIR"""
import csv
from collections import Counter
from pathlib import Path
from statistics import mean
import sys

import matplotlib.pyplot as plt
from numpy import linspace

from pypitzer import FluidInclusionProblem, FluidInclusionSolver

data = Path(sys.argv[1])
output = Path(sys.argv[2])
output.mkdir(parents=True, exist_ok=True)
solver = FluidInclusionSolver()
systems = ("NaCl", "KCl", "NaCl-KCl")
records = []
for system in systems:
    name = system + "-H2O"
    mixed = system == "NaCl-KCl"
    path = data / ("ternary" if mixed else "") / name / "fit" / (name + ".csv")
    with path.open(encoding="utf-8-sig", newline="") as file:
        for line, row in enumerate(csv.DictReader(file), 2):
            if row["data_type"] != "solubility":
                continue
            t = float(row["t"])
            if t <= 25:
                continue
            phase = row["solid"].strip() if mixed else row["solid"].strip().removesuffix("a").removesuffix("b")
            observed = float((row["Cl-"] if mixed else row["m"]) or "nan")
            sodium = float(row["Na+"] or "nan") if mixed else 0
            ratio = float(row["K+"] or "nan") / sodium if sodium > 0 else None
            record = dict(system=system, source=str(path), line=line, reference=row.get("ref", ""),
                          solid=row["solid"], phase=phase, temperature_c=t, k_na=ratio,
                          observed_m=observed, predicted_m=None, error_pct=None,
                          status="", detail="")
            records.append(record)
            if row["fit_rm"].strip() in ("1", "1.0"):
                record["status"] = "flagged"
            elif t > 200:
                record["status"] = "above import cap"
            elif not observed > 0 or phase not in ("NaCl", "KCl") or (mixed and not (ratio is not None and ratio > 0)):
                record["status"] = "outside benchmark composition or phase"
            else:
                try:
                    result = solver.solve(FluidInclusionProblem(
                        {"K+": ratio} if mixed else {}, phase, t,
                        internal_standard="K+" if system == "KCl" else "Na+",
                    ))
                    predicted = result.molalities["Cl-"]
                    record.update(predicted_m=predicted, error_pct=100 * (predicted / observed - 1),
                                  status="solved", detail=str(result.missing_parameters))
                except (ValueError, RuntimeError) as exc:
                    record.update(status="failed", detail=str(exc))

with (output / "benchmark.csv").open("w", newline="") as file:
    writer = csv.DictWriter(file, fieldnames=list(records[0]))
    writer.writeheader()
    writer.writerows(records)

ink = "#4d4d4d"
plt.rcParams.update({"font.family": "Arial", "text.color": ink, "axes.labelcolor": ink,
                     "axes.edgecolor": ink, "xtick.color": ink, "ytick.color": ink})
fig, axes = plt.subplots(2, 3, figsize=(12, 6.8), layout="constrained")
fig.suptitle("PyPitzer solubility benchmark  |  PHREEQC-derived parameters", fontsize=17)
for i, system in enumerate(systems):
    rows = [row for row in records if row["system"] == system]
    solved = [row for row in rows if row["status"] == "solved"]
    print(system, Counter(row["status"] for row in rows))
    print("range, MAPE, bias, max", min(r["temperature_c"] for r in solved),
          max(r["temperature_c"] for r in solved), mean(abs(r["error_pct"]) for r in solved),
          mean(r["error_pct"] for r in solved), max(abs(r["error_pct"]) for r in solved))
    ax, err = axes[:, i]
    low = min(min(r["observed_m"], r["predicted_m"]) for r in solved)
    high = max(max(r["observed_m"], r["predicted_m"]) for r in solved)
    ax.plot([low, high], [low, high], "--", color="#999999", linewidth=1)
    err.axhline(0, linestyle="--", color="#999999", linewidth=1)
    for phase, color, marker in (("NaCl", "#176c9c", "o"), ("KCl", "#b54d24", "^")):
        subset = [r for r in solved if r["phase"] == phase]
        if not subset:
            continue
        ax.scatter([r["observed_m"] for r in subset], [r["predicted_m"] for r in subset],
                   c=color, marker=marker, s=20, alpha=.74, label=phase + " solid")
        err.scatter([r["temperature_c"] for r in subset], [r["error_pct"] for r in subset],
                    c=color, marker=marker, s=20, alpha=.74)
    ax.set(title=f"{system}  |  n = {len(solved)}", xlabel="Measured chloride (mol/kg)")
    ax.set_aspect("equal", adjustable="box")
    ax.legend(frameon=False, fontsize=8)
    err.set(xlabel="Temperature (°C)")
    for panel in (ax, err):
        panel.grid(alpha=.16)
        panel.set_axisbelow(True)
axes[0, 0].set_ylabel("Predicted chloride (mol/kg)")
axes[1, 0].set_ylabel("Signed relative error (%)")
fig.savefig(output / "benchmark.png", dpi=190)
plt.close(fig)

fig, axes = plt.subplots(2, 3, figsize=(12, 7), layout="constrained")
fig.suptitle("Solubility curves and PyPscFit measurements", fontsize=17)
solved = [r for r in records if r["status"] == "solved"]
colors = {"NaCl": "#176c9c", "KCl": "#b54d24"}
for ax, salt in zip(axes[0], systems[:2]):
    rows = [r for r in solved if r["system"] == salt]
    t = linspace(25.01, 200, 90)
    predicted = [solver.solve(FluidInclusionProblem(
        {}, salt, x, internal_standard="Na+" if salt == "NaCl" else "K+"
    )).molalities["Cl-"] for x in t]
    ax.plot(t, predicted, color=colors[salt], label="PyPitzer")
    ax.scatter([r["temperature_c"] for r in rows], [r["observed_m"] for r in rows],
               color=colors[salt], edgecolor="white", linewidth=.6, s=28, label="Experiment", zorder=3)
    ax.set(title=salt + r"–H$_2$O", xlabel="Temperature (°C)")
    ax.legend(frameon=False)
axes[0, 2].axis("off")
axes[0, 2].text(.06, .65, "Lines   PyPitzer prediction\nPoints   Experiment\n\nMixed panels hold temperature fixed.\nColor identifies the saturating solid.",
               transform=axes[0, 2].transAxes, linespacing=1.6)
mixed_rows = [r for r in solved if r["system"] == "NaCl-KCl"]
temperatures = sorted(Counter(r["temperature_c"] for r in mixed_rows).most_common(3))
for ax, (t, _) in zip(axes[1], temperatures):
    for phase, color in colors.items():
        rows = [r for r in mixed_rows if r["temperature_c"] == t and r["phase"] == phase]
        if not rows:
            continue
        ratios = linspace(min(r["k_na"] for r in rows), max(r["k_na"] for r in rows), 55)
        predicted = [solver.solve(FluidInclusionProblem(
            {"K+": ratio}, phase, t
        )).molalities["Cl-"] for ratio in ratios]
        ax.plot(ratios, predicted, color=color, label=phase + " solid")
        ax.scatter([r["k_na"] for r in rows], [r["observed_m"] for r in rows],
                   color=color, edgecolor="white", linewidth=.6, s=28, zorder=3)
    ax.set(title=r"NaCl–KCl–H$_2$O" + f" at {t:g} °C", xlabel="K/Na molar ratio")
    ax.legend(frameon=False)
for ax in (axes[0, 0], axes[1, 0]):
    ax.set_ylabel("Chloride molality (mol/kg)")
for ax in (*axes[0, :2], *axes[1]):
    ax.grid(alpha=.16)
    ax.set_axisbelow(True)
fig.savefig(output / "prediction-curves.png", dpi=190)
