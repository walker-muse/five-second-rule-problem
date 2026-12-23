#!/usr/bin/env python3
import csv, json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = json.load(open(os.path.join(ROOT, "results/summary.json")))
LABELS = {"wet_hard": "Watermelon / steel", "buttered_tile": "Buttered bread / tile",
          "buttered_carpet": "Buttered bread / carpet", "gummy_tile": "Gummy candy / tile",
          "bread_carpet": "Bread / carpet"}
rows = list(csv.DictReader(open(os.path.join(ROOT, "results/transfer.csv"))))

# Fig 1: pickup fraction against contact time
fig, ax = plt.subplots(figsize=(3.6, 2.8))
for name, lab in LABELS.items():
    pts = [(float(r["time_s"]), 100 * float(r["f"])) for r in rows if r["archetype"] == name]
    ax.plot([p[0] for p in pts], [p[1] for p in pts], marker="o", ms=3, label=lab)
ax.axvline(5, color="grey", ls="--", lw=1)
ax.text(5.6, 0.03, "5 s", fontsize=8, color="grey")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("Contact time (s)"); ax.set_ylabel("Bacteria transferred (%)")
ax.legend(fontsize=6.5, loc="center left"); ax.grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures/fig_transfer.pdf")); plt.close(fig)

# Fig 2: absolute CFU picked up in 5 s by floor-load scenario
fig, ax = plt.subplots(figsize=(3.6, 2.8))
loads = ["clean", "typical", "dirty", "lab"]
x = np.arange(len(loads)); w = 0.16
for i, name in enumerate(LABELS):
    vals = [R[f"{name}_cfu5_{l}"] for l in loads]
    ax.bar(x + (i - 2) * w, vals, width=w, label=LABELS[name])
ax.set_yscale("log"); ax.set_xticks(x)
ax.set_xticklabels(["Clean\n5", "Typical\n100", "Dirty\n1000", "Lab\n400000"], fontsize=7)
ax.set_xlabel("Floor load (CFU/cm$^2$)"); ax.set_ylabel("CFU picked up in 5 s")
ax.legend(fontsize=6); ax.grid(alpha=0.3, axis="y", which="both")
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures/fig_cfu.pdf")); plt.close(fig)

# Fig 3: conditional illness probability against pathogen fraction
fig, ax = plt.subplots(figsize=(3.6, 2.8))
p = np.logspace(-6, -1, 200)
for name, lab in LABELS.items():
    dose = R[f"{name}_cfu5_typical"] * p
    ax.plot(p, 100 * dose / (dose + 36), label=lab)
ax.axhline(50, color="grey", ls="--", lw=1)
ax.set_xscale("log"); ax.set_xlabel("Pathogen fraction of floor flora (assumed)")
ax.set_ylabel("Illness probability (%)")
ax.legend(fontsize=6.5); ax.grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures/fig_dose.pdf")); plt.close(fig)

# Fig 4: variance shares for log10 pathogen dose, wet food on hard floor
fig, ax = plt.subplots(figsize=(3.6, 2.4))
names = ["Pathogen\nfraction", "Floor\nload", "Contact\narea", "Pickup\nfraction"]
vals = [R["varshare_pathogen_fraction_pct"], R["varshare_floor_load_pct"],
        R["varshare_contact_area_pct"], R["varshare_pickup_fraction_pct"]]
ax.barh(names[::-1], vals[::-1])
for i, v in enumerate(vals[::-1]):
    ax.text(v + 1, i, f"{v:.0f}%", va="center", fontsize=8)
ax.set_xlim(0, 65); ax.set_xlabel("Share of variance in log$_{10}$ dose (%)")
ax.grid(alpha=0.3, axis="x")
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures/fig_variance.pdf")); plt.close(fig)
print("figures written")
