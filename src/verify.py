#!/usr/bin/env python3
"""Checks that can fail. Exit nonzero on any failure."""
import csv, json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = json.load(open(os.path.join(ROOT, "results/summary.json")))
fails = []
def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  {detail}" if detail else ""))
    if not ok: fails.append(name)

# 1. Deterministic recompute of the headline, no random draws.
#    Wet food on steel: endpoints 90% at 0.5 s, 93% at 300 s, logit in log10 t.
def logit(p): return math.log(p / (1 - p))
b = (logit(0.93) - logit(0.90)) / (math.log10(300) - math.log10(0.5))
a = logit(0.90) - b * math.log10(0.5)
f5 = 1 / (1 + math.exp(-(a + b * math.log10(5))))
check("headline recompute", abs(100 * f5 - R["wet_hard_f5_pct"]) < 0.05,
      f"recomputed {100*f5:.2f}% vs stored {R['wet_hard_f5_pct']:.2f}%")
cfu = 100 * 16 * f5
check("headline CFU recompute", abs(cfu - R["wet_hard_cfu5_typical"]) / cfu < 0.001,
      f"{cfu:.0f} CFU")

# 2. Transfer fractions bounded and monotone in time for every archetype.
rows = list(csv.DictReader(open(os.path.join(ROOT, "results/transfer.csv"))))
for name in {r["archetype"] for r in rows}:
    fs = [float(r["f"]) for r in rows if r["archetype"] == name]
    check(f"monotone bounded {name}", all(0 < f < 1 for f in fs) and fs == sorted(fs))

# 3. Reality check, not used in the fit: Dawson et al. found under 0.5% transfer
#    from carpet to bologna at 5 s. Model buttered-bread/carpet at 5 s must
#    also land under 0.5%.
check("reality check carpet under 0.5 pct at 5 s", R["buttered_carpet_f5_pct"] < 0.5,
      f"model {R['buttered_carpet_f5_pct']:.2f}% vs measured <0.5%")

# 4. Second interpolation agrees on ranking and within a factor of 2 at 5 s.
check("second model ranking", R["models_same_ranking"] == 1.0)
check("second model within factor 2", R["models_max_f5_ratio"] < 2.0,
      f"max ratio {R['models_max_f5_ratio']:.2f}")

# 5. Monte Carlo median CFU matches the deterministic median-input value.
for name in ("wet_hard", "buttered_tile", "gummy_tile", "bread_carpet"):
    ratio = R[f"{name}_mc_cfu_median"] / R[f"{name}_cfu5_typical"]
    check(f"MC median {name}", 0.7 < ratio < 1.4, f"ratio {ratio:.2f}")

# 6. Dose-response sanity: dose equal to ID50 gives 50%.
dose = R["wet_hard_flip_fraction"] * R["wet_hard_cfu5_typical"]
check("flip fraction gives ID50 dose", abs(dose - 36) < 0.1, f"dose {dose:.1f}")

# 7. Variance shares sum to 100%.
s = sum(R[k] for k in R if k.startswith("varshare_"))
check("variance shares sum", abs(s - 100) < 0.5, f"{s:.1f}%")

# 8. No placeholder probability: illness figures must move when inputs move.
check("illness responds to load", R["wet_hard_pill5_dirty_mid_pct"] > 5 * R["wet_hard_pill5_mid_pct"])
check("illness responds to ID50", R["wet_hard_pill5_volunteer_pct"] < R["wet_hard_pill5_mid_pct"] / 10)

if fails:
    print(f"{len(fails)} check(s) failed"); sys.exit(1)
print("all checks passed")
