#!/usr/bin/env python3
"""Five-second-rule model.

Three estimands are kept separate throughout:
  1. pickup fraction f(food, surface, time), anchored to published transfer
     measurements at under 1 s and at 300 s, interpolated on a logit scale
     against log10 contact time;
  2. absolute bacteria picked up, CFU = floor load x contact area x f;
  3. conditional pathogen dose and illness probability, which additionally
     require an assumed pathogen fraction of the floor flora and a
     dose-response curve.  Estimand 3 is conditional and labelled as such.
"""
import csv, json, math, os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rng = np.random.default_rng(20261223)

def logit(p): return math.log(p / (1 - p))
def inv_logit(x): return 1 / (1 + math.exp(-x))

# --- load inputs -----------------------------------------------------------
arch = {}
with open(os.path.join(ROOT, "data/inputs.csv")) as fh:
    for row in csv.DictReader(fh):
        t0, f0, t1, f1 = (float(row[k]) for k in ("t_low_s", "f_low", "t_high_s", "f_high"))
        b = (logit(f1) - logit(f0)) / (math.log10(t1) - math.log10(t0))
        a = logit(f0) - b * math.log10(t0)
        # second, independent interpolation: power law f = c t^k, capped at 1
        k = math.log(f1 / f0) / math.log(t1 / t0)
        c = f0 / t0 ** k
        arch[row["archetype"]] = dict(food=row["food"], surface=row["surface"],
                                      a=a, b=b, c=c, k=k, f0=f0, f1=f1)
scen = {}
with open(os.path.join(ROOT, "data/scenarios.csv")) as fh:
    for row in csv.DictReader(fh):
        scen[row["name"]] = float(row["value"])

def frac(name, t):            # primary model
    d = arch[name]; return inv_logit(d["a"] + d["b"] * math.log10(t))
def frac_power(name, t):      # independent second model
    d = arch[name]; return min(1.0, d["c"] * t ** d["k"])

TIMES = [0.5, 1, 5, 30, 300]
A = scen["contact_area"]
LOADS = {"clean": scen["clean_surface_load"], "typical": scen["typical_fomite_load"],
         "dirty": scen["dirty_floor_load"], "lab": scen["lab_surface_load"]}
ID50 = scen["illness_id50"]

def p_ill(dose, id50=ID50, shape=1.0):
    return dose ** shape / (dose ** shape + id50 ** shape)

R = {}
rows = []
for name in arch:
    for t in TIMES:
        rows.append(dict(archetype=name, time_s=t, f=frac(name, t), f_power=frac_power(name, t)))
    R[f"{name}_f5_pct"] = 100 * frac(name, 5)
    R[f"{name}_f05_pct"] = 100 * frac(name, 0.5)
    R[f"{name}_f300_pct"] = 100 * frac(name, 300)
    R[f"{name}_ratio_5_vs_05"] = frac(name, 5) / frac(name, 0.5)
    R[f"{name}_ratio_300_vs_5"] = frac(name, 300) / frac(name, 5)
    R[f"{name}_ratio_30_vs_3"] = frac(name, 30) / frac(name, 3)
    R[f"{name}_f5_power_pct"] = 100 * frac_power(name, 5)
    for lname, load in LOADS.items():
        R[f"{name}_cfu5_{lname}"] = load * A * frac(name, 5)

# headline contrasts
R["wet_vs_gummy_f5"] = frac("wet_hard", 5) / frac("gummy_tile", 5)
R["wet_vs_breadcarpet_f5"] = frac("wet_hard", 5) / frac("bread_carpet", 5)
R["tile_vs_carpet_buttered_f5"] = frac("buttered_tile", 5) / frac("buttered_carpet", 5)
R["lab_vs_typical_load"] = LOADS["lab"] / LOADS["typical"]

# conditional pathogen dose at 5 s, typical load
for name in arch:
    cfu = R[f"{name}_cfu5_typical"]
    for plabel in ("low", "mid", "high"):
        dose = cfu * scen[f"pathogen_fraction_{plabel}"]
        R[f"{name}_dose5_{plabel}"] = dose
        R[f"{name}_pill5_{plabel}_pct"] = 100 * p_ill(dose)
# same, dirty floor, mid fraction; and volunteer-ID50 stress
for name in arch:
    dose = R[f"{name}_cfu5_dirty"] * scen["pathogen_fraction_mid"]
    R[f"{name}_pill5_dirty_mid_pct"] = 100 * p_ill(dose)
    dose_t = R[f"{name}_dose5_mid"]
    R[f"{name}_pill5_volunteer_pct"] = 100 * p_ill(dose_t, id50=scen["volunteer_id50"])
    R[f"{name}_pill5_shape05_pct"] = 100 * p_ill(dose_t, shape=0.5)
    R[f"{name}_pill5_shape2_pct"] = 100 * p_ill(dose_t, shape=2.0)

# flip thresholds: pathogen fraction at which dose = illness ID50 (typical load, 5 s)
for name in arch:
    R[f"{name}_flip_fraction"] = ID50 / R[f"{name}_cfu5_typical"]
# floor load at which dose = ID50 if pathogen fraction is mid
for name in arch:
    R[f"{name}_flip_load_mid"] = ID50 / (A * frac(name, 5) * scen["pathogen_fraction_mid"])

# --- Monte Carlo -----------------------------------------------------------
N = 200_000
logL = rng.normal(math.log10(LOADS["typical"]), 1.0, N)          # assumed spread
L = np.clip(10 ** logL, 0.1, 1e5)
area = 10 ** rng.normal(math.log10(A), 0.3, N)                   # assumed spread
logp = rng.uniform(-6, -2, N)                                    # assumed, labelled a guess
pfrac = 10 ** logp
mc = {}
for name in ("wet_hard", "buttered_tile", "gummy_tile", "bread_carpet"):
    logit_f = rng.normal(logit(frac(name, 5)), 0.5, N)           # assumed spread
    f = 1 / (1 + np.exp(-logit_f))
    cfu = L * area * f
    dose = cfu * pfrac
    pill = dose / (dose + ID50)
    mc[name] = dict(cfu=cfu, dose=dose, pill=pill, log10f=np.log10(f))
    R[f"{name}_mc_cfu_median"] = float(np.median(cfu))
    R[f"{name}_mc_cfu_p05"] = float(np.percentile(cfu, 5))
    R[f"{name}_mc_cfu_p95"] = float(np.percentile(cfu, 95))
    R[f"{name}_mc_dose_median"] = float(np.median(dose))
    R[f"{name}_mc_pill_median_pct"] = 100 * float(np.median(pill))
    R[f"{name}_mc_pill_mean_pct"] = 100 * float(np.mean(pill))
    R[f"{name}_mc_pill_p95_pct"] = 100 * float(np.percentile(pill, 95))

# variance shares for log10 dose (wet_hard), analytic components + MC f term
var = {"floor_load": 1.0 ** 2, "contact_area": 0.3 ** 2,
       "pickup_fraction": float(np.var(mc["wet_hard"]["log10f"])),
       "pathogen_fraction": (4.0 ** 2) / 12}
tot = sum(var.values())
for kk, vv in var.items():
    R[f"varshare_{kk}_pct"] = 100 * vv / tot

# rank agreement between the two interpolations at 5 s
order1 = sorted(arch, key=lambda n: frac(n, 5))
order2 = sorted(arch, key=lambda n: frac_power(n, 5))
R["models_same_ranking"] = 1.0 if order1 == order2 else 0.0
R["models_max_f5_ratio"] = max(max(frac(n, 5), frac_power(n, 5)) /
                               min(frac(n, 5), frac_power(n, 5)) for n in arch)

# stress tests on the wet-hard headline CFU at 5 s, typical load
base = R["wet_hard_cfu5_typical"]
R["stress_area4_cfu"] = LOADS["typical"] * 4 * frac("wet_hard", 5)
R["stress_area64_cfu"] = LOADS["typical"] * 64 * frac("wet_hard", 5)
R["stress_f_tenth_cfu"] = base / 10
R["stress_time1_cfu"] = LOADS["typical"] * A * frac("wet_hard", 1)
R["stress_time300_cfu"] = LOADS["typical"] * A * frac("wet_hard", 300)

os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
with open(os.path.join(ROOT, "results/transfer.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["archetype", "time_s", "f", "f_power"])
    w.writeheader(); w.writerows(rows)
with open(os.path.join(ROOT, "results/summary.json"), "w") as fh:
    json.dump(R, fh, indent=1, sort_keys=True)

# Curated numbers the prose must cite; fill.py fails if any go unused.
PLACEHOLDER_KEYS = [
 "wet_hard_f05_pct","wet_hard_f5_pct","wet_hard_f300_pct","wet_hard_ratio_5_vs_05",
 "wet_hard_ratio_300_vs_5","buttered_tile_f05_pct","buttered_tile_f5_pct",
 "buttered_tile_f300_pct","buttered_tile_ratio_5_vs_05","buttered_tile_ratio_300_vs_5",
 "buttered_tile_ratio_30_vs_3","buttered_carpet_f5_pct","buttered_carpet_f300_pct",
 "gummy_tile_f05_pct","gummy_tile_f5_pct","gummy_tile_f300_pct","bread_carpet_f5_pct",
 "bread_carpet_f300_pct","wet_vs_gummy_f5","wet_vs_breadcarpet_f5",
 "tile_vs_carpet_buttered_f5","lab_vs_typical_load",
 "wet_hard_cfu5_clean","wet_hard_cfu5_typical","wet_hard_cfu5_dirty","wet_hard_cfu5_lab",
 "buttered_tile_cfu5_typical","buttered_carpet_cfu5_typical","gummy_tile_cfu5_typical",
 "bread_carpet_cfu5_typical","buttered_tile_cfu5_lab","gummy_tile_cfu5_lab",
 "wet_hard_dose5_low","wet_hard_dose5_mid","wet_hard_dose5_high",
 "wet_hard_pill5_low_pct","wet_hard_pill5_mid_pct","wet_hard_pill5_high_pct",
 "wet_hard_pill5_dirty_mid_pct","wet_hard_pill5_volunteer_pct",
 "wet_hard_pill5_shape05_pct","wet_hard_pill5_shape2_pct",
 "buttered_tile_pill5_mid_pct","buttered_tile_pill5_high_pct",
 "gummy_tile_pill5_mid_pct","bread_carpet_pill5_mid_pct",
 "wet_hard_flip_fraction","buttered_tile_flip_fraction","gummy_tile_flip_fraction",
 "bread_carpet_flip_fraction","wet_hard_flip_load_mid",
 "wet_hard_mc_cfu_median","wet_hard_mc_cfu_p05","wet_hard_mc_cfu_p95",
 "wet_hard_mc_pill_median_pct","wet_hard_mc_pill_mean_pct","wet_hard_mc_pill_p95_pct",
 "buttered_tile_mc_pill_median_pct","gummy_tile_mc_pill_median_pct",
 "bread_carpet_mc_pill_median_pct",
 "varshare_pathogen_fraction_pct","varshare_floor_load_pct",
 "varshare_contact_area_pct","varshare_pickup_fraction_pct",
 "models_max_f5_ratio","buttered_tile_f5_power_pct","wet_hard_f5_power_pct",
 "stress_area4_cfu","stress_area64_cfu","stress_f_tenth_cfu",
 "stress_time1_cfu","stress_time300_cfu",
]
with open(os.path.join(ROOT, "results/placeholders.json"), "w") as fh:
    json.dump({k: R[k] for k in PLACEHOLDER_KEYS}, fh, indent=1, sort_keys=True)

print(f"wet_hard f5={R['wet_hard_f5_pct']:.1f}%  cfu5_typical={base:.0f}")
print(f"buttered_tile f5={R['buttered_tile_f5_pct']:.2f}%  buttered_carpet f5={R['buttered_carpet_f5_pct']:.2f}%")
print(f"gummy_tile f5={R['gummy_tile_f5_pct']:.2f}%  bread_carpet f5={R['bread_carpet_f5_pct']:.3f}%")
print(f"var shares: " + ", ".join(f"{k}={R[f'varshare_{k}_pct']:.0f}%" for k in var))
