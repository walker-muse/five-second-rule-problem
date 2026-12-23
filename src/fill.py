#!/usr/bin/env python3
"""Fill @@key@@ placeholders in report.template.tex from results/summary.json.
Fails on any leftover placeholder or any summary key the template never uses
(keys listed in ALLOW_UNUSED are exempt, for README-only numbers)."""
import json, math, os, re, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = json.load(open(os.path.join(ROOT, "results/placeholders.json")))
ALLOW_UNUSED = set()  # template must use every curated placeholder

def fmt(v):
    if v == 0: return "0"
    if abs(v) >= 100:
        # two significant figures, thousands separators, no exponent
        digits = int(math.floor(math.log10(abs(v)))) - 1
        r = round(v, -digits) if digits > 0 else v
        return f"{r:,.0f}" if abs(r) >= 100 else f"{r:.2g}"
    return f"{v:.2g}"

tpl = open(os.path.join(ROOT, "report.template.tex")).read()
keys = set(re.findall(r"@@([a-z0-9_]+)@@", tpl))
unknown = keys - set(R)
if unknown:
    print("unknown placeholders:", sorted(unknown)); sys.exit(1)
unused = set(R) - keys - ALLOW_UNUSED
if unused:
    print("unused summary keys:", sorted(unused)); sys.exit(1)
out = re.sub(r"@@([a-z0-9_]+)@@", lambda m: fmt(R[m.group(1)]), tpl)
if "@@" in out:
    print("leftover placeholder"); sys.exit(1)
open(os.path.join(ROOT, "report.tex"), "w").write(out)
print(f"filled {len(keys)} placeholders")
