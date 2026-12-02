#!/usr/bin/env python
"""
Sets up the 5000 cases of the main study for the surfbeat rerun.

For every line of <source>/case_list_5000.txt, creates the same case folder here with a copy of
its jonswap.txt and a grid.json (dx = 5 m, time-mean output). Existing folders are left alone,
so this is safe to re-run. Writes case_list.txt in the original order, so any first N lines are
a well-spread design and each case pairs with its non-hydrostatic twin by folder name.

  python setup_cases.py
  python setup_cases.py --source /work/acd99/xbeach_metamodel --dx 5
"""
import argparse
import json
import os
import shutil

import make_grid as mg

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--source", default="/work/acd99/xbeach_metamodel", help="original 5000-case project folder")
p.add_argument("--case_list", default="case_list_5000.txt", help="case list inside --source")
p.add_argument("--dx", type=float, default=5.0, help="grid spacing (m) for every case")
a = p.parse_args()

with open(os.path.join(a.source, a.case_list)) as f:
    cases = [line.strip() for line in f if line.strip()]

info = mg.grid_info(a.dx)
spec = {"dx": a.dx, "output": "mean", **info}
made, existing, missing = 0, 0, []
for d in cases:
    src = os.path.join(a.source, d, "jonswap.txt")
    if not os.path.exists(src):
        missing.append(d)
        continue
    os.makedirs(d, exist_ok=True)
    if os.path.exists(os.path.join(d, "jonswap.txt")):
        existing += 1
    else:
        shutil.copy2(src, os.path.join(d, "jonswap.txt"))
        made += 1
    if not os.path.exists(os.path.join(d, "grid.json")):
        with open(os.path.join(d, "grid.json"), "w") as f:
            json.dump(spec, f)

kept = [d for d in cases if d not in set(missing)]
with open("case_list.txt", "w") as f:
    f.write("".join(f"{d}\n" for d in kept))
print(f"{len(kept)} cases ({made} new, {existing} already existed); grid {info['nx']} x {info['ny']} cells at dx = {a.dx:g} m")
print("Wrote case_list.txt")
if missing:
    print(f"WARNING: {len(missing)} case(s) have no jonswap.txt in {a.source}, e.g. {missing[:3]}")
