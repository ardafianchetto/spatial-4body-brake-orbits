"""Collects the run files into results.json and checks the swap corollary."""
import json
import os

from flint import arb, ctx

from krawczyk import dec_to_fmpq, pow10

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = ["main_r1e-60", "repeat_r1e-60", "box_r1e-20", "box_r1e-12", "box_r1e-9", "negative_shift10_r1e-20",
        "independent_r1e-60", "independent_r1e-20", "independent_r1e-12", "independent_r1e-13", "independent_negative_shift10",
        "real_remainder_r1e-20", "real_remainder_negative_shift10"]
KEEP = ["verdict", "K_minus_x0_abs_upper", "contraction_norm_upper", "F_x0_radius", "DF_max_radius", "det_DF",
        "min_S_lower", "min_distance_lower", "velocity_nonzero_inside_half_period", "velocity_bad_steps",
        "position_at_h_disjoint_from_X", "xyz_nonzero_on_box", "steps", "seconds", "settings", "error", "largest_step_remainder"]


def load(n):
    with open(os.path.join(HERE, n + ".json")) as f:
        return json.load(f)


ctx.dps = 90
ref = load("refined_point")
runs = {n: load(n) for n in RUNS}
x0 = [arb(dec_to_fmpq(s)) for s in ref["x0"]]
qh = [arb(s) for s in runs["main_r1e-60"]["position_at_h"]]      # holds for every start in the 1e-60 box
swap = all(bool(abs(qh[2 - i] - x0[i]) < pow10("1e-12")) for i in range(3))
out = dict(
    status="computer-assisted proof, not refereed, not yet reviewed independently",
    half_period_h=ref["half_period"], center=ref["x0"],
    existence_radius="1e-60", uniqueness_radius="1e-12",
    swapped_end_point_in_uniqueness_box=swap,
    refinement={k: ref[k] for k in ("status", "history", "det_DF", "cond_inf", "singular_values", "seconds")},
    runs={n: {k: r[k] for k in KEEP if k in r} for n, r in runs.items()}, tests=load("tests"), bound_audit=load("bound_audit"))
with open(os.path.join(HERE, "results.json"), "w") as f:
    json.dump(out, f, indent=1)
print("swap corollary:", swap)
for n, r in out["runs"].items():
    print(n, r["verdict"], r["K_minus_x0_abs_upper"], r["contraction_norm_upper"], r["steps"], r["seconds"],
          r.get("velocity_nonzero_inside_half_period"), r.get("position_at_h_disjoint_from_X"))
