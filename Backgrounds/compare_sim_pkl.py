"""Compare the simulation pkl files that Wrapup_analysis_v4 and Wrapup_analysis_claude_v1 read,
using the same quantities calculate_rejection_by_row_v2 takes from them.

The left axis of gamma_rejection_plot_PSN_v3 is
    Rejection Rate KeV = Clean Rate [mHz] / (Rate_factor * total primary energy [keV])
so for the same experimental data the two plots differ by the ratio of
    Rate_factor * total primary energy        (pure pkl: [0] * [6][0])
The right axis is set from the ratio KeV / Xenon Abs, which uses
    Rate_factor_doped * total Xe counts       (doped pkl: [0] * [2][0])

Usage (on the Linux machine):  python compare_sim_pkl.py [volume]    (volume default "bulk")
"""
import pickle
import sys

GR = "/lzdata/runzezhang/result/GR_sims/"
volume = sys.argv[1] if len(sys.argv) > 1 else "bulk"
T = 119.6
FILES = {
    "v4 (Custom)": {
        "pure": GR + f"Cs{volume}_output_5E6_ERv2.pkl",
        "doped": GR + f"Cs{volume}_doped_output_full_track.pkl"},
    "claude_v1 (Custom_Claude)": {
        "pure": GR + f"gamma/cs137/run_{T}K_nd/cs137{volume}_output_parallel_{T}K.pkl",
        "doped": GR + f"gamma/cs137/run_{T}K_dp/cs137{volume}_doped_output_parallel_{T}K.pkl"},
}

res = {}
for label, f in FILES.items():
    print(f"\n=== {label}")
    r = {}
    with open(f["pure"], "rb") as fh:
        p = pickle.load(fh)
    edges = p[1][0][1]
    r["Rate_factor"] = p[0]
    r["all counts"] = p[2][0]
    r["primary counts"] = p[5][0]
    r["primary energy [keV]"] = p[6][0]
    r["PK denominator [mHz*keV]"] = p[0] * p[6][0]          # Rate_factor * total primary energy
    r["first-bin entries (all)"] = p[1][0][0][0]             # entries with ER_near < 1 keV
    print(f"  pure : {f['pure']}")
    print(f"         energy bins {len(edges) - 1}, {edges[0]:g} to {edges[-1]:g} keV, width {edges[1] - edges[0]:g} keV")
    try:
        with open(f["doped"], "rb") as fh:
            d = pickle.load(fh)
        r["doped Rate_factor"] = d[0]
        r["Xe counts"] = d[2][0]
        r["PX denominator [mHz]"] = d[0] * d[2][0]           # Rate_factor_doped * Xe counts
        print(f"  doped: {f['doped']}")
    except FileNotFoundError:
        print(f"  doped: NOT FOUND {f['doped']}")
    for k, v in r.items():
        print(f"  {k:28s} {v:.6g}")
    res[label] = r

a, b = list(res)
print(f"\nratio {b} / {a}  (rejection scales with the INVERSE of the denominators)")
for k in res[a]:
    if k in res[b] and res[a][k]:
        print(f"  {k:28s} {res[b][k] / res[a][k]:.4g}")
if "PK denominator [mHz*keV]" in res[a]:
    x = res[a]["PK denominator [mHz*keV]"] / res[b]["PK denominator [mHz*keV]"]
    print(f"\nexpected left-axis change (same experiment, same rate_factor): x{x:.3g}")
