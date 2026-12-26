#!/usr/bin/env python3
"""Compare channel results with the DNS of Lee and Moser (2015) at Re_tau = 182.

Usage: python3 compare.py DNS_DIR RESULT.json [RESULT.json ...] [--plot OUT.png]

DNS_DIR holds LM_Channel_0180_mean_prof.dat and LM_Channel_0180_vel_fluc_prof.dat
(from https://turbulence.oden.utexas.edu). RESULT.json is the child JSON of a run job.

The limits were fixed before the first run:
  friction Reynolds number within 5 %,
  mean velocity U+ within 5 % at each sampled height,
  the peak of each Reynolds stress within 10 %.
"""
import argparse, json, math, os
import numpy as np

RE_TAU = 182.088          # the DNS value; the viscosity of the runs is 1 / RE_TAU
LIMIT_RE, LIMIT_U, LIMIT_PEAK = 0.05, 0.05, 0.10


def read_dns(folder):
    mean = np.loadtxt(os.path.join(folder, "LM_Channel_0180_mean_prof.dat"), comments="%")
    fluc = np.loadtxt(os.path.join(folder, "LM_Channel_0180_vel_fluc_prof.dat"), comments="%")
    return {"yp": mean[:, 1], "U": mean[:, 2], "yp_f": fluc[:, 1], "uu": fluc[:, 2], "vv": fluc[:, 3],
            "ww": fluc[:, 4], "uv": -fluc[:, 5]}


def wall_units(res):
    """Profiles of one result in wall units of its own friction velocity."""
    utau = math.sqrt(res["force_mean"])
    p = res["profiles"]
    out = {"yp": np.array(p["y"]) * utau * RE_TAU, "U": np.array(p["U"]) / utau}
    for k in ("uu", "vv", "ww"):
        out[k] = np.array(p[k]) / utau**2
    out["uv"] = -np.array(p["uv"]) / utau**2
    return utau * RE_TAU, out


def metrics(res, dns):
    re_tau, w = wall_units(res)
    ref_u = np.interp(w["yp"], dns["yp"], dns["U"])
    err_u = (w["U"] - ref_u) / ref_u
    k = int(np.argmax(np.abs(err_u)))
    rows = [("Re_tau", re_tau, RE_TAU, re_tau / RE_TAU - 1, LIMIT_RE, ""),
            ("U+ (worst height)", w["U"][k], ref_u[k], err_u[k], LIMIT_U, "at y+ %.1f" % w["yp"][k])]
    for key, name in (("uu", "peak u'u'+"), ("vv", "peak v'v'+"), ("ww", "peak w'w'+"), ("uv", "peak -u'v'+")):
        ref = np.interp(w["yp"], dns["yp_f"], dns[key])
        a, b = w[key].max(), ref.max()
        rows.append((name, a, b, a / b - 1, LIMIT_PEAK, "at y+ %.0f" % w["yp"][int(np.argmax(w[key]))]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dns")
    ap.add_argument("results", nargs="+")
    ap.add_argument("--plot")
    a = ap.parse_args()
    dns = read_dns(a.dns)
    results = [json.load(open(f)) for f in a.results]
    for res in results:
        print(f"\n{res['case']}: {res['cells']} cells, t = {res['t']:.1f}, {res['nsum']} samples, done = {res['done']}")
        print(f"  {'quantity':20s} {'run':>9s} {'DNS':>9s} {'error':>8s} {'limit':>6s}")
        passed = True
        for name, run, ref, err, lim, note in metrics(res, dns):
            ok = abs(err) <= lim
            passed &= ok
            print(f"  {name:20s} {run:9.3f} {ref:9.3f} {100 * err:+7.1f}% {100 * lim:5.0f}% {'ok ' if ok else 'OUT'} {note}")
        print("  all limits met" if passed else "  NOT all limits met")
    if a.plot:
        plot(results, dns, a.plot)


def plot(results, dns, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels = {"channel180_kuhn": "graded grid (route G)", "channel180_layers": "layer mesh (route L)",
              "channel180_kuhn_x128": "graded grid, finer along x (check)",
              "channel180_extruded": "extruded mesh (route E)",
              "channel180_extruded_z96": "extruded mesh, finer along z"}
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    for a in ax[:2]:
        a.set_xscale("log")
        a.set_xlim(0.8, 200)
    ax[0].plot(dns["yp"][1:], dns["U"][1:], "k", label="DNS")
    ax[1].plot(dns["yp_f"][1:], dns["uu"][1:], "k")
    ax[1].plot(dns["yp_f"][1:], dns["vv"][1:], "k--")
    ax[1].plot(dns["yp_f"][1:], dns["ww"][1:], "k:")
    ax[2].plot(dns["yp_f"], dns["uv"], "k", label="DNS")
    for i, res in enumerate(results):
        _, w = wall_units(res)
        c = f"C{i}"
        label = labels.get(res["case"], res["case"])
        ax[0].plot(w["yp"], w["U"], "o-", color=c, ms=3, label=label)
        for key, style in (("uu", "o-"), ("vv", "s--"), ("ww", "^:")):
            ax[1].plot(w["yp"], w[key], style, color=c, ms=3)
        ax[2].plot(w["yp"], w["uv"], "o-", color=c, ms=3, label=label)
    ax[0].set_title("mean velocity U+")
    ax[1].set_title("u'u'+ (solid), v'v'+ (dashed), w'w'+ (dotted)")
    ax[2].set_title("shear stress -u'v'+")
    for a in ax:
        a.set_xlabel("y+")
        a.grid(alpha=0.3)
    ax[0].legend()
    fig.tight_layout()
    fig.savefig(out, dpi=130)


if __name__ == "__main__":
    main()
