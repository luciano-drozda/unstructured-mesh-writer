#!/usr/bin/env python3
"""Compare periodic hill results with the DNS of Xiao et al. (2020) at Re = 5600.

Usage: python3 compare.py DNS_DIR RESULT.json [RESULT.json ...] [--plot OUT.png]

DNS_DIR is the folder pehill-29-cases-DNS/alph10-9-3036 of
https://github.com/xiaoh/para-database-for-PIML (mean_files.dat, rms_files1.dat, rms_files2.dat).
The columns that these files call rms hold variances. RESULT.json is the child JSON of a run job.

The limits were fixed before the first cluster run:
  mean velocity U: root mean square difference on each of the 10 profiles at most 0.05 bulk velocities,
  the largest value over all profiles of each Reynolds stress (uu, vv, ww, -uv) within 15 %,
  reattachment length within 10 % of the measured 4.83 (Rapp 2009), that is from 4.35 to 5.31.
For comparison, the LES of Breuer et al. (2009) gives a reattachment at 5.09.
"""
import argparse, json
import numpy as np

LIMIT_U, LIMIT_PEAK = 0.05, 0.15
X_EXPERIMENT, LIMIT_REATT = 4.83, 0.10
NY_DNS = 385


def read_dns(folder):
    mean = np.loadtxt(folder + "/mean_files.dat")
    r1 = np.loadtxt(folder + "/rms_files1.dat")
    r2 = np.loadtxt(folder + "/rms_files2.dat")
    nx = len(mean) // NY_DNS
    grid = lambda a, k: a[:, k].reshape(NY_DNS, nx)
    d = {"x": grid(mean, 0)[0], "y": grid(mean, 1)[:, 0], "U": grid(mean, 2), "V": grid(mean, 3),
         "uu": grid(r1, 2), "vv": grid(r1, 3), "ww": grid(r1, 4), "uv": grid(r2, 2)}
    return d


def at(dns, key, xf, yy):
    """Bilinear value of a DNS field at the points (xf, yy). x is periodic with the length 9."""
    x, y, f = dns["x"], dns["y"], dns[key]
    out = np.empty(len(xf))
    nx = len(x)
    dx = 9.0 / nx
    for k, (a, b) in enumerate(zip(xf, yy)):
        s = (a % 9.0) / dx
        i = int(s) % nx
        w = s - int(s)
        col = (1 - w) * f[:, i] + w * f[:, (i + 1) % nx]
        out[k] = np.interp(b, y, col)
    return out


def crossings(x, u):
    """Separation and reattachment on the floor line: the first change from + to - after the crest and the
    next change from - to +. None when there is no such change."""
    sep = reatt = None
    for i in range(len(x) - 1):
        if u[i] * u[i + 1] < 0:
            xc = x[i] + (x[i + 1] - x[i]) * u[i] / (u[i] - u[i + 1])
            if u[i] > 0 and sep is None:
                sep = xc
            elif u[i] < 0 and sep is not None and reatt is None:
                reatt = xc
    return sep, reatt


def metrics(res, dns):
    p = res["profiles"]
    x, y = np.array(p["x"]), np.array(p["y"])
    stations = sorted(set(p["x"]))
    ref = {k: at(dns, k, x, y) for k in ("U", "uu", "vv", "ww", "uv")}
    run = {k: np.array(p[k]) for k in ("U", "uu", "vv", "ww", "uv")}
    rms = {s: float(np.sqrt(np.mean((run["U"] - ref["U"])[x == s] ** 2))) for s in stations}
    worst = max(rms, key=rms.get)
    rows = [("U, worst station rms", rms[worst], 0.0, rms[worst], LIMIT_U, "at x/h %.2f" % worst)]
    for key, name, sign in (("uu", "peak u'u'", 1), ("vv", "peak v'v'", 1), ("ww", "peak w'w'", 1),
                            ("uv", "peak -u'v'", -1)):
        a, b = (sign * run[key]).max(), (sign * ref[key]).max()
        k = int(np.argmax(sign * run[key]))
        rows.append((name, a, b, a / b - 1, LIMIT_PEAK, "at x/h %.2f" % x[k]))
    fx = np.array(p["floor_x"])
    sep, reatt = crossings(fx, np.array(p["floor_U"]))
    yf = np.array([height(s) for s in fx]) + 0.01
    dsep, dreatt = crossings(fx, at(dns, "U", fx, yf))
    err = float("inf") if reatt is None else reatt / X_EXPERIMENT - 1
    rows.append(("reattachment x/h", reatt if reatt else float("nan"), X_EXPERIMENT, err, LIMIT_REATT,
                 "DNS %.2f, LES 5.09" % dreatt))
    return rows, (sep, dsep)


def height(x):
    """Height of the hill at the flow coordinate x."""
    from make_config import height as h
    s = x % 9.0
    return h(min(s, 9.0 - s))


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
        rows, (sep, dsep) = metrics(res, dns)
        print(f"  {'quantity':22s} {'run':>8s} {'ref':>8s} {'error':>8s} {'limit':>6s}")
        passed = True
        for name, run, ref, err, lim, note in rows:
            ok = abs(err) <= lim
            passed &= ok
            if name.startswith("U,"):
                print(f"  {name:22s} {run:8.4f} {'':8s} {'':8s} {lim:6.2f} {'ok ' if ok else 'OUT'} {note}")
            else:
                print(f"  {name:22s} {run:8.4f} {ref:8.4f} {100 * err:+7.1f}% {100 * lim:5.0f}% {'ok ' if ok else 'OUT'} {note}")
        print(f"  separation x/h: run {sep}, DNS {dsep} (not graded)")
        print("  all limits met" if passed else "  NOT all limits met")
    if a.plot:
        plot(results, dns, a.plot)


def plot(results, dns, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(5, 1, figsize=(13, 17))
    xs = np.linspace(0, 9, 600)
    panels = [("U", 0.8, "mean velocity U"), ("uu", 5.0, "u'u'"), ("ww", 8.0, "w'w'"), ("uv", -15.0, "-u'v'")]
    for k, (key, scale, title) in enumerate(panels):
        a = ax[k]
        a.fill_between(xs, [height(s) for s in xs], color="0.85")
        for i, res in enumerate(results):
            p = res["profiles"]
            x, y = np.array(p["x"]), np.array(p["y"])
            for s in sorted(set(p["x"])):
                m = x == s
                if i == 0:
                    yd = np.linspace(height(s) + 0.005, 3.03, 300)
                    a.plot(s + scale * at(dns, key, np.full(300, s), yd), yd, "k", lw=1, label="DNS" if s < 0.1 else None)
                a.plot(s + scale * np.array(p[key])[m], y[m], color=f"C{i}", lw=1, label=res["case"] if s < 0.1 else None)
        a.set_title(f"{title} (profile drawn at its station, times {abs(scale):g})")
        a.set_xlim(-0.3, 9.3)
        a.set_ylim(0, 3.036)
    ax[0].legend(loc="upper right")
    a = ax[4]
    for i, res in enumerate(results):
        p = res["profiles"]
        fx = np.array(p["floor_x"])
        if i == 0:
            a.plot(fx, at(dns, "U", fx, np.array([height(s) for s in fx]) + 0.01), "k", label="DNS")
        a.plot(fx, p["floor_U"], color=f"C{i}", label=res["case"])
    a.axhline(0, color="0.6", lw=0.8)
    a.set_xlim(-0.3, 9.3)
    a.set_title("U at 0.01 above the lower wall (a change of sign is separation or reattachment)")
    a.set_xlabel("x/h")
    a.legend()
    fig.tight_layout()
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main()
