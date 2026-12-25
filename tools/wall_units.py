#!/usr/bin/env python3
"""Convert wall units into lengths for the config of a channel flow.

Usage:
  python3 tools/wall_units.py --re-tau 182 --delta 1 --dx 14 --dy1 0.8 --dz 7 [--lx 6.2832 --lz 3.1416]
  python3 tools/wall_units.py --re-bulk 5600 ...

--re-tau is u_tau * delta / nu, with delta the half height of the channel. With --re-bulk
(bulk velocity * 2 delta / nu) the script estimates u_tau from Dean's correlation
Cf = 0.073 Re_bulk^(-1/4). This is an estimate, good to a few percent. The writer takes lengths only.
"""
import argparse, math

ap = argparse.ArgumentParser()
g = ap.add_mutually_exclusive_group(required=True)
g.add_argument("--re-tau", type=float)
g.add_argument("--re-bulk", type=float)
ap.add_argument("--delta", type=float, default=1.0)
ap.add_argument("--dx", type=float, help="streamwise spacing in wall units")
ap.add_argument("--dy1", type=float, help="height of the first cell in wall units")
ap.add_argument("--dz", type=float, help="spanwise spacing in wall units")
ap.add_argument("--lx", type=float, help="length of the box along x")
ap.add_argument("--lz", type=float, help="length of the box along z")
a = ap.parse_args()

if a.re_tau is not None:
    re_tau = a.re_tau
else:
    cf = 0.073 * a.re_bulk ** -0.25
    re_tau = 0.5 * a.re_bulk * math.sqrt(0.5 * cf)
unit = a.delta / re_tau                      # the length of one wall unit
print(f"Re_tau = {re_tau:.1f}, one wall unit = {unit:.6g}")
for name, value, length in (("dx", a.dx, a.lx), ("dy1", a.dy1, None), ("dz", a.dz, a.lz)):
    if value is None:
        continue
    text = f"{name}+ = {value:g}  ->  {name} = {value * unit:.6g}"
    if length is not None:
        text += f", {math.ceil(length / (value * unit) - 1e-9)} cells over {length:g}"
    print(text)
