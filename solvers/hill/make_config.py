#!/usr/bin/env python3
"""Write the two configs of the periodic hill into ../cases.

The hill of Mellen et al. (2000) has the height H = 1, a period of 9 H, a channel height of 3.036 H and a
span of 4.5 H. The crest is moved to the middle of the box (x = 4.5), so the hill is one polygon that stands
on the floor. The flow coordinate of the literature is (x - 4.5) mod 9.
Usage: python3 make_config.py
"""
import os

HMM = 28.0      # hill height in mm, the unit of the polynomials
PIECES = [(0, 9, 28.0, 0.0, 6.775070969851e-03, -2.124527775800e-03),
          (9, 14, 25.07355893131, 0.9754803562315, -1.016116352781e-01, 1.889794677828e-03),
          (14, 20, 25.79601052357, 0.8206693007457, -9.055370274339e-02, 1.626510569859e-03),
          (20, 30, 40.46435022819, -1.379581654948, 1.945884504128e-02, -2.070318932190e-04),
          (30, 40, 17.92461334664, 0.8743920332081, -5.567361123058e-02, 6.277731764683e-04),
          (40, 54, 56.39011190988, -2.010520359035, 1.644919857549e-02, 2.674976141766e-05)]
FOOT = 54.0 / HMM       # half width of the hill, in H


def height(x):
    """Height of the hill at the distance x from the crest, both in H."""
    m = abs(x) * HMM
    for lo, hi, a, b, c, d in PIECES:
        if lo <= m < hi:
            return max(0.0, min(HMM, a + b * m + c * m * m + d * m ** 3)) / HMM
    return 0.0


def outline(step, ymin=0.004):
    """Corners of the polygon: the foot, the profile at the spacing step, the other foot."""
    n = int(round(FOOT / step))
    xs = [FOOT * i / n for i in range(n + 1)]
    half = [(x, height(x)) for x in xs if height(x) > ymin]
    left = [(4.5 - x, y) for x, y in reversed(half) if x > 0]
    right = [(4.5 + x, y) for x, y in half]
    return [(4.5 - FOOT, 0.0)] + left + right + [(4.5 + FOOT, 0.0)]


def write(name, title, mesh_size, hill_size, first, growth, layers, cells, box=None):
    """box: (xmin, xmax, ymin, ymax, size) of one size box, or None."""
    points = ", ".join(f"[{x:.6f}, {y:.6f}]" for x, y in outline(hill_size))
    boxes = "" if box is None else (f"size_boxes:\n  - {{min: [{box[0]}, {box[2]}], max: [{box[1]}, {box[3]}], "
                                    f"size: {box[4]}}}\n")
    text = f"""# {title}
# Periodic hill of height 1, crest at x = 4.5. Made by solvers/hill/make_config.py.
mesh_type: triangle
box_length: [9.0, 3.036]
periodic: [true, false]
mesh_options:
  mesh_size: {mesh_size}
  mesh_size_obstacle: {hill_size}
{boxes}obstacles:
  - shape: polygon
    points: [{points}]
boundary_layers:
  - walls: [1, 3, 10]
    first_height: {first}
    growth: {growth}
    layers: {layers}
extrude:
  length: 4.5
  cells: {cells}
"""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cases", name + ".yaml")
    with open(path, "w") as f:
        f.write(text)
    print(name, "written")


if __name__ == "__main__":
    write("hill5600", "Periodic hill at Re = 5600, production mesh.", 0.07, 0.05, 0.003, 1.2, 13, 128)
    # The shear layer behind the hill top, where the first run missed its limits: x/h from 0 to 2.
    write("hill5600_box", "Periodic hill at Re = 5600, production mesh with a size box behind the hill top.",
          0.07, 0.05, 0.003, 1.2, 13, 128, box=(4.5, 6.5, 0.55, 1.25, 0.035))
    write("hill5600_small", "Periodic hill, small mesh for tests and the CPU against GPU check.", 0.25, 0.15, 0.012, 1.4, 6, 12)
