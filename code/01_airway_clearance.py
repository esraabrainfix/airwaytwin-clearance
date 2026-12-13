#!/usr/bin/env python3
"""
airway_clearance.py - instrument-to-wall clearance along a planned airway route.

Pipeline (all plain Euclidean geometry, no GPU, runs in about a second):
  1. read a surface mesh of the airway lumen (binary or ascii STL);
  2. find the mesh's long axis by principal component analysis and cut the
     lumen into thin cross-sections perpendicular to it;
  3. fit a circle to each cross-section by least squares (Kasa fit) and take
     the circle centres as a crude centreline - a real airway lumen is
     D-shaped, not circular, so the fitted radius is a summary of the section,
     not the true inradius;
  4. drop sections whose fitted radius is outside 0.6-1.5x the median (the
     tapered mesh ends and partial rings give a small circle whose centre is
     not on the lumen axis), smooth the rest with a cubic spline, resample at
     a fixed spacing, and trim --trim mm off each end so the capsule does not
     hang out of the open ends of the mesh;
  5. sweep a capsule of constant radius along the route. For every sample,
     compute the exact distance from the route point to the nearest mesh
     triangle (closest point on triangle, Ericson 2005, 5.1.5), report that
     as the wall distance, and report clearance = wall distance - capsule
     radius. Clearance < 0 means the capsule surface is inside the wall.

What it does NOT do: no tissue deformation, no force, no friction, no contact
mechanics, no robot kinematics or control, no path optimisation, no patient
data, no clinical validation. It measures static geometry against one surface
mesh. See README.md.

Usage:
  python3 01_airway_clearance.py --mesh airway.stl --radius 3.0
"""

import argparse
import csv
import sys

import numpy as np
from scipy.interpolate import splprep, splev
from scipy.spatial import cKDTree


# --------------------------------------------------------------------- input
def read_binary_stl(path):
    """Return an (n_tri, 3, 3) float64 array of triangle vertices."""
    with open(path, "rb") as f:
        raw = f.read()
    if len(raw) < 84:
        raise ValueError("file too short to be an STL")
    n = int(np.frombuffer(raw[80:84], dtype="<u4")[0])
    if len(raw) == 84 + 50 * n:  # binary STL
        dt = np.dtype([("n", "<3f4"), ("v", "<9f4"), ("a", "<u2")])
        return np.frombuffer(raw[84:], dtype=dt, count=n)["v"].reshape(-1, 3, 3).astype(np.float64)
    if raw.lstrip()[:5].lower() == b"solid":  # ascii STL
        pts = [ln.split()[1:4] for ln in raw.decode("ascii", "ignore").splitlines()
               if ln.strip().startswith("vertex")]
        return np.array(pts, dtype=np.float64).reshape(-1, 3, 3)
    raise ValueError("unrecognised STL: size does not match the declared triangle count")


def weld(tri):
    """Merge duplicated vertices (STL stores every triangle independently)."""
    pts = tri.reshape(-1, 3)
    uniq, inv = np.unique(np.round(pts, 6), axis=0, return_inverse=True)
    return uniq, inv.reshape(-1, 3)


# ------------------------------------------------------- point-to-triangle
def closest_on_triangles(p, a, b, c):
    """Exact distance from one point p to each triangle (a, b, c), and the
    closest point on each. Vectorised barycentric region test."""
    ab, ac, ap = b - a, c - a, p - a
    d1 = np.einsum("ij,ij->i", ab, ap)
    d2 = np.einsum("ij,ij->i", ac, ap)
    bp = p - b
    d3 = np.einsum("ij,ij->i", ab, bp)
    d4 = np.einsum("ij,ij->i", ac, bp)
    cp = p - c
    d5 = np.einsum("ij,ij->i", ab, cp)
    d6 = np.einsum("ij,ij->i", ac, cp)

    va = d3 * d6 - d5 * d4
    vb = d5 * d2 - d1 * d6
    vc = d1 * d4 - d3 * d2
    denom = va + vb + vc
    denom = np.where(np.abs(denom) < 1e-20, 1e-20, denom)
    q = a + ab * (vb / denom)[:, None] + ac * (vc / denom)[:, None]

    m = (d1 <= 0) & (d2 <= 0); q[m] = a[m]                       # vertex A
    m = (d3 >= 0) & (d4 <= d3); q[m] = b[m]                      # vertex B
    m = (d6 >= 0) & (d5 <= d6); q[m] = c[m]                      # vertex C
    m = (vc <= 0) & (d1 >= 0) & (d3 <= 0)                        # edge AB
    t = d1 / np.where(np.abs(d1 - d3) < 1e-20, 1e-20, d1 - d3)
    q[m] = (a + ab * t[:, None])[m]
    m = (vb <= 0) & (d2 >= 0) & (d6 <= 0)                        # edge AC
    t = d2 / np.where(np.abs(d2 - d6) < 1e-20, 1e-20, d2 - d6)
    q[m] = (a + ac * t[:, None])[m]
    m = (va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0)          # edge BC
    den = (d4 - d3) + (d5 - d6)
    t = (d4 - d3) / np.where(np.abs(den) < 1e-20, 1e-20, den)
    q[m] = (b + (c - b) * t[:, None])[m]

    return np.linalg.norm(p - q, axis=1), q


class Mesh:
    """Nearest-surface queries against a triangle soup."""

    def __init__(self, tri, k=16):
        self.tri = tri
        self.k = k
        # sample points spread over the surface so a KD-tree can shortlist
        # candidate triangles; the exact distance is then solved per triangle
        cen = tri.mean(axis=1)
        mids = np.concatenate([(tri[:, 0] + tri[:, 1]) / 2,
                               (tri[:, 1] + tri[:, 2]) / 2,
                               (tri[:, 2] + tri[:, 0]) / 2])
        self.samples = np.vstack([tri.reshape(-1, 3), cen, mids])
        self.tree = cKDTree(self.samples)

    def distance(self, p):
        """Distance from p to the nearest triangle, and the closest point."""
        _, idx = self.tree.query(p, k=self.k)
        cand = np.unique(idx % len(self.tri))
        dist, pts = closest_on_triangles(p, self.tri[cand, 0], self.tri[cand, 1],
                                         self.tri[cand, 2])
        j = int(np.argmin(dist))
        return float(dist[j]), pts[j]


# ------------------------------------------------------------------ geometry
def long_axis(verts):
    """Unit vector along the mesh's longest direction (principal component)."""
    c = verts.mean(axis=0)
    _, vec = np.linalg.eigh(np.cov((verts - c).T))
    axis = vec[:, -1]
    if np.dot(axis, verts.max(0) - verts.min(0)) < 0:
        axis = -axis
    return c, axis


def circle_fit(x, y):
    """Least-squares circle through 2-D points (Kasa algebraic fit)."""
    A = np.column_stack([x, y, np.ones(len(x))])
    sol, *_ = np.linalg.lstsq(A, x ** 2 + y ** 2, rcond=None)
    cx, cy = sol[0] / 2.0, sol[1] / 2.0
    return cx, cy, float(np.sqrt(max(sol[2] + cx ** 2 + cy ** 2, 0.0)))


def centreline(verts, axis, slab_mm=1.0, spacing_mm=2.0, smooth_mm=0.8,
               trim_mm=3.0):
    """Cross-section circle centres -> smooth resampled route."""
    c0 = verts.mean(axis=0)
    e1 = np.cross(axis, [0.0, 0.0, 1.0])
    if np.linalg.norm(e1) < 1e-6:
        e1 = np.cross(axis, [0.0, 1.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)

    d = verts - c0
    along = d @ axis
    step = slab_mm / 1000.0
    edges = np.arange(along.min(), along.max() + step, step)

    centres, radii, used = [], [], 0
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (along >= a) & (along < b)
        if sel.sum() < 20:          # too few surface points to trust a fit
            continue
        p = d[sel]
        cx, cy, r = circle_fit(p @ e1, p @ e2)
        if not np.isfinite(r) or not (0.003 < r < 0.040):
            continue                 # implausible section, skip
        centres.append(c0 + 0.5 * (a + b) * axis + cx * e1 + cy * e2)
        radii.append(r)
        used += 1

    centres = np.array(centres)
    radii = np.array(radii)
    if used < 4:
        raise RuntimeError("could not fit enough cross-sections to build a route")

    # drop sections whose fitted radius is implausible: the tapered ends of the
    # mesh and any partial ring give a small circle whose centre is not on the
    # lumen axis, and a route built through those points hugs the wall
    med = np.median(radii)
    ok = (radii > 0.6 * med) & (radii < 1.5 * med)
    if ok.sum() < 4:
        raise RuntimeError("too few plausible cross-sections to build a route")
    centres, radii = centres[ok], radii[ok]

    tck, _ = splprep(centres.T, s=len(centres) * (smooth_mm / 1000.0) ** 2, k=3)
    dense = np.array(splev(np.linspace(0, 1, 2000), tck)).T
    seg = np.linalg.norm(np.diff(dense, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    keep = (s >= trim_mm / 1000.0) & (s <= s[-1] - trim_mm / 1000.0)
    dense, s = dense[keep], s[keep]
    si = np.linspace(s[0], s[-1], max(int((s[-1] - s[0]) / (spacing_mm / 1000.0)), 2))
    path = np.column_stack([np.interp(si, s, dense[:, i]) for i in range(3)])
    return path, si - si[0], radii, used


# ---------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Report instrument-to-wall clearance along a route through an airway mesh.")
    ap.add_argument("--mesh", required=True, help="STL of the airway lumen")
    ap.add_argument("--radius", type=float, default=3.0, help="capsule radius, mm (default 3.0)")
    ap.add_argument("--spacing", type=float, default=2.0, help="route sample spacing, mm (default 2.0)")
    ap.add_argument("--trim", type=float, default=6.0, help="trim each route end by this many mm (default 6.0)")
    ap.add_argument("--out", default="airway_clearance", help="output prefix")
    args = ap.parse_args(argv)

    tri = read_binary_stl(args.mesh)
    verts, _ = weld(tri)
    mesh = Mesh(tri)
    c0, axis = long_axis(verts)
    path, s, radii, used = centreline(verts, axis, spacing_mm=args.spacing, trim_mm=args.trim)

    rows = []
    for i, p in enumerate(path):
        dw, q = mesh.distance(p)
        rows.append(dict(i=i, s=s[i] * 1000.0, p=p * 1000.0, q=q * 1000.0,
                         d=dw * 1000.0, cl=dw * 1000.0 - args.radius))

    dmin = min(r["d"] for r in rows)
    worst = min(rows, key=lambda r: r["cl"])
    ncontact = sum(1 for r in rows if r["cl"] < 0)

    print(f"mesh            {args.mesh}")
    print(f"triangles       {len(tri)}")
    print(f"cross-sections  {len(radii)} kept of {used} fitted, circle radius "
          f"min {radii.min()*1000:.2f} / median {np.median(radii)*1000:.2f} / max {radii.max()*1000:.2f} mm")
    print(f"route           {len(path)} samples, {s[-1]*1000:.1f} mm long, {args.spacing} mm spacing, "
          f"{args.trim} mm trimmed at each end")
    print(f"capsule radius  {args.radius} mm")
    print(f"wall distance   min {dmin:.2f} / mean {np.mean([r['d'] for r in rows]):.2f} / "
          f"max {max(r['d'] for r in rows):.2f} mm")
    print(f"contact         {ncontact} of {len(rows)} samples (clearance < 0)")
    print(f"closest approach {worst['cl']:.2f} mm clearance at s = {worst['s']:.1f} mm")
    print()
    print(f"{'i':>3} {'s_mm':>7} {'x_mm':>7} {'y_mm':>7} {'z_mm':>7} {'d_wall':>7} {'clr':>7}  flag")
    for r in rows:
        p = r["p"]
        print(f"{r['i']:3d} {r['s']:7.2f} {p[0]:7.2f} {p[1]:7.2f} {p[2]:7.2f} "
              f"{r['d']:7.2f} {r['cl']:7.2f}  {'CONTACT' if r['cl'] < 0 else ''}")

    with open(args.out + ".csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["i", "s_mm", "x_mm", "y_mm", "z_mm", "wall_distance_mm",
                    "clearance_mm", "contact", "closest_wall_x_mm",
                    "closest_wall_y_mm", "closest_wall_z_mm"])
        for r in rows:
            p, q = r["p"], r["q"]
            w.writerow([r["i"], f"{r['s']:.2f}", f"{p[0]:.2f}", f"{p[1]:.2f}", f"{p[2]:.2f}",
                        f"{r['d']:.3f}", f"{r['cl']:.3f}", "1" if r["cl"] < 0 else "0",
                        f"{q[0]:.2f}", f"{q[1]:.2f}", f"{q[2]:.2f}"])

    plot(tri, verts, axis, path, rows, worst, args)
    print(f"\nwrote {args.out}.csv and {args.out}.png")
    return 0


def plot(tri, verts, axis, path, rows, worst, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(14, 7.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.05)
    ax = fig.add_subplot(gs[0, 0], projection="3d", proj_type="ortho")

    # draw the lumen as its cross-section rings: a legible wireframe tube that
    # does not hide the route inside it
    c0 = verts.mean(axis=0)
    e1 = np.cross(axis, [0.0, 0.0, 1.0])
    if np.linalg.norm(e1) < 1e-6:
        e1 = np.cross(axis, [0.0, 1.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    along = (verts - c0) @ axis
    edges = np.linspace(along.min(), along.max(), 61)
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (along >= a) & (along < b)
        if sel.sum() < 20:
            continue
        p = verts[sel] - c0
        u, v, w = p @ e1 * 1000.0, p @ e2 * 1000.0, p @ axis * 1000.0
        o = np.argsort(np.arctan2(v, u))
        ax.plot(u[o], v[o], w[o], color=(0.45, 0.52, 0.62), lw=0.8, alpha=0.55)

    P = path * 1000.0
    pc = (path - c0) @ np.column_stack([e1, e2, axis]) * 1000.0
    ax.plot(pc[:, 0], pc[:, 1], pc[:, 2], color="tab:blue", lw=2.4, label="planned route")
    ax.scatter(pc[::4, 0], pc[::4, 1], pc[::4, 2], s=9, color="tab:blue", depthshade=False)

    wp, wq = worst["p"], worst["q"]
    wpc = (wp - c0 * 1000.0) @ np.column_stack([e1, e2, axis])
    wqc = (wq - c0 * 1000.0) @ np.column_stack([e1, e2, axis])
    ax.plot([wpc[0], wqc[0]], [wpc[1], wqc[1]], [wpc[2], wqc[2]], color="tab:red", lw=2.0,
            label=f"closest approach: {worst['cl']:.2f} mm clearance")
    ax.scatter(*wpc, s=70, color="tab:red", depthshade=False, zorder=10)
    ax.scatter(*wqc, s=55, color="black", marker="x", depthshade=False, zorder=10)
    th = np.linspace(0, 2 * np.pi, 120)
    ax.plot(wpc[0] + args.radius * np.cos(th), wpc[1] + args.radius * np.sin(th),
            np.full_like(th, wpc[2]), color="tab:red", lw=1.4, ls="--",
            label=f"capsule cross-section, r = {args.radius} mm")

    allp = (verts - c0) @ np.column_stack([e1, e2, axis]) * 1000.0
    lo, hi = allp.min(0), allp.max(0)
    pad = 0.08 * (hi - lo)
    ax.set_xlim(lo[0] - pad[0], hi[0] + pad[0])
    ax.set_ylim(lo[1] - pad[1], hi[1] + pad[1])
    ax.set_zlim(lo[2] - pad[2], hi[2] + pad[2])
    # the airway is about 140 mm long and 20 mm wide; at true proportions it
    # is a sliver, so the along-axis direction is compressed for display only
    ax.set_box_aspect((1.0, 1.0, 1.9))
    ax.set_xlabel("section x (mm)", fontsize=8, labelpad=-2)
    ax.set_zlabel("along the airway (mm), compressed", fontsize=7.5, labelpad=-4)
    ax.set_title("lumen, route and closest approach\n(along-axis direction compressed for display)", fontsize=9)
    ax.legend(loc="upper left", fontsize=7.2, framealpha=0.92, borderpad=0.4)
    ax.view_init(elev=10, azim=-84)
    from matplotlib.ticker import MaxNLocator
    for setter in (ax.xaxis, ax.yaxis, ax.zaxis):
        setter.set_major_locator(MaxNLocator(4))
    ax.tick_params(labelsize=7)

    ax2 = fig.add_subplot(gs[0, 1])
    s = [r["s"] for r in rows]
    dw = [r["d"] for r in rows]
    cl = [r["cl"] for r in rows]
    ax2.plot(s, dw, color="tab:blue", label="distance to wall")
    ax2.axhline(args.radius, color="tab:orange", ls="--", lw=1.2,
                label=f"capsule radius {args.radius} mm")
    ax2.fill_between(s, cl, 0, where=[c < 0 for c in cl], color="tab:red", alpha=0.35,
                     label="contact")
    ax2.axhline(0, color="black", lw=0.8)
    ax2.scatter([worst["s"]], [worst["d"]], color="tab:red", zorder=5)
    ax2.annotate(f"closest {worst['cl']:.2f} mm", (worst["s"], worst["d"]),
                 textcoords="offset points", xytext=(8, 8), fontsize=8, color="tab:red")
    ax2.set_xlabel("distance along route (mm)")
    ax2.set_ylabel("mm")
    ax2.set_title("clearance profile", fontsize=10)
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=8)
    fig.subplots_adjust(left=0.01, right=0.985, top=0.90, bottom=0.10)
    fig.savefig(args.out + ".png", dpi=130)


if __name__ == "__main__":
    sys.exit(main())
