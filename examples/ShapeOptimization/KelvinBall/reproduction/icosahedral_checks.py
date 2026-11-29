"""Validate and render the I60 KelvinBall pilot using native mesh and score files."""
import argparse
import csv
import json
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull, cKDTree

PHI = (1 + np.sqrt(5)) / 2
A = np.array([0., 1., PHI])
B = A * [1, -1, 1]
C = np.array([PHI, 0., 1.])


def unit(x):
    return x / np.linalg.norm(x)


def rotations():
    """Map an ordered face onto all identically oriented icosahedron faces."""
    base = np.array([[0, i, j * PHI] for i in (1, -1) for j in (1, -1)])
    vertices = np.vstack([np.roll(base, i, axis=1) for i in range(3)])
    inverse = np.linalg.inv(np.stack([A, B, C], axis=1))
    matrices = []
    for face in ConvexHull(vertices).simplices:
        for perm in permutations(face):
            m = vertices[list(perm)].T @ inverse
            if np.linalg.det(m) > 0:
                matrices.append(m)
    matrices = np.array(matrices)
    if len(matrices) != 60 or not np.allclose(matrices @ matrices.transpose(0, 2, 1), np.eye(3)):
        raise ValueError("Invalid icosahedral rotations")
    return matrices


def scores(directory):
    with (directory / "kelvin-ball.csv").open() as stream:
        return list(csv.DictReader(stream))


def medit(path):
    # Load only physical vertices and labelled boundary triangles.
    with path.open() as stream:
        for line in stream:
            if line.strip() == "Vertices":
                vertices = np.array([list(map(float, next(stream).split()[:3]))
                                     for _ in range(int(next(stream)))])
            if line.strip() == "Triangles":
                faces = np.array([list(map(int, next(stream).split()))
                                  for _ in range(int(next(stream)))])
    return vertices, faces[:, :3] - 1, faces[:, 3]


def read_surface(directory, step):
    import h5py
    path = directory / f"KelvinBall.Interface.mesh.{step:06d}.h5"
    with h5py.File(path) as f:
        xyz = f["Mesh/Geometry/Vertices"][:]
        tri = f["Mesh/XDMF/Topology"][:].reshape(-1, 4)
    if not np.all(tri[:, 0] == 4):
        raise ValueError("Expected triangular interface")
    return xyz[tri[:, 1:]]


def radius(tri, direction):
    """Positive ray-triangle intersection on a single chamber."""
    v0 = tri[:, 0]
    e1 = tri[:, 1] - v0
    e2 = tri[:, 2] - v0
    p = np.cross(direction, e2)
    det = (p * e1).sum(axis=1)
    good = abs(det) > 1e-15
    s = -v0[good]
    q = np.cross(s, e1[good])
    u = (s * p[good]).sum(axis=1) / det[good]
    v = (q @ direction) / det[good]
    t = (q * e2[good]).sum(axis=1) / det[good]
    hits = t[(u >= -1e-7) & (v >= -1e-7) & (u+v <= 1+1e-7) & (t > 0)]
    if not len(hits):
        raise ValueError("Ray missed the measured interface")
    return float(max(hits))


def rays():
    f = unit(A+B+C)
    direction = unit(f + .78153229 * unit(A) + 1.11330964 * np.array([0., 0., 1.]))
    return direction, direction * [1, -1, 1]


def initial_geometry(directory):
    xyz, tri, labels = medit(directory / "KelvinBallInitial.mesh")
    wall = xyz[np.unique(tri[labels == 7])]
    surf = xyz[tri[labels == 13]]
    if not len(wall) or not len(surf):
        raise ValueError("Missing physical boundary")
    return surf, float(np.max(abs(np.linalg.norm(wall, axis=1)-10)))


def check_sphere(directory):
    history = scores(directory)
    if len(history) != 1 or int(history[0]["iteration"]) != 0:
        raise ValueError("Expected one complete concentric-sphere state")
    k, q, rho, vol = (float(history[0][s]) for s in ("k", "q", "rho", "volume"))
    lam = .1
    # No-slip translating/rotating inner sphere in a spherical cavity.
    k_exact = 6*np.pi*(1-lam**5)/(1-2.25*lam+2.5*lam**3-2.25*lam**5+lam**6)
    q_exact = 8*np.pi/(1-lam**3)
    surf, wall = initial_geometry(directory)
    err = np.max(abs(np.linalg.norm(surf, axis=2)-1))
    result = dict(k=k, q=q, rho=rho, k_reference=k_exact, q_reference=q_exact,
                  volume_relative_error=abs(60*vol/(4*np.pi/3)-1),
                  inner_radius_max_error=err, outer_radius_max_error=wall)
    result["passed"] = bool(abs(k/k_exact-1)<.05 and abs(q/q_exact-1)<.05 and
                            0<=rho<1e-4 and result["volume_relative_error"]<.02 and
                            err<.01 and wall<5e-5)
    return result


def check_seed(directory):
    surf, wall = initial_geometry(directory)
    group = rotations()
    # Test closure on face centers of the actual assembled surface using the
    # two native cut generators, independently of the ordered-face enumeration.
    sewn_centers = np.concatenate([surf.mean(axis=1) @ m.T for m in group])
    tree = cKDTree(sewn_centers)
    turn = np.array([[1-PHI, -PHI, 1], [PHI, -1, 1-PHI], [1, PHI-1, PHI]]) / 2
    flip = np.diag([-1, -1, 1])
    error = max(float(tree.query(sewn_centers @ m.T)[0].max()) for m in (turn, flip))
    radii = [radius(surf, d) for d in rays()]
    # For any of the 15 mirrors, S*u is a proper group rotation of the second
    # ray, since all S times the y-reflection are proper icosahedral rotations.
    u, mirror = rays()
    orbit = group @ mirror
    twofold = group[np.isclose(group.trace(axis1=1, axis2=2), -1)]
    distances = [np.min(np.linalg.norm(orbit + m@u, axis=1)) for m in twofold]
    delta = abs(radii[0]-radii[1])
    return dict(rotations=len(group), mirrors=len(twofold), measured_radii=radii,
                mirror_radius_difference=delta, outer_radius_max_error=wall,
                native_generator_surface_error=error, mirror_orbit_error=max(distances),
                passed=bool(error<1e-10 and len(twofold)==15 and max(distances)<1e-12 and
                            .02<delta<.06 and wall<5e-5))


def compare(directory):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    h = scores(directory)
    if [int(row["iteration"]) for row in h] != list(range(6)):
        raise ValueError("Expected six consecutively scored states")
    group = rotations()
    tr = [read_surface(directory,s) for s in (0,5)]
    tr = [np.concatenate([t @ m.T for m in group]) for t in tr]
    field = [np.linalg.norm(t.mean(axis=1),axis=1)-1 for t in tr]
    bound = max(np.max(abs(x)) for x in field)
    norm = Normalize(-bound,bound)
    cmap = plt.get_cmap("coolwarm")
    fig, axes = plt.subplots(1,2,figsize=(10,5),layout="constrained")
    eye = unit(np.array([1.,.6,.82]))
    horizontal = unit(np.cross([0,0,1], eye))
    vertical = np.cross(eye,horizontal)
    for step, t, c, ax in zip((0,5),tr,field,axes):
        order = np.argsort(t.mean(axis=1)@eye)
        xy = np.stack([t@horizontal,t@vertical],axis=-1)
        rgb = cmap(norm(c))
        ax.add_collection(PolyCollection(xy[order], facecolors=rgb[order], edgecolors='face', linewidths=.15))
        ax.set(xlim=(-1.2,1.2),ylim=(-1.2,1.2),aspect='equal',title=f'Step {step}   |   FEM ρ = {float(h[step]["rho"]):.6g}')
        ax.axis("off")
    fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),ax=list(axes),shrink=.67,label="Surface radius minus 1")
    fig.savefig("step-0-vs-5.png",dpi=180)
    return dict(passed=True, scored_steps=list(range(6)), rho=[float(row["rho"]) for row in h],
                radii=[[float(np.linalg.norm(t,axis=2).min()),float(np.linalg.norm(t,axis=2).max())] for t in tr])


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=["sphere","seed","compare"])
    parser.add_argument("directory",type=Path)
    args=parser.parse_args()
    result={"sphere":check_sphere,"seed":check_seed,"compare":compare}[args.stage](args.directory)
    print(json.dumps(result,indent=2,allow_nan=False))
    raise SystemExit(0 if result["passed"] else 1)
