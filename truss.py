"""2D pin-jointed truss solver using the direct stiffness method."""
import argparse
import json

import matplotlib.pyplot as plt
import numpy as np

SUPPORTS = {"pin": (0, 1), "roller_x": (1,), "roller_y": (0,)}


def solve(model):
    """Return member forces (tension positive) and support reactions."""
    names = list(model["joints"])
    index = {n: i for i, n in enumerate(names)}
    xy = np.array([model["joints"][n] for n in names], dtype=float)
    ndof = 2 * len(names)
    K = np.zeros((ndof, ndof))
    F = np.zeros(ndof)
    members = []

    for a, b in model["members"]:
        d = xy[index[b]] - xy[index[a]]
        length = np.linalg.norm(d)
        if length == 0:
            raise ValueError(f"Member {a}{b} has zero length")
        c, s = d / length
        t = np.array([-c, -s, c, s])
        k = model.get("EA", 1.0) / length
        dofs = [2 * index[a], 2 * index[a] + 1, 2 * index[b], 2 * index[b] + 1]
        K[np.ix_(dofs, dofs)] += k * np.outer(t, t)
        members.append((a + b, k, t, dofs))

    for joint, (fx, fy) in model["loads"].items():
        F[2 * index[joint]] += fx
        F[2 * index[joint] + 1] += fy

    fixed = [2 * index[j] + axis
             for j, kind in model["supports"].items()
             for axis in SUPPORTS[kind]]
    free = [i for i in range(ndof) if i not in fixed]

    Kff = K[np.ix_(free, free)]
    if np.linalg.matrix_rank(Kff) < len(free):
        raise ValueError("Unstable truss: check supports and members")

    u = np.zeros(ndof)
    u[free] = np.linalg.solve(Kff, F[free])
    R = K @ u - F

    forces = {name: float(k * t @ u[dofs]) for name, k, t, dofs in members}
    reactions = {f"{names[i // 2]}_{'xy'[i % 2]}": float(R[i]) for i in fixed}
    return forces, reactions


def plot(model, forces, path):
    joints = model["joints"]
    fig, ax = plt.subplots(figsize=(8, 5))
    for a, b in model["members"]:
        f = forces[a + b]
        color = "gray" if abs(f) < 1e-9 else ("tab:blue" if f > 0 else "tab:red")
        x, y = zip(joints[a], joints[b])
        ax.plot(x, y, color=color, linewidth=3)
        ax.text(sum(x) / 2, sum(y) / 2, f"{f:.2f}", ha="center",
                bbox=dict(facecolor="white", edgecolor="none"))
    for name, (x, y) in joints.items():
        ax.plot(x, y, "ko")
        ax.annotate(name, (x, y), xytext=(6, 6), textcoords="offset points")
    ax.set_title("Blue: tension | Red: compression | Gray: zero force")
    ax.set_aspect("equal")
    ax.margins(0.15)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Solve a 2D truss.")
    parser.add_argument("model", help="JSON model file")
    parser.add_argument("--plot", default="truss.png", help="output image")
    args = parser.parse_args()

    with open(args.model) as fh:
        model = json.load(fh)
    forces, reactions = solve(model)

    print("Member forces:")
    for name, f in forces.items():
        state = "zero" if abs(f) < 1e-9 else ("T" if f > 0 else "C")
        print(f"  {name}: {abs(f):10.3f}  {state}")
    print("Reactions (+x right, +y up):")
    for name, r in reactions.items():
        print(f"  {name}: {r if abs(r) > 1e-9 else 0.0:10.3f}")
    plot(model, forces, args.plot)


if __name__ == "__main__":
    main()
