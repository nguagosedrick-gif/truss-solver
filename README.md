# 2D Truss Solver

Calculates member forces and support reactions of a pin-jointed plane truss
using the direct stiffness method, then draws the result.

![Solved example truss](truss.png)

## Run

    pip install -r requirements.txt
    python truss.py example.json

## Input format

- `joints`: name and `[x, y]` position (use single-letter names)
- `members`: pairs of joint names
- `supports`: `pin`, `roller_x` (rolls along x) or `roller_y` (rolls along y)
- `loads`: `[Fx, Fy]` at a joint, +x right and +y up
- `EA` (optional): axial stiffness, the same for all members

Forces come out in the same unit as the loads.

## Hand check

Triangle with a 4 m span, 2 m height and 10 kN downward load at the apex.
By symmetry, each reaction is 5 kN. At joint A, `F_AC sin45 = -5`, so
`F_AC = -7.07 kN` (compression) and `F_AB = 5 kN` (tension).

## Assumptions

Pin joints, loads at joints only, linear elasticity, small displacements.
No buckling or self-weight.
