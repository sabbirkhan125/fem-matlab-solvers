# fem-matlab-solvers

Small, readable MATLAB finite element solvers built for **MMAE 532 (Finite Element Methods II), Illinois Tech, Fall 2025**, with worked examples checked against exact solutions and ANSYS.

The goal is clarity: every step of the direct stiffness method (element stiffness, assembly, boundary conditions, solution, reactions and member forces) is visible in a few dozen lines.

## Contents

```
src/bar1d.m                       1-D axial bar elements
src/truss2d.m                     2-D truss elements, with a mechanism (singularity) check
examples/composite_bar.m          statically indeterminate aluminum-steel bar
examples/pratt_truss.m            timber Pratt truss bridge
original/pratt_truss_course_script.m   the original script submitted with the course report
run_all_examples.m                runs both examples and asserts the reference values
```

## Method

**Bar element** (axial only):

$$\mathbf{k}_e = \frac{EA}{L}\begin{bmatrix}1 & -1\\ -1 & 1\end{bmatrix}$$

**Plane truss element** (bar rotated by angle $\theta$, $c=\cos\theta$, $s=\sin\theta$):

$$\mathbf{k}_e = \frac{EA}{L}\,\mathbf{t}^{\mathsf T}\mathbf{t}, \qquad \mathbf{t} = \begin{bmatrix}-c & -s & c & s\end{bmatrix}$$

**Assembly and solution.** Element matrices are added into the global stiffness matrix, the restrained DOFs are removed, and the reduced system is solved:

$$\mathbf{K}_{ff}\,\mathbf{u}_f = \mathbf{F}_f, \qquad \mathbf{R} = \mathbf{K}\mathbf{u} - \mathbf{F}, \qquad N_e = \frac{EA}{L}\,\mathbf{t}\,\mathbf{u}_e$$

`truss2d` checks the rank of $\mathbf{K}_{ff}$ before solving. A rank-deficient matrix means the structure is a mechanism or under-supported, and the solver stops with a clear error instead of returning meaningless numbers.

## Examples and validation

### Composite bar (statically indeterminate)

Aluminum AC (dia 1-1/8 in, E = 10.4 Msi) joined to steel CD (dia 1-5/8 in, E = 29 Msi), fixed at both ends, with 18 kip at B and 14 kip at C. Solved by the exact compatibility method and by bar elements:

| Quantity | Exact (compatibility) | FE (`bar1d`) | ANSYS |
|---|---|---|---|
| Reaction at A | 11.918 kip | 11.918 kip | |
| Reaction at D | 20.082 kip | 20.082 kip | |
| Displacement at C | | 0.003339 in | 0.003344 in |

The steel side is about 6 times stiffer than the aluminum side, so support D carries most of the load.

### Timber Pratt truss

Five 0.5 m bays, 0.5 m deep, 4 × 4 mm timber members (E = 13.1 GPa), 1.5 kN at each interior bottom node:

| Quantity | Result |
|---|---|
| Support reactions | 3.000 kN each (symmetric) |
| Maximum deflection | 86.0 mm (node 3) |
| Member forces | −4.50 kN to +4.50 kN |
| Peak axial stress | 281 MPa |

A peak stress of 281 MPa is far above what timber can carry, so the 4 × 4 mm members are badly undersized. This was the key design conclusion of the project.

## How to run

In MATLAB, from the repository folder:

```matlab
run_all_examples          % runs both cases and checks the reference values
run examples/composite_bar.m
run examples/pratt_truss.m
```

No toolboxes are required.

## Author

Sabbir Hossain Khan, M.S. Mechanical and Aerospace Engineering, Illinois Institute of Technology.
Portfolio: https://sabbirkhan125.github.io
