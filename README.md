# elliptic-fn-notes

LaTeX and code for notes on elliptic function systems.

The combined manuscript starts at [latex/main.tex](latex/main.tex).
Build instructions are in [latex/README.md](latex/README.md).

The planned notes explain how a common canonical Hamiltonian relates to the
Euler top, Lagrange top, Duffing oscillator, Jacobi elliptic functions, Dixon
elliptic functions, and lemniscate exponentials and sine/cosine functions.
Each derivation starts from the paper's general hierarchy equation and makes
the specialisation and position in the hierarchy explicit. Each case will have
a marimo notebook with symbolic derivations and checks in
SymPy, numerical checks and plots using mpmath, and a corresponding section in
one LaTeX document. The existing paper and Jupyter notebooks are source material.
Notebooks are reviewed before material is added to LaTeX.

Each example should state the parameter and initial-data restrictions, the
explicit map to the target system, any time reparameterisation, conserved
quantities, and branch/domain assumptions. References should distinguish the
known target equations and solutions from sources establishing the specific
connection to the canonical Hamiltonian.

## Python environment

Tested with Python 3.14.7 on macOS ARM64:

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip check
```

`requirements.txt` pins mpmath to a master-branch commit containing `weierp`,
`weierpprime`, `weierzeta`, and `weiersigma`. It also pins a compatible SymPy
development commit whose dependency declaration allows development mpmath
versions. These commit pins keep installations reproducible; refreshing master
requires updating the mpmath pin and repeating the compatibility checks.
The other direct dependencies are pinned; transitive dependencies are resolved
by pip rather than locked.

Launch a notebook with:

```sh
.venv/bin/python -m marimo edit path/to/notebook.py
```

The first review draft is [the Lagrange top](marimo_notebooks/lagrange_top.py):

```sh
.venv/bin/python -m marimo edit marimo_notebooks/lagrange_top.py
```

It is a self-contained tutorial: the explicit elliptic hierarchy, three-mode
sigma integration, Lagrange sigma factors, matching constants and projection.
Long coefficient formulas are expandable. The symbolic helper retains the
underlying calculations and checks the compact tutorial formulas against
them. The numerical helper uses native mpmath inverse-Weierstrass, sigma and
zeta functions to compare the complete solutions with independent ODE
integrations, with black-and-white lines and markers.
Run the notebook from the repository root so its helper modules can be located.

The [Euler-top tutorial](marimo_notebooks/euler_top.py) develops the invariant
reduction `v_j = -u_j`, its angular-momentum scaling, and the resulting
half-period sigma solution. It checks the mechanical integrals and reproduces
the three-mode notebook's Euler-top example with native mpmath functions.

```sh
.venv/bin/python -m marimo edit marimo_notebooks/euler_top.py
```

The [Duffing-oscillator tutorial](marimo_notebooks/duffing_oscillator.py)
derives the projection from the proportional-mode family, its conserved
initial-data constraint, and the sigma solution. An expandable Jacobi form
provides an independent analytic comparison. The numerical example retains
the same black-and-white plotting style.

```sh
.venv/bin/python -m marimo edit marimo_notebooks/duffing_oscillator.py
```

The [Jacobi tutorial](marimo_notebooks/jacobi_elliptic.py) specialises the
three-mode sigma solution to the half-periods giving `sn`, `cn` and `dn`.
It derives the mode scaling, fixes the initial zero of `sn` through its
derivative, and compares the sigma formulas with native mpmath Jacobi
functions and independent ODE integrations. With initial modes
`(0, i*sqrt(m), i)`, the consistent projection is `sn = -u_1/sqrt(m)`.

```sh
.venv/bin/python -m marimo edit marimo_notebooks/jacobi_elliptic.py
```

The [Dixon tutorial](marimo_notebooks/dixon_elliptic.py) connects the weighted
one-pair Hamiltonian with the equal-mode three-pair system. It derives the
product cubic, third-period condition and compact sigma solutions, and checks
the `alpha = 0.4` example against independent Dixon and canonical integrations.

```sh
.venv/bin/python -m marimo edit marimo_notebooks/dixon_elliptic.py
```

The [lemniscate tutorial](marimo_notebooks/lemniscate.py) develops the
four-mode equal-mode reduction and its weighted one-pair Hamiltonian,
then derives the quarter-period sigma solution for `cl + i*sl` and
`cl - i*sl`. It checks the real lemniscate equations, all eight canonical
equations, and the independent Jacobi `sn(z, -1)` / `cd(z, -1)` formulas.

```sh
.venv/bin/python -m marimo edit marimo_notebooks/lemniscate.py
```

To generate a read-only review copy:

```sh
mkdir -p build
.venv/bin/python -m marimo export html marimo_notebooks/lagrange_top.py -o build/lagrange_top.html
.venv/bin/python -m marimo export html marimo_notebooks/euler_top.py -o build/euler_top.html
.venv/bin/python -m marimo export html marimo_notebooks/duffing_oscillator.py -o build/duffing_oscillator.html
.venv/bin/python -m marimo export html marimo_notebooks/jacobi_elliptic.py -o build/jacobi_elliptic.html
.venv/bin/python -m marimo export html marimo_notebooks/dixon_elliptic.py -o build/dixon_elliptic.html
.venv/bin/python -m marimo export html marimo_notebooks/lemniscate.py -o build/lemniscate.html
```

The environment checks cover the Weierstrass differential equation and the
sigma/zeta derivative identities at 60-digit precision, SymPy simplification,
`evalf` and mpmath-backed `lambdify`, a numerical Jacobi-function plot rendered
to PNG, and execution/export of a small marimo notebook. These are compatibility
checks, not validation of the mathematical derivations in the source notebooks.
