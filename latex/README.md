# LaTeX notes

Build from this directory:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex
```

The document contains an abstract and author byline, introduction, Hamiltonian
hierarchy with a cited nonlinear-optics context table, shared elliptic identities
and common three-mode sigma solution.
The examples cover the Jacobi functions, Euler top, Duffing oscillator,
Lagrange top, Dixon functions and lemniscate functions and exponentials,
derived using the `rho` and `gamma_j` constants, with short historical
introductions and numerical comparison figures.
The hierarchy weights use `beta_j`; the Lagrange-top gravity coefficient
is denoted by `B = mg l` to avoid a notation clash.
Section files are included by `main.tex` so the examples can be added without
splitting the final document into separate publications. Generated files go
in `build/`.

To regenerate the figures and their reported errors, run from the
repository root:

```sh
.venv/bin/python latex/figures/generate_jacobi.py
.venv/bin/python latex/figures/generate_euler.py
.venv/bin/python latex/figures/generate_duffing.py
.venv/bin/python latex/figures/generate_lagrange.py
.venv/bin/python latex/figures/generate_dixon.py
.venv/bin/python latex/figures/generate_lemniscate.py
```

The scripts use the checked calculations from the companion marimo notebooks
and write vector PDFs plus validation values in `figures/`.
For Lagrange-top figure layout changes, `--reuse-data` reuses the latest checked
numerical results in `build/lagrange-data.json`.
