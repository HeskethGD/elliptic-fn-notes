# Notes on Elliptic Functions and Classical Mechanics from a Common Canonical Hamiltonian

Tutorial notes and computational notebooks on elliptic functions and classical
mechanics, by Graham Hesketh.

The notes show how familiar systems arise as specialisations and projections of
a common canonical Hamiltonian hierarchy. Each example follows the connection
from the Hamiltonian and conserved modal powers to a scalar elliptic equation,
Weierstrass sigma solutions, and an explicit map to the target variables.

The individual systems and their elliptic solutions are well studied. The focus
here is the shared Hamiltonian viewpoint and the intermediate calculations
needed to follow it. The material is intended for readers learning elliptic
functions and their applications, and could provide worked examples for a course.

## Reading the notes

The manuscript is assembled in [latex/main.tex](latex/main.tex). It introduces
the hierarchy, collects the elliptic identities used throughout, and derives
the common three-mode sigma solution before working through six examples.

| Example | Main connection | Companion notebook |
| --- | --- | --- |
| Jacobi elliptic functions | Half-period sigma factors and the projections to `sn`, `cn`, `dn` | [Jacobi functions](marimo_notebooks/jacobi_elliptic.py) |
| Euler top | An invariant three-mode family projected to body angular momentum | [Euler top](marimo_notebooks/euler_top.py) |
| Duffing oscillator | Displacement and velocity obtained from modes and their products | [Duffing oscillator](marimo_notebooks/duffing_oscillator.py) |
| Lagrange top | Canonical sigma solutions projected to angular momentum and the vertical vector | [Lagrange top](marimo_notebooks/lagrange_top.py) |
| Dixon elliptic functions | Equal three-mode reduction and a third-period sigma representation | [Dixon functions](marimo_notebooks/dixon_elliptic.py) |
| Lemniscate functions | Equal four-mode reduction, quarter-period sigma factors, and `cl ± i sl` | [Lemniscate functions](marimo_notebooks/lemniscate.py) |

The manuscript also includes a cited table of nonlinear-optical models in the
same hierarchy. Their derivations are left to the referenced works; these notes
concentrate on classical mechanics and elliptic functions.

## Running the notebooks

The marimo notebooks combine tutorial text with SymPy derivations and checks,
mpmath evaluations, and numerical comparisons. Run the commands below from the
repository root so the notebooks can import their calculation helpers.

The Python environment has been tested with Python 3.14.7 on macOS ARM64:

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip check
```

Installation requires Git because [requirements.txt](requirements.txt) pins
mpmath and SymPy to source commits. The mpmath revision supplies native
Weierstrass functions, including `weierp`, `weierpprime`, `weierzeta` and
`weiersigma`; the SymPy revision accepts that development version of mpmath.
Other direct dependencies are pinned, while pip resolves transitive dependencies.

Start with the Jacobi example:

```sh
.venv/bin/python -m marimo edit marimo_notebooks/jacobi_elliptic.py
```

Substitute any notebook path from the table to open another example. To export
a notebook as a standalone HTML document:

```sh
mkdir -p build
.venv/bin/python -m marimo export html marimo_notebooks/jacobi_elliptic.py -o build/jacobi_elliptic.html
```

The numerical examples evaluate elliptic functions with 50-digit mpmath
arithmetic. Independent trajectories use a classical fourth-order Runge–Kutta
implementation with mpmath arithmetic. Matplotlib draws the black-and-white
figures, with lines for analytic solutions and markers for comparison values.
The notebooks report differential-equation residuals, conserved quantities and
agreement with independent integrations or alternative elliptic formulas.

## Building the manuscript

A LaTeX installation with `latexmk`, `pdflatex`, Biber and the packages used in
the manuscript is required. From the repository root:

```sh
cd latex
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex
```

The compiled document is written to `latex/build/main.pdf`. The figure PDFs and
reported validation values are included in `latex/figures/`; rebuilding the
manuscript alone does not rerun the numerical calculations.

To regenerate figures and validation values, use the Python scripts documented
in [latex/README.md](latex/README.md). For example, from the repository root:

```sh
.venv/bin/python latex/figures/generate_jacobi.py
```

## Repository layout

| Directory | Contents |
| --- | --- |
| [latex/](latex/) | Combined manuscript, bibliography, figures and figure-generation scripts |
| [marimo_notebooks/](marimo_notebooks/) | Tutorial notebooks and their symbolic and numerical calculation helpers |
| [jupyter_notebooks/](jupyter_notebooks/) | Earlier exploratory derivations and numerical examples |

Generated HTML exports, LaTeX build files and other temporary outputs belong in
the ignored `build/` directories. See [LICENSE](LICENSE) for the repository licence.
