# Numerical experiments in physics

Why does an oscillator gain energy in a simulation? How many independent walkers do we need to see diffusion? When does a path span a random lattice?

This is a set of three interactive experiments based on problems I studied in my undergraduate computational physics laboratory at Sapienza. I have reimplemented them in Python, with independent checks and a small set of numerical experiments that can be repeated offline.

![Interactive controls for the time resolution, walker count and site occupation probability.](figures/controls.png)

## Try the controls

Install the dependencies below, then run `python explore.py` on a computer with a graphical Matplotlib backend. The picture above is a preview.

| Control | Try this | What to look for |
|---|---|---|
| Steps | Move from 12 to 120 steps per period | The Euler spiral tightens around the exact circle. Compare the phase of the Verlet solution. |
| Walkers | Increase the ensemble from 8 to 1,024 | The fluctuations around the dashed prediction generally shrink. |
| p | Increase the occupation probability from 0 to 1 | Orange marks every open site reachable from the top. Look for the first path to the bottom. |

The slider for occupation changes the threshold on a fixed random field, so raising it never closes an open site. The walker slider recomputes the ensemble with a fixed seed for each size. The illustrated trajectories can therefore change with the sample size.

## Reproduce the analysis

From the repository root, use Python 3.11–3.13 and a virtual environment. The commands below use a POSIX shell.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python reproduce.py
```

The script writes figures to [figures](figures/) and numerical results to [results](results/). It runs offline once the dependencies are installed.

![One-period integration error, planar diffusion and vertical crossing frequencies on square lattices.](figures/experiments.png)

### 1 · What goes wrong with forward Euler?

The dimensionless oscillator obeys $\ddot{x}=-x$ with initial state $(1,0)$. Forward Euler multiplies $x^2+v^2$ by $1+h^2$ at each step of size $h$. The expanding phase portrait is a numerical artefact. The [convergence experiment](results/integration.csv) reports the Euclidean state error after a full period. The tests independently check first-, second- and fourth-order behaviour at a fixed time for forward Euler, velocity Verlet and classical Runge–Kutta. RK4 here uses its polynomial specialised to the linear oscillator.

### 2 · How far does a walker travel?

For independent, isotropic unit steps on a square lattice, the cross terms in the expected squared displacement vanish. This gives $\langle r^2\rangle=n$ after $n$ steps. With 4,096 walkers and seed 24, the [mean squared displacement](results/diffusion.csv) after 200 steps is **203.15**, with a standard error of **3.21**. The shading spans two standard errors in each direction across walkers. Successive time points share paths and are correlated.

### 3 · Does an open path cross the lattice?

A breadth-first search visits four-neighbour open sites from the top row, with no wrapping. For a 2 × 2 square at $p=0.5$, direct enumeration gives 7 crossings in 16 equally probable configurations. This provides a small exact test of the search.

The [finite-size experiment](results/percolation.csv) uses 250 independent grids per size and shares each grid across probabilities. At $p=0.60$, 146 of the 10 × 10 grids and 148 of the 30 × 30 grids cross. The two fractions have sampling errors of roughly 0.03. These finite-grid experiments cannot determine the infinite-lattice critical probability.

## Code guide

- [Numerical models](experiments.py) implement the integrators, random walks and connectivity search.
- [Interactive view](explore.py) connects each model to its control.
- [Tests](tests/test_experiments.py) exercise convergence, the ensemble mean, exhaustive enumeration and changes to all three sliders.

## Attribution

[Emanuele Anzellotti](https://ashurawho.github.io/) · [ORCID](https://orcid.org/0009-0001-3976-3801) · [Citation metadata](CITATION.cff)

This repository was prepared with AI assistance for code, tests and documentation. Cite the original research and data separately from this implementation.
