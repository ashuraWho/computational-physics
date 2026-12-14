"""Dimensionless oscillator, random walks and square-lattice connectivity."""

from collections import deque
import numpy as np


def oscillator(method, step, n):
    """Evolve x'' = −x from rest at x=1."""
    if not (np.isfinite(step) and step > 0 and isinstance(n, int) and n >= 1):
        raise ValueError("Check time step and number of steps")
    state = np.empty((n + 1, 2))
    state[0] = 1, 0
    for i in range(n):
        x, v = state[i]
        h = step
        if method == "Euler":
            x, v = x + h * v, v - h * x
        elif method == "Verlet":
            v -= h * x / 2
            x += h * v
            v -= h * x / 2
        elif method == "RK4":
            # Classical fourth-order Runge–Kutta polynomial for this linear system.
            c = 1 - h * h / 2 + h**4 / 24
            s = h - h**3 / 6
            x, v = c * x + s * v, c * v - s * x
        else:
            raise ValueError("Unknown integration method")
        state[i + 1] = x, v
    return state


def walk_statistics(n, walkers, seed=24):
    """Sample independent nearest-neighbour walks without storing all trajectories."""
    if not (isinstance(n, int) and n > 0 and isinstance(walkers, int) and walkers > 1):
        raise ValueError("Use positive steps and at least two walkers")
    rng = np.random.default_rng(seed)
    directions = np.array([[1, 0], [-1, 0], [0, 1], [0, -1]])
    pos = np.zeros((walkers, 2), dtype=np.int64)
    results = [(0, 0.0, 0.0)]
    for i in range(1, n + 1):
        pos += directions[rng.integers(0, 4, size=walkers)]
        r2 = np.sum(pos * pos, axis=1)
        results.append((i, r2.mean(), r2.std(ddof=1) / np.sqrt(walkers)))
    return np.array(results)


def connected(sites):
    """Return all open sites connected to the top by four-neighbour steps."""
    sites = np.asarray(sites, dtype=bool)
    if sites.ndim != 2 or sites.size == 0:
        raise ValueError("Expected a non-empty grid")
    seen = np.zeros_like(sites)
    seen[0] = sites[0]
    queue = deque((0, c) for c in np.flatnonzero(sites[0]))
    rows, columns = sites.shape
    while queue:
        r, c = queue.popleft()
        for i, j in ((r - 1, c), (r + 1, c), (r, c - 1), (r, c + 1)):
            if 0 <= i < rows and 0 <= j < columns and sites[i, j] and not seen[i, j]:
                seen[i, j] = True
                queue.append((i, j))
    return seen


def crossing_curve(size, trials, probabilities, seed=123):
    """Reuse the random field at different p to give nested configurations."""
    grid = np.asarray(probabilities, float)
    if (
        size < 1
        or trials < 1
        or grid.ndim != 1
        or not grid.size
        or not np.isfinite(grid).all()
        or np.any((grid < 0) | (grid > 1))
    ):
        raise ValueError("Check grid size, count and probabilities")
    rng = np.random.default_rng(seed)
    hits = np.zeros(len(grid), int)
    for _ in range(trials):
        u = rng.random((size, size))
        for j, p in enumerate(grid):
            hits[j] += connected(u < p)[-1].any()
    return hits
