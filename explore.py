"""Move the sliders to compare integration, diffusion and site percolation."""

import matplotlib.pyplot as plt
from matplotlib.widgets import Slider
from matplotlib.colors import ListedColormap
import numpy as np
from experiments import connected, oscillator, walk_statistics
from reproduce import INK, BLUE, TEAL, GOLD


def explorer():
    fig, axes = plt.subplots(1, 3, figsize=(13, 5.2))
    fig.subplots_adjust(left=0.065, bottom=0.29, right=0.98, top=0.81, wspace=0.35)
    field = np.random.default_rng(42).random((40, 40))
    controls = [
        Slider(fig.add_axes(rect), label, lo, hi, valinit=start, valstep=inc, color=col)
        for rect, label, lo, hi, start, inc, col in [
            ([0.135, 0.108, 0.16, 0.035], "Steps", 12, 120, 40, 2, BLUE),
            ([0.47, 0.108, 0.15, 0.035], "Walkers", 8, 1024, 64, 8, TEAL),
            ([0.78, 0.108, 0.16, 0.035], "p", 0, 1, 0.6, 0.01, GOLD),
        ]
    ]

    def phase(value):
        ax = axes[0]
        ax.clear()
        n = int(value)
        t = np.linspace(0, 2 * np.pi, 201)
        ax.plot(
            np.cos(t), -np.sin(t), ls="--", color=INK, lw=1.5, label="Exact", zorder=4
        )
        for method, col in (("Euler", GOLD), ("Verlet", BLUE)):
            x, v = oscillator(method, 2 * np.pi / n, n).T
            ax.plot(x, v, color=col, lw=2, label=method)
        ax.set_aspect("equal", adjustable="box")
        ax.set(xlabel="Position", ylabel="Velocity", title="One period")
        ax.legend(fontsize=8, frameon=False)
        fig.canvas.draw_idle()

    def diffusion(value):
        ax = axes[1]
        ax.clear()
        steps, y, se = walk_statistics(160, int(value)).T
        ax.fill_between(steps, y - 2 * se, y + 2 * se, color=TEAL, alpha=0.2)
        ax.plot(steps, y, color=TEAL)
        ax.plot(steps, steps, color=INK, ls="--")
        ax.set(xlabel="Step", ylabel="Mean square displacement", title="Random walks")
        fig.canvas.draw_idle()

    def grid(value):
        ax = axes[2]
        ax.clear()
        mask = field < value
        reach = connected(mask)
        ax.imshow(
            mask.astype(int) + reach,
            cmap=ListedColormap(["#e8eef4", INK, GOLD]),
            vmin=0,
            vmax=2,
            interpolation="nearest",
        )
        ax.set(
            xticks=[],
            yticks=[],
            xlabel="Orange sites connect to the top",
            title="Crossing" if reach[-1].any() else "No crossing",
        )
        fig.canvas.draw_idle()

    for control, fn in zip(controls, (phase, diffusion, grid)):
        control.on_changed(fn)
        fn(control.val)
    return fig, controls


if __name__ == "__main__":
    figure, sliders = explorer()
    plt.show()
