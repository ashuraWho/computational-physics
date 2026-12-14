from pathlib import Path
import csv
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
BLUE, GOLD, TEAL, INK = "#21559a", "#b75519", "#00816d", "#142e48"


def canvas(*args, **kwargs):
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.titlesize": 13,
            "axes.titleweight": "bold",
            "axes.titlepad": 12,
            "axes.labelpad": 6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#9cacba",
            "axes.labelcolor": INK,
            "axes.axisbelow": True,
            "axes.grid": True,
            "grid.color": "#e6edf2",
            "text.color": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "legend.fontsize": 10,
            "legend.frameon": False,
            "lines.linewidth": 2.2,
            "lines.markersize": 5,
            "xtick.direction": "out",
            "ytick.direction": "out",
        }
    )
    return plt.subplots(*args, **kwargs, layout="constrained")


def save(fig, name):
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(
        ROOT / "figures" / (name + ".png"),
        dpi=170,
        facecolor="white",
        bbox_inches="tight",
        pad_inches=0.16,
    )
    plt.close(fig)


def table(name, header, rows):
    (ROOT / "results").mkdir(exist_ok=True)
    with (ROOT / "results" / (name + ".csv")).open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header.split(","))
        writer.writerows(rows)


from experiments import oscillator, walk_statistics, crossing_curve


def run():
    fig, axes = canvas(1, 3, figsize=(13, 4.2))
    a, b, c = axes
    rows = []
    for method, col, m in zip(
        ("Euler", "Verlet", "RK4"), (GOLD, BLUE, TEAL), ("o", "s", "^")
    ):
        errors = []
        counts = [20, 40, 80, 160, 320]
        for n in counts:
            x, v = oscillator(method, 2 * np.pi / n, n)[-1]
            err = np.hypot(x - 1, v)
            rows.append((method, n, f"{err:.10e}"))
            errors.append(err)
        a.loglog(counts, errors, marker=m, color=col, label=method)
    table("integration", "method,steps,phase_space_error", rows)
    a.legend()
    a.set(xlabel="Steps per period", ylabel="Final state error")
    a.set_title("One oscillation", loc="left")
    walks = walk_statistics(200, 4096)
    table("diffusion", "step,mean_square_displacement,standard_error", walks)
    n, r2, se = walks.T
    b.fill_between(n, r2 - 2 * se, r2 + 2 * se, color=TEAL, alpha=0.25)
    b.plot(n, r2, color=TEAL, label="4,096 walkers")
    b.plot(n, n, ls="--", color=INK, label="Exact mean")
    b.set(xlabel="Step", ylabel="Mean square displacement")
    b.set_title("Planar diffusion", loc="left")
    b.legend()
    ps = np.arange(40, 81, 4) / 100
    rows = []
    for size, col, mark in ((10, GOLD, "o"), (30, BLUE, "s")):
        hits = crossing_curve(size, 250, ps, seed=339 + size)
        for p, k in zip(ps, hits):
            rows.append((size, p, k, 250, k / 250))
        c.plot(ps, hits / 250, marker=mark, color=col, label=f"{size} × {size}")
    table("percolation", "side,p,crossings,trials,fraction", rows)
    c.set_title("Site percolation", loc="left")
    c.set(xlabel="Occupation probability", ylabel="Crossing fraction")
    c.legend(loc="upper left")
    save(fig, "experiments")
    # Keep the widget styles independent of the static figure.
    import matplotlib as mpl
    from explore import explorer

    with mpl.rc_context(mpl.rcParamsDefault):
        interactive, controls = explorer()
        save(interactive, "controls")


if __name__ == "__main__":
    run()
