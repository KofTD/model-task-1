#!/usr/bin/env python3
"""Monochrome, print-friendly plots for lab 2 from the CSV files of part-1/2/4.

usage: python3 plot-printer-lab2.py [outdir] [--show]
Each figure is written both as a 200 dpi PNG and as a vector PDF.
Curves are distinguished by line style / markers only — no colour.

  part-1 -> test_table.csv -> test_solution.{png,pdf}, test_error.{png,pdf}
  part-2 -> main_table.csv -> main_solutions.{png,pdf}, main_diff.{png,pdf}
  part-4 -> wide.csv       -> wide.{png,pdf}
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def load(outdir, name):
    path = Path(outdir) / f"{name}.csv"
    return np.genfromtxt(path, delimiter=",", names=True) if path.exists() else None


def style_axes(ax):
    """Print-friendly axes: faint grey-black grid, no top/right spines."""
    ax.grid(True, color="black", alpha=0.15, lw=0.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def save(fig, outdir, name, show=False):
    fig.tight_layout()
    png = Path(outdir) / f"{name}.png"
    pdf = Path(outdir) / f"{name}.pdf"
    fig.savefig(png, dpi=200)
    fig.savefig(pdf)
    if show:
        plt.show()
    plt.close(fig)
    print(f"saved {png}  {pdf}")


def figure():
    """A4 width, half-A4 height — one clean panel per page section."""
    return plt.subplots(figsize=(8.27, 5.5))


def main():
    ap = argparse.ArgumentParser(description="Monochrome, print-friendly lab-2 plots")
    ap.add_argument(
        "outdir",
        nargs="?",
        default="out",
        help="directory with the CSV files (default: out)",
    )
    ap.add_argument("--show", action="store_true", help="also open the windows")
    args = ap.parse_args()
    d = args.outdir

    t = load(d, "test_table")
    m = load(d, "main_table")
    w = load(d, "wide")

    # ---------------------------------------------------------- test problem
    if t is not None:
        n = len(t) - 1
        every = max(1, n // 20)

        fig, ax = figure()
        ax.plot(t["x"], t["u"], "k-", lw=2.0, label="$u(x)$ — аналитическое")
        ax.plot(
            t["x"],
            t["v"],
            "k--",
            lw=1.2,
            marker="o",
            ms=3,
            mfc="white",
            mec="black",
            markevery=every,
            label="$v(x)$ — численное",
        )
        ax.set(xlabel="$x$", ylabel="$u,\\, v$", title=f"Тестовая задача, $n = {n}$")
        style_axes(ax)
        ax.legend()
        save(fig, d, "test_solution", args.show)

        fig, ax = figure()
        ax.plot(
            t["x"], t["diff"], "k-", lw=0.9, marker="o", ms=3, mfc="white", mec="black"
        )
        ax.set(
            xlabel="$x_i$",
            ylabel="$u(x_i) - v(x_i)$",
            title="Погрешность как сеточная функция (тест)",
        )
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
        style_axes(ax)
        save(fig, d, "test_error", args.show)

    # ------------------------------------------------------- main problem
    if m is not None:
        n = len(m) - 1
        every = max(1, (len(m) - 1) // 20)

        fig, ax = figure()
        ax.plot(m["x"], m["v"], "k-", lw=2.0, label="$v(x)$, шаг $h$")
        ax.plot(
            m["x"],
            m["v2"],
            "k--",
            lw=1.2,
            marker="s",
            ms=3,
            mfc="white",
            mec="black",
            markevery=every,
            label="$v_2(x)$, шаг $h/2$",
        )
        ax.set(xlabel="$x$", ylabel="$v,\\, v_2$", title=f"Основная задача, $n = {n}$")
        style_axes(ax)
        ax.legend()
        save(fig, d, "main_solutions", args.show)

        fig, ax = figure()
        ax.plot(
            m["x"], m["diff"], "k-", lw=0.9, marker="o", ms=3, mfc="white", mec="black"
        )
        ax.set(
            xlabel="$x_i$",
            ylabel="$v(x_i) - v_2(x_{2i})$",
            title="Разность численных решений в общих узлах",
        )
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
        style_axes(ax)
        save(fig, d, "main_diff", args.show)

    # -------------------------------------------------- wide-range study
    if w is not None:
        fig, ax = figure()
        ok1 = w["eps1"] > 0
        ok2 = w["eps2"] > 0
        ax.plot(
            w["lgn"][ok1],
            w["mlg_eps1"][ok1],
            "k-",
            marker="o",
            ms=4,
            mfc="white",
            mec="black",
            label="тестовая задача: $-\\lg\\varepsilon_1$",
        )
        ax.plot(
            w["lgn"][ok2],
            w["mlg_eps2"][ok2],
            "k--",
            marker="s",
            ms=4,
            mfc="white",
            mec="black",
            label="основная задача: $-\\lg\\varepsilon_2$",
        )
        x0 = np.array([w["lgn"].min(), w["lgn"].min() + 2.0])
        ax.plot(
            x0,
            w["mlg_eps1"][0] + 2 * (x0 - x0[0]),
            "k:",
            lw=1.0,
            label="наклон 2 (второй порядок)",
        )
        ax.set(
            xlabel="$\\lg n$",
            ylabel="$-\\lg\\varepsilon$",
            title="Погрешность и точность в широком диапазоне $n$",
        )
        style_axes(ax)
        ax.legend()
        save(fig, d, "wide", args.show)

    if t is None and m is None and w is None:
        raise SystemExit(f"no CSV files in {d}/ — run part-1, part-2 or part-4 first")


if __name__ == "__main__":
    main()
