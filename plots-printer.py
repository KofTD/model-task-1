#!/usr/bin/env python3
"""Monochrome, print-friendly plots for lab 2 from the CSV files of part-1/2/4.

usage: python3 plots-printer.py [outdir=out] [--show]
Each plot is made when its CSV exists and is written both as 200 dpi PNG
and as a vector PDF:
  part-1 -> test_table.csv -> test_solution.{png,pdf}, test_error.{png,pdf}
  part-2 -> main_table.csv -> main_solutions.{png,pdf}, main_diff.{png,pdf}
  part-4 -> wide.csv       -> wide.{png,pdf}

The two solution-comparison figures are stacked (one curve per panel, shared
axes), so agreement reads as "the panels look identical". Everything else is
a single panel. Curves are told apart by line style, thickness, and hollow
markers only — nothing relies on colour.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def load(outdir: str, name: str):
    path = Path(outdir) / f"{name}.csv"
    return np.genfromtxt(path, delimiter=",", names=True) if path.exists() else None


def style_axes(ax):
    ax.grid(True, color="black", alpha=0.15, lw=0.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def save(fig, outdir: str, name: str, *, show: bool = False, top: float = 1.0):
    fig.tight_layout(rect=(0.0, 0.0, 1.0, top))
    png = Path(outdir) / f"{name}.png"
    pdf = Path(outdir) / f"{name}.pdf"
    fig.savefig(png, dpi=200)
    fig.savefig(pdf)
    if show:
        plt.show()
    plt.close(fig)
    print(f"saved {png}  {pdf}")


def single_figure():
    """A4 width, roughly half-A4 height — one panel."""
    return plt.subplots(figsize=(8.27, 5.5))


def stacked_figure(height: float = 8.0):
    """Two stacked panels with shared x and y axes — compare two curves."""
    return plt.subplots(2, 1, figsize=(8.27, height), sharex=True, sharey=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="Monochrome lab-2 plots for printing")
    ap.add_argument(
        "outdir",
        nargs="?",
        default="out",
        help="directory with the CSV files (default: out)",
    )
    ap.add_argument("--show", action="store_true", help="also open the figure windows")
    args = ap.parse_args()
    d = args.outdir

    t = load(d, "test_table")
    m = load(d, "main_table")
    w = load(d, "wide")

    # ------------------------------------------------------- test problem
    if t is not None:
        n = len(t) - 1
        every = max(1, n // 30)

        # u(x) on top, v(x) below — shared y so agreement is visible
        fig, (ax_u, ax_v) = stacked_figure()
        ax_u.plot(t["x"], t["u"], "k-", lw=2.0)
        ax_u.set_ylabel(r"$u(x)$ — аналитическое")

        ax_v.plot(
            t["x"],
            t["v"],
            "k--",
            lw=1.0,
            marker="o",
            ms=3.5,
            mfc="white",
            mec="black",
            markevery=every,
        )
        ax_v.set_ylabel(r"$v(x)$ — численное")
        ax_v.set_xlabel("$x$")

        for ax in (ax_u, ax_v):
            style_axes(ax)
        fig.suptitle(f"Тестовая задача, $n = {n}$")
        save(fig, d, "test_solution", show=args.show, top=0.95)

        # error as a grid function (single curve, unchanged layout)
        fig, ax = single_figure()
        ax.plot(
            t["x"],
            t["diff"],
            "k-",
            lw=0.9,
            marker="o",
            ms=3.5,
            mfc="white",
            mec="black",
            markevery=every,
        )
        ax.set(
            xlabel="$x_i$",
            ylabel=r"$u(x_i) - v(x_i)$",
            title="Погрешность как сеточная функция (тест)",
        )
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
        style_axes(ax)
        save(fig, d, "test_error", show=args.show)

    # ------------------------------------------------------- main problem
    if m is not None:
        n = len(m) - 1
        every = max(1, n // 30)

        # v(x) on top, v2(x) below — shared y so agreement is visible
        fig, (ax_v, ax_v2) = stacked_figure()
        ax_v.plot(
            m["x"],
            m["v"],
            "k--",
            lw=1.0,
            marker="o",
            ms=3.5,
            mfc="white",
            mec="black",
            markevery=every,
        )
        ax_v.set_ylabel(r"$v(x)$, шаг $h$")

        ax_v2.plot(
            m["x"],
            m["v2"],
            "k--",
            lw=1.0,
            marker="s",
            ms=3.5,
            mfc="white",
            mec="black",
            markevery=every,
        )
        ax_v2.set_ylabel(r"$v_2(x)$, шаг $h/2$")
        ax_v2.set_xlabel("$x$")

        for ax in (ax_v, ax_v2):
            style_axes(ax)
        fig.suptitle(f"Основная задача, $n = {n}$")
        save(fig, d, "main_solutions", show=args.show, top=0.95)

        # difference in the common nodes (markers only, single curve)
        fig, ax = single_figure()
        ax.plot(
            m["x"],
            m["diff"],
            "k--",
            marker="o",
            ms=3.5,
            mfc="white",
            mec="black",
            # ls="none",
            markevery=every,
        )
        ax.set(
            xlabel="$x_i$",
            ylabel=r"$v(x_i) - v_2(x_{2i})$",
            title="Разность численных решений в общих узлах",
        )
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
        style_axes(ax)
        save(fig, d, "main_diff", show=args.show)

    # ------------------------------------------------ wide-range study
    if w is not None:
        # wide range of n: -lg(eps) vs lg(n) — single panel, two curves
        fig, ax = single_figure()
        ok1, ok2 = w["eps1"] > 0, w["eps2"] > 0
        ax.plot(
            w["lgn"][ok1],
            w["mlg_eps1"][ok1],
            "k-",
            marker="o",
            ms=5,
            mfc="white",
            mec="black",
            label=r"тестовая задача: $-\lg \varepsilon_1$",
        )
        ax.plot(
            w["lgn"][ok2],
            w["mlg_eps2"][ok2],
            "k--",
            marker="s",
            ms=5,
            mfc="white",
            mec="black",
            label=r"основная задача: $-\lg \varepsilon_2$",
        )
        x0 = np.array([w["lgn"].min(), w["lgn"].min() + 2.0])
        ax.plot(
            x0,
            w["mlg_eps1"][0] + 2 * (x0 - x0[0]),
            "k:",
            lw=1.2,
            label="наклон второго порядка",
        )
        ax.set(
            xlabel=r"$\lg n$",
            ylabel=r"$-\lg \varepsilon$",
            title="Погрешность и точность в широком диапазоне $n$",
        )
        style_axes(ax)
        ax.legend()
        save(fig, d, "wide", show=args.show)

    if t is None and m is None and w is None:
        msg = f"no CSV files in {d}/ — run part-1, part-2 or part-4 first"
        raise SystemExit(msg)


if __name__ == "__main__":
    main()
