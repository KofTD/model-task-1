#!/usr/bin/env python3
"""Plots for lab 2 from the CSV files written by part-1, part-2 and part-4.

usage: python3 plot.py [outdir=out]
Each plot is made when its CSV exists:
  part-1 -> test_table.csv -> test_solution.png, test_error.png
  part-2 -> main_table.csv -> main_solutions.png, main_diff.png
  part-4 -> wide.csv       -> wide.png
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

d = sys.argv[1] if len(sys.argv) > 1 else "out"


def load(name):
    path = f"{d}/{name}.csv"
    return (
        np.genfromtxt(path, delimiter=",", names=True) if Path(path).exists() else None
    )


def save(fig, name):
    fig.tight_layout()
    plt.show()
    fig.savefig(f"{d}/{name}.png", dpi=150)
    plt.close(fig)
    print(f"saved {d}/{name}.png")


t, m, w = load("test_table"), load("main_table"), load("wide")

if t is not None:
    # u(x) and v(x) on one plot
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(
        t["x"],
        t["u"],
        "-",
        lw=2.5,
        color="tab:blue",
        label=r"$u(x)$ — аналитическое",
    )
    ax.plot(
        t["x"],
        t["v"],
        "--",
        lw=1.5,
        color="tab:orange",
        label=r"$v(x)$ — численное",
    )
    ax.set(xlabel="x", ylabel="u, v", title=f"Тестовая задача, n = {len(t) - 1}")
    ax.grid(alpha=0.3)
    ax.legend()
    save(fig, "test_solution")

    # error as a grid function
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(t["x"], t["diff"], "-o", ms=2, lw=1)
    ax.set(
        xlabel=r"$x_i$",
        ylabel=r"$u(x_i) - v(x_i)$",
        title="Погрешность как сеточная функция (тест)",
    )
    ax.grid(alpha=0.3)
    save(fig, "test_error")

if m is not None:
    # v(x) and v2(x) on one plot
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(m["x"], m["v"], "-", lw=2.5, color="tab:blue", label=r"$v(x)$, шаг h")
    ax.plot(
        m["x"],
        m["v2"],
        "--",
        lw=1.5,
        color="tab:orange",
        label=r"$v_2(x)$, шаг h/2",
    )
    ax.set(xlabel="x", ylabel=r"$v$, $v_2$", title=f"Основная задача, n = {len(m) - 1}")
    ax.grid(alpha=0.3)
    ax.legend()
    save(fig, "main_solutions")

    # difference in the common nodes
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(m["x"], m["diff"], "o", ms=2, lw=1)
    ax.set(
        xlabel=r"$x_i$",
        ylabel=r"$v(x_i) - v_2(x_{2i})$",
        title="Разность численных решений в общих узлах",
    )
    ax.grid(alpha=0.3)
    save(fig, "main_diff")

if w is not None:
    # wide range of n: -lg(eps) vs lg(n)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ok1, ok2 = w["eps1"] > 0, w["eps2"] > 0
    ax.plot(
        w["lgn"][ok1],
        w["mlg_eps1"][ok1],
        "-o",
        label=r"тестовая задача: $-\lg \epsilon_1$",
    )
    ax.plot(
        w["lgn"][ok2],
        w["mlg_eps2"][ok2],
        "-s",
        label=r"основная задача: $-\lg \epsilon_2$",
    )
    x0 = np.array([w["lgn"].min(), w["lgn"].min() + 2.0])
    ax.plot(
        x0,
        w["mlg_eps1"][0] + 2 * (x0 - x0[0]),
        "k:",
        lw=1,
        label="наклон 2 (второй порядок)",
    )
    ax.set(
        xlabel=r"$\lg n$",
        ylabel=r"$-\lg \epsilon$",
        title="Погрешность и точность в широком диапазоне n",
    )
    ax.grid(alpha=0.3)
    ax.legend()
    save(fig, "wide")

if t is None and m is None and w is None:
    sys.exit(f"no CSV files in {d}/ — run part-1, part-2 or part-4 first")
