#!/usr/bin/env python3
"""Generate paper-and-ink style figures for the vibration mechanics notes.

Usage: python vibration_figures.py
Output: docs/振动力学/images/*.png
"""
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "docs", "振动力学", "images")
os.makedirs(OUT, exist_ok=True)

PAPER = "#f8f7f3"
INK = "#1b1e1c"
INK2 = "#4d534e"
MUTED = "#7a817a"
RULE = "#deddd5"
ACCENT = "#2f5d50"
ACCENT_L = "#e7efe9"
ACCENT_M = "#9cc3b2"
WARM = "#b07a4a"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [
        "Noto Sans CJK SC", "Source Han Sans SC", "Microsoft YaHei", "DejaVu Sans",
    ],
    "axes.unicode_minus": False,
    "font.size": 9.5,
    "mathtext.fontset": "dejavusans",
    "figure.facecolor": PAPER,
    "savefig.facecolor": PAPER,
    "savefig.dpi": 220,
})


def save(fig, name):
    path = os.path.join(OUT, name)
    fig.savefig(path, dpi=220, bbox_inches="tight", pad_inches=0.12,
                facecolor=PAPER)
    plt.close(fig)
    print("wrote", path)


def open_axes(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK2)
        ax.spines[side].set_linewidth(0.9)
    ax.tick_params(labelsize=8, colors=MUTED, width=0.8, length=3)


def panel(ax, s):
    ax.text(0.02, 0.97, s, transform=ax.transAxes, fontsize=9,
            color=MUTED, ha="left", va="top", zorder=9,
            bbox=dict(facecolor=PAPER, edgecolor="none", pad=1.2))


def caption(ax, s, y=-0.24):
    ax.text(0.5, y, s, transform=ax.transAxes, fontsize=8.3,
            color=MUTED, ha="center", va="top", zorder=9)


def wall_hatch(ax, x0, x1, y, direction=-1, n=14):
    ax.plot([x0, x1], [y, y], color=INK, lw=1.8, zorder=3)
    for x in np.linspace(x0, x1, n):
        ax.plot([x, x - 0.1], [y, y + direction * 0.13],
                color=MUTED, lw=0.7, zorder=2)


def arrow(ax, p1, p2, color=INK2, lw=1.1, ms=9):
    ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=ms,
                                 lw=lw, color=color, zorder=4))


# ------------------------------------------------------------
# 1. 三种阻尼的自由振动
# ------------------------------------------------------------
def fig_damping_cases():
    t = np.linspace(0, 10, 700)
    w0 = 1.0
    x0 = 1.0
    cases = [
        (0.15, "欠阻尼 ξ=0.15", ACCENT),
        (1.0, "临界阻尼 ξ=1", WARM),
        (1.8, "过阻尼 ξ=1.8", INK2),
    ]
    fig, ax = plt.subplots(figsize=(7.4, 3.5))
    for xi, lab, col in cases:
        if xi < 1:
            wd = w0 * np.sqrt(1 - xi**2)
            x = np.exp(-xi*w0*t) * (x0*np.cos(wd*t) + xi*w0*x0/wd*np.sin(wd*t))
            ax.plot(t, np.exp(-xi*w0*t), ls=":", lw=1.0, color=col, alpha=0.75)
            ax.plot(t, -np.exp(-xi*w0*t), ls=":", lw=1.0, color=col, alpha=0.75)
        elif np.isclose(xi, 1.0):
            x = (x0 + w0*x0*t)*np.exp(-w0*t)
        else:
            s = w0*np.sqrt(xi**2 - 1)
            l1, l2 = -xi*w0 + s, -xi*w0 - s
            c1 = -l2/(l1 - l2)
            c2 = l1/(l1 - l2)
            x = c1*np.exp(l1*t) + c2*np.exp(l2*t)
        ax.plot(t, x, lw=1.8, color=col, label=lab, solid_capstyle="round")
    ax.axhline(0, color=RULE, lw=0.8, zorder=0)
    ax.set_xlim(0, 10)
    ax.set_ylim(-1.05, 1.05)
    ax.set_xlabel(r"无量纲时间 $\omega_0 t$")
    ax.set_ylabel(r"位移 $x/x_0$")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    open_axes(ax)
    caption(ax, "同一初始位移、零初速度：欠阻尼往复衰减，临界与过阻尼不再振荡")
    save(fig, "ch1_damping_cases.png")


# ------------------------------------------------------------
# 2. 幅频与相频特性
# ------------------------------------------------------------
def fig_amp_phase():
    r = np.linspace(0.01, 3.0, 900)
    xis = [0.05, 0.10, 0.20, 0.50]
    cols = [ACCENT, ACCENT_M, WARM, INK2]
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.6))

    ax = axes[0]
    for xi, col in zip(xis, cols):
        beta = 1/np.sqrt((1 - r**2)**2 + (2*xi*r)**2)
        ax.plot(r, beta, lw=1.7, color=col, label=fr"$\xi={xi:g}$")
    ax.axvline(1, color=RULE, lw=0.9, zorder=0)
    ax.set_xlim(0, 3)
    ax.set_ylim(0, 11)
    ax.set_xlabel(r"频率比 $\bar\omega=\omega/\omega_0$")
    ax.set_ylabel(r"位移放大系数 $\beta$")
    ax.legend(frameon=False, fontsize=8.5)
    open_axes(ax)
    panel(ax, "幅频特性")

    ax = axes[1]
    for xi, col in zip(xis, cols):
        theta = np.arccos((1 - r**2)/np.sqrt((1 - r**2)**2 + (2*xi*r)**2))
        ax.plot(r, np.degrees(theta), lw=1.7, color=col)
    ax.axvline(1, color=RULE, lw=0.9, zorder=0)
    ax.set_xlim(0, 3)
    ax.set_ylim(0, 185)
    ax.set_xlabel(r"频率比 $\bar\omega$")
    ax.set_ylabel(r"相位差 $\theta$（°）")
    open_axes(ax)
    panel(ax, "相频特性")

    caption(axes[0], "低频趋近静位移，共振附近被放大，高频迅速衰减")
    caption(axes[1], "低频同相、共振滞后 90°、高频反相")
    save(fig, "ch1_amp_phase.png")


# ------------------------------------------------------------
# 3. 基础激励的传递率
# ------------------------------------------------------------
def fig_transmissibility():
    r = np.linspace(0.01, 3.2, 900)
    xis = [0.10, 0.30, 0.70]
    cols = [ACCENT, ACCENT_M, WARM]
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.6), sharex=True)

    ax = axes[0]
    for xi, col in zip(xis, cols):
        TA = np.sqrt((1 + (2*xi*r)**2)/((1 - r**2)**2 + (2*xi*r)**2))
        ax.plot(r, TA, lw=1.7, color=col, label=fr"$\xi={xi:g}$")
    ax.axhline(1, color=RULE, lw=0.9, zorder=0)
    ax.axvline(np.sqrt(2), color=RULE, lw=0.9, ls="--", zorder=0)
    ax.set_xlim(0, 3.2)
    ax.set_ylim(0, 5.5)
    ax.set_xlabel(r"频率比 $\bar\omega$")
    ax.set_ylabel(r"绝对传递率 $T_{\rm A}$")
    ax.legend(frameon=False, fontsize=8.5)
    open_axes(ax)
    panel(ax, "隔振：高频让绝对运动变小")

    ax = axes[1]
    for xi, col in zip(xis, cols):
        TR = r**2/np.sqrt((1 - r**2)**2 + (2*xi*r)**2)
        ax.plot(r, TR, lw=1.7, color=col)
    ax.axhline(1, color=RULE, lw=0.9, zorder=0)
    ax.axvline(np.sqrt(2), color=RULE, lw=0.9, ls="--", zorder=0)
    ax.set_xlim(0, 3.2)
    ax.set_ylim(0, 5.5)
    ax.set_xlabel(r"频率比 $\bar\omega$")
    ax.set_ylabel(r"相对传递率 $T_{\rm R}$")
    open_axes(ax)
    panel(ax, "测振：高频让相对运动变大")

    caption(axes[0], "两条曲线都在 ω̄=√2 处与 1 相交，这是隔振区与放大区的分界")
    save(fig, "ch1_transmissibility.png")


# ------------------------------------------------------------
# 4. 三自由度链式系统的三阶振型
# ------------------------------------------------------------
def fig_chain_modes():
    pos = np.array([0.0, 1.0, 2.0])
    modes = [
        (np.array([1.0, np.sqrt(2), 1.0]), "第 1 阶：0 个节点", ACCENT),
        (np.array([1.0, 0.0, -1.0]), "第 2 阶：1 个节点", WARM),
        (np.array([1.0, -np.sqrt(2), 1.0]), "第 3 阶：2 个节点", INK2),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(9.0, 3.2), sharey=True)
    for ax, (phi, lab, col) in zip(axes, modes):
        phi = phi/np.max(np.abs(phi))
        ax.axhline(0, color=RULE, lw=1.0, zorder=0)
        ax.plot(pos, phi, "-o", color=col, lw=1.8, ms=7, mfc=PAPER,
                mec=col, mew=1.6, zorder=3)
        ax.set_xlim(-0.25, 2.25)
        ax.set_ylim(-1.15, 1.15)
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels([r"$m_1$", r"$m_2$", r"$m_3$"])
        ax.set_xlabel("质点位置")
        open_axes(ax)
        ax.text(0.98, 0.05, lab, transform=ax.transAxes, fontsize=9,
                color=MUTED, ha="right", va="bottom", zorder=9,
                bbox=dict(facecolor=PAPER, edgecolor="none", pad=1.2))
    axes[0].set_ylabel("振型分量（归一化）")
    caption(axes[1], "节点数随阶数增加；中间质量的振幅在第二阶为零")
    save(fig, "ch2_chain_modes.png")


# ------------------------------------------------------------
# 5. 动力消振器的幅频曲线
# ------------------------------------------------------------
def fig_absorber():
    mbar = 0.25
    delta = 1/(1 + mbar)
    r = np.linspace(0.35, 1.9, 1400)
    fig, ax = plt.subplots(figsize=(7.6, 4.0))

    def beta(xi):
        num = (2*r*xi)**2 + (r**2 - delta**2)**2
        bracket = mbar*(r*delta)**2 - (r**2 - delta**2)*(r**2 - 1)
        den = (2*r*xi)**2*(r**2 - 1 + mbar*r**2)**2 + bracket**2
        return np.sqrt(num/den)

    for xi, lab, col, lw in [
        (0.0, "ξ=0（无阻尼）", WARM, 1.4),
        (0.10, "ξ=0.10", ACCENT_M, 1.8),
        (0.30, "ξ=0.30", ACCENT, 1.8),
    ]:
        ax.plot(r, beta(xi), lw=lw, color=col, label=lab,
                ls="--" if xi == 0 else "-")

    # xi -> infinity limit
    inf = 1/np.abs(r**2 - 1 + mbar*r**2)
    ax.plot(r, inf, lw=1.4, ls=":", color=INK2, label=r"$\xi\to\infty$")

    # S, T points
    w2 = 1/(1 + mbar)*(1 + np.array([-1, 1])*np.sqrt(mbar/(2 + mbar)))
    w = np.sqrt(w2)
    ax.plot(w, [np.abs(1/(ww**2 - 1 + mbar*ww**2)) for ww in w],
            "o", ms=7, mfc=PAPER, mec=WARM, mew=1.6, zorder=6)
    for ww, name in zip(w, ["S", "T"]):
        ax.annotate(name, (ww, 1/np.abs(ww**2 - 1 + mbar*ww**2)),
                    textcoords="offset points", xytext=(8, 6),
                    fontsize=9, color=WARM)
        ax.axvline(ww, color=RULE, lw=0.8, ls=":", zorder=0)

    ax.axhline(np.sqrt((2 + mbar)/mbar), color=RULE, lw=0.9, ls="--", zorder=0)
    ax.set_xlim(0.35, 1.9)
    ax.set_ylim(0, 14)
    ax.set_xlabel(r"频率比 $\bar\omega=\omega/\omega_0$")
    ax.set_ylabel(r"主质量放大系数 $\beta$")
    ax.legend(frameon=False, fontsize=8.2, loc="upper right", ncol=1)
    open_axes(ax)
    panel(ax, r"$\bar m=0.25,\ \delta=0.8$：所有阻尼曲线都过 S、T 两点")
    caption(ax, "最优调谐把峰值压到 3 倍静位移，但不可能压到零")
    save(fig, "ch2_absorber.png")


if __name__ == "__main__":
    fig_damping_cases()
    fig_amp_phase()
    fig_transmissibility()
    fig_chain_modes()
    fig_absorber()
