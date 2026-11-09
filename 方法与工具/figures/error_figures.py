#!/usr/bin/env python3
"""Generate paper-and-ink style figures for the error theory notes.

Usage: python error_figures.py
Output: docs/误差理论与数据处理/images/*.png
"""
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "docs", "误差理论与数据处理", "images")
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


def box(ax, x, y, w, h, text, fc=PAPER, ec=INK2, lw=0.9, fs=9, color=INK,
        weight="normal", radius=0.12):
    p = FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                       boxstyle=f"round,pad=0.02,rounding_size={radius}",
                       facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3)
    ax.add_patch(p)
    ax.text(x, y, text, ha="center", va="center", fontsize=fs,
            color=color, fontweight=weight, zorder=4, linespacing=1.45)
    return p


def connect(ax, p1, p2, color=MUTED, lw=1.0, dashed=False):
    style = (0, (3, 3)) if dashed else "solid"
    ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=color, lw=lw,
            ls=style, zorder=2, solid_capstyle="round")


# ---------------------------------------------------------------- taxonomy
def fig_taxonomy():
    fig, ax = plt.subplots(figsize=(9.2, 3.7))
    ax.set_xlim(0, 10)
    ax.set_ylim(-0.45, 4)
    ax.axis("off")

    box(ax, 1.05, 2.0, 1.55, 0.72, "测量误差", fc=ACCENT_L, ec=ACCENT,
        fs=11, weight="bold", radius=0.16)

    # 表示形式
    box(ax, 3.5, 3.05, 1.45, 0.58, "表示形式", fc=ACCENT_L, ec=ACCENT_M)
    connect(ax, (1.83, 2.2), (2.78, 3.0))
    box(ax, 5.75, 3.35, 1.55, 0.52, "绝对误差 $\\Delta L$", ec=INK2)
    box(ax, 5.75, 2.72, 1.55, 0.52, "相对误差 $r$", ec=INK2)
    connect(ax, (4.23, 3.12), (4.97, 3.33))
    connect(ax, (4.23, 2.98), (4.97, 2.76))
    box(ax, 8.1, 2.72, 1.55, 0.52, "引用误差 $r_m$", ec=ACCENT, fs=8.8)
    connect(ax, (6.53, 2.72), (7.32, 2.72), color=ACCENT)

    # 性质特点
    box(ax, 3.5, 0.95, 1.45, 0.58, "性质特点", fc=ACCENT_L, ec=ACCENT_M)
    connect(ax, (1.83, 1.8), (2.78, 1.0))
    box(ax, 5.75, 1.42, 1.55, 0.52, "系统误差", ec=INK2)
    box(ax, 5.75, 0.78, 1.55, 0.52, "随机误差", ec=INK2)
    box(ax, 5.75, 0.14, 1.55, 0.46, "粗大误差", ec=INK2)
    connect(ax, (4.23, 1.05), (4.97, 1.38))
    connect(ax, (4.23, 0.92), (4.97, 0.82))
    connect(ax, (4.23, 0.82), (4.97, 0.24))

    ax.text(8.1, 1.42, "已定 / 未定\n不变 / 变化", ha="center", va="center",
            fontsize=8.2, color=INK2, linespacing=1.5)
    connect(ax, (6.53, 1.42), (7.22, 1.42), color=RULE)
    ax.text(8.1, 0.78, "统计规律\n不可修正", ha="center", va="center",
            fontsize=8.2, color=INK2, linespacing=1.5)
    connect(ax, (6.53, 0.78), (7.22, 0.78), color=RULE)
    ax.text(8.1, 0.14, "剔除", ha="center", va="center",
            fontsize=8.2, color=WARM)
    connect(ax, (6.53, 0.14), (7.55, 0.14), color=RULE)

    # 说明
    ax.text(0.1, -0.40, "注：绝对误差、相对误差是“怎么表示”；系统、随机、粗大是“什么性质”。",
            ha="left", va="bottom", fontsize=8, color=MUTED)
    save(fig, "ch1_error_taxonomy.png")


# ----------------------------------------------------------------- targets
def fig_targets():
    rng = np.random.default_rng(7)
    fig, axes = plt.subplots(1, 3, figsize=(9.0, 3.1))
    titles = ["(a) 系统误差小、随机误差大", "(b) 系统误差大、随机误差小",
              "(c) 两者都小"]
    subs = ["准确度高，精密度低", "精密度高，准确度低", "精确度高"]
    offsets = [(0.0, 0.0), (0.42, 0.30), (0.0, 0.0)]
    spreads = [0.72, 0.13, 0.13]

    for ax, title, sub, off, sp in zip(axes, titles, subs, offsets, spreads):
        ax.set_xlim(-1.25, 1.25)
        ax.set_ylim(-1.25, 1.25)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.add_patch(Circle((0, 0), 1.0, facecolor=PAPER, edgecolor=INK2,
                            lw=1.0, zorder=1))
        ax.add_patch(Circle((0, 0), 0.62, facecolor="none", edgecolor=RULE,
                            lw=0.9, zorder=1))
        ax.add_patch(Circle((0, 0), 0.24, facecolor="none", edgecolor=RULE,
                            lw=0.9, zorder=1))
        ax.plot([-1, 1], [0, 0], color=RULE, lw=0.7, zorder=1)
        ax.plot([0, 0], [-1, 1], color=RULE, lw=0.7, zorder=1)
        pts = rng.normal(0, sp, size=(9, 2)) + np.array(off)
        ax.scatter(pts[:, 0], pts[:, 1], s=20, color=ACCENT, alpha=0.78,
                   edgecolors="none", zorder=3)
        ax.set_title(title, fontsize=9.4, color=INK, pad=7)
        ax.text(0, -1.34, sub, ha="center", va="top", fontsize=9.0,
                color=ACCENT)
    save(fig, "ch1_precision_targets.png")


# ------------------------------------------------------- instrument error
def fig_instrument_error():
    fig, ax = plt.subplots(figsize=(7.4, 3.7))
    x = np.linspace(0.06, 1.0, 500)
    s = 1.0
    y = s / x
    ax.plot(x, y, color=ACCENT, lw=1.8, zorder=3)
    ax.axhline(s, color=WARM, lw=1.0, ls=(0, (4, 3)), zorder=1)
    ax.text(0.075, s + 0.25, "引用误差上限 $s=1.0\\%$", fontsize=8.6,
            color=WARM, va="bottom")

    pts = [(1.0, 1.0), (0.8, 1.25), (0.2, 5.0)]
    labels = ["100 $\\mu$A：1%", "80 $\\mu$A：1.25%", "20 $\\mu$A：5%"]
    places = [(0.98, 1.62, "right"), (0.60, 2.30, "left"),
              (0.25, 6.10, "left")]
    for (px, py), lab, (tx, ty, ha) in zip(pts, labels, places):
        ax.scatter([px], [py], s=32, color=INK, zorder=5)
        ax.annotate(lab, xy=(px, py), xytext=(tx, ty), ha=ha,
                    fontsize=8.6, color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))

    ax.set_xlabel("测量值 / 满量程  $x/x_m$", fontsize=9.5, color=INK2)
    ax.set_ylabel("最大相对误差  $r_x$ / %", fontsize=9.5, color=INK2)
    ax.set_xlim(0, 1.06)
    ax.set_ylim(0, 8)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK2)
        ax.spines[side].set_linewidth(0.9)
    ax.tick_params(labelsize=8.2, colors=MUTED, width=0.8, length=3)
    ax.grid(axis="y", color=RULE, lw=0.6, zorder=0)
    ax.text(0.02, 7.5, "同一块 1.0 级、100 $\\mu$A 满度表", transform=ax.transData,
            fontsize=8.4, color=MUTED, ha="left", va="top")
    ax.text(0.98, 0.04, "测量点越靠近满量程，相对误差越小",
            transform=ax.transAxes, ha="right", va="bottom",
            fontsize=8.4, color=MUTED)
    save(fig, "ch1_instrument_error.png")


# ----------------------------------------------------------- error sources
def fig_sources():
    fig, ax = plt.subplots(figsize=(8.4, 3.6))
    ax.set_xlim(0, 10)
    ax.set_ylim(-0.12, 3.18)
    ax.axis("off")

    box(ax, 5.0, 1.70, 2.1, 0.7, "测量误差来源", fc=ACCENT_L, ec=ACCENT,
        fs=11, weight="bold", radius=0.16)

    cards = [
        (2.35, 2.35, "测量装置误差",
         "标准器件误差\n仪器误差\n附件误差"),
        (7.65, 2.35, "测量环境误差",
         "温度、振动\n电源电压\n电磁干扰"),
        (2.35, 0.78, "测量方法误差",
         "方法不完善\n近似公式\n（理论误差）"),
        (7.65, 0.78, "测量人员误差",
         "责任心、熟练度\n生理感官、心理\n测量习惯"),
    ]
    for x, y, head, body in cards:
        box(ax, x, y, 3.2, 1.30, "", ec=INK2, lw=0.9, radius=0.10)
        ax.text(x, y + 0.40, head, ha="center", va="center", fontsize=9.6,
                color=ACCENT, fontweight="bold")
        ax.text(x, y - 0.25, body, ha="center", va="center", fontsize=8.4,
                color=INK2, linespacing=1.55)
        connect(ax, (5.0, 1.35), (x, y + 0.65), color=RULE, lw=0.9)

    ax.text(5.0, -0.08, "标准器件的误差一般要求控制在总误差的 1/3～1/10",
            ha="center", va="bottom", fontsize=8.2, color=MUTED)
    save(fig, "ch1_error_sources.png")


if __name__ == "__main__":
    fig_taxonomy()
    fig_targets()
    fig_instrument_error()
    fig_sources()
