"""Lixiviant figure theme for Matplotlib.

One module, no dependencies beyond Matplotlib (Pillow only for `preview`).
The rules it implements are in FIGURE_STYLE_GUIDE.md, next to this file.

    import lixfig as lx

    lx.use("plate")                       # or "paper"
    fig, ax = lx.figure(
        headline="The finding, as a sentence.",
        deck="What was measured, in what, and how many.",
        source="Author et al. (2022) · CC BY 4.0",
    )
    ax.plot(x, y, color=lx.T.ink)
    lx.axis(ax, grid="y")
    lx.save(fig, "figures/finding", title="…", alt="…", inputs=["results/x.csv"])

Every size in this module is given in pixels of the finished 1600-pixel-wide
image. Use `lx.px(n)` wherever Matplotlib wants points.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
from pathlib import Path
from types import SimpleNamespace

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.text import Text

__all__ = ["T", "use", "figure", "axis", "label", "callout", "refline", "legend", "hero",
           "cmap", "ramp", "mark_missing", "px", "area", "audit", "save", "preview", "SIZES", "TYPE"]

DPI = 100
SIZES = {"wide": (1600, 900), "square": (1600, 1600), "portrait": (1600, 2000)}

# Type scale, in pixels of the finished image.
TYPE = SimpleNamespace(headline=54, deck=28, panel=28, hero=88, label=24, tick=24, note=22, minimum=22)

# Layout, in pixels of the finished image.
MARGIN = 72          # left and right
TOP = 60             # canvas top to headline top
FOOT_RULE = 84       # canvas bottom to footer hairline
FOOT_TEXT = 42       # canvas bottom to footer text centre

SANS = ["Inter", "Segoe UI", "Arial", "DejaVu Sans"]
SERIF = ["Source Serif 4", "Georgia", "DejaVu Serif"]

THEMES = {
    "plate": dict(
        name="plate", mode="dark",
        ground="#060607", text="#f4f4f5", muted="#a1a1aa",
        ink="#fefdd0", ink_dim="#8e8d76", context="#71717a", faint="#3f3f46",
        grid="#232326", axis="#52525b",
        series=["#2fb5a3", "#e8704f", "#5b9bee", "#c58a12", "#9a86ea", "#dd6aa0"],
        ordinal=["#5e4b1c", "#8a6e22", "#b5932f", "#dcc062", "#fefdd0"],
        sequential=["#100e08", "#3a2f13", "#6b561d", "#a3832a", "#d6b655", "#f1e39c", "#fefdd0"],
        diverging=["#8fc0fa", "#3f78c4", "#26262a", "#b9502f", "#f59a7c"],
        up="#e8704f", down="#5b9bee", missing="#060607",
    ),
    "paper": dict(
        name="paper", mode="light",
        ground="#f5f4ee", text="#18181b", muted="#52525b",
        ink="#18181b", ink_dim="#6f6f72", context="#8a8a82", faint="#d3d2ca",
        grid="#e2e1d9", axis="#a1a1aa",
        series=["#0f8f80", "#cf5230", "#2f74d0", "#a87400", "#6f57d6", "#c4487f"],
        ordinal=["#c2a646", "#a3841f", "#7f6310", "#59440a", "#332704"],
        sequential=["#efe9cf", "#dccb8b", "#c2a646", "#a3841f", "#7f6310", "#59440a", "#332704"],
        diverging=["#1f5fb5", "#8db4e6", "#e6e5df", "#eba58e", "#bf4322"],
        up="#cf5230", down="#2f74d0", missing="#f5f4ee",
    ),
}

T = SimpleNamespace(**THEMES["plate"])
_fonts_loaded = False


def px(pixels: float) -> float:
    """Pixels of the finished image → points."""
    return pixels * 72.0 / DPI


def area(diameter: float) -> float:
    """Marker diameter in pixels → the `s` value `ax.scatter` expects."""
    return px(diameter) ** 2


def _load_fonts() -> list[str]:
    """Register the brand fonts; return the families that are missing."""
    global _fonts_loaded
    if not _fonts_loaded:
        folders = [Path(__file__).resolve().parent / "fonts"]
        if os.environ.get("LIXIVIANT_FONT_DIR"):
            folders.insert(0, Path(os.environ["LIXIVIANT_FONT_DIR"]))
        for folder in folders:
            if folder.is_dir():
                for file in sorted(folder.glob("*.[ot]tf")):
                    font_manager.fontManager.addfont(str(file))
        _fonts_loaded = True
    have = {f.name for f in font_manager.fontManager.ttflist}
    return [family for family in ("Inter", "Source Serif 4") if family not in have]


def use(theme: str = "plate", *, strict_fonts: bool = False) -> SimpleNamespace:
    """Switch theme and set every rcParam. Call once, before making a figure."""
    missing = _load_fonts()
    if missing:
        message = (f"brand fonts not found: {', '.join(missing)}. Put the fonts folder beside lixfig.py or set "
                   "LIXIVIANT_FONT_DIR. A figure rendered with fallback fonts is a draft, not a release.")
        if strict_fonts:
            raise RuntimeError(message)
        print("lixfig: " + message)
    T.__dict__.clear()
    T.__dict__.update(THEMES[theme])
    T.fonts_ok = not missing
    mpl.rcParams.update({
        "figure.dpi": DPI, "savefig.dpi": DPI,
        "figure.facecolor": T.ground, "savefig.facecolor": T.ground, "axes.facecolor": T.ground,
        "font.family": SANS, "font.size": px(TYPE.tick), "font.weight": 400,
        "text.color": T.text,
        "axes.edgecolor": T.axis, "axes.linewidth": px(2),
        "axes.labelcolor": T.muted, "axes.labelsize": px(TYPE.label), "axes.labelweight": 400,
        "axes.labelpad": px(14),
        "axes.titlesize": px(TYPE.panel), "axes.titleweight": 600, "axes.titlecolor": T.text,
        "axes.titlelocation": "left", "axes.titlepad": px(26),
        "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
        "axes.axisbelow": True, "axes.grid": False,
        "axes.prop_cycle": mpl.cycler(color=T.series),
        "axes.formatter.use_mathtext": True, "axes.unicode_minus": True,
        "grid.color": T.grid, "grid.linewidth": px(2), "grid.linestyle": "-",
        "xtick.color": T.muted, "ytick.color": T.muted,
        "xtick.labelsize": px(TYPE.tick), "ytick.labelsize": px(TYPE.tick),
        "xtick.major.size": 0, "ytick.major.size": 0, "xtick.minor.size": 0, "ytick.minor.size": 0,
        "xtick.major.pad": px(12), "ytick.major.pad": px(12),
        "lines.linewidth": px(4), "lines.markersize": px(18), "lines.solid_capstyle": "butt",
        "lines.markeredgewidth": px(4), "lines.markeredgecolor": T.ground,
        "patch.linewidth": 0, "patch.edgecolor": T.ground,
        "scatter.edgecolors": T.ground,
        "hatch.linewidth": px(2), "hatch.color": T.ground,
        "errorbar.capsize": 0,
        "boxplot.flierprops.markersize": px(10),
        "legend.frameon": False, "legend.fontsize": px(TYPE.label), "legend.labelcolor": T.text,
        "legend.handlelength": 1.1, "legend.handletextpad": 0.5, "legend.columnspacing": 1.6,
        "legend.borderaxespad": 0, "legend.borderpad": 0,
        "image.cmap": "lix_sequential", "image.interpolation": "nearest",
        "mathtext.fontset": "custom", "mathtext.rm": "Inter", "mathtext.it": "Inter:italic",
        "mathtext.bf": "Inter:bold", "mathtext.fallback": "stixsans",
        "svg.fonttype": "path", "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.bbox": None, "savefig.pad_inches": 0,
    })
    for kind in ("sequential", "diverging"):
        for name, colors in ((f"lix_{kind}", getattr(T, kind)), (f"lix_{kind}_r", getattr(T, kind)[::-1])):
            map_ = LinearSegmentedColormap.from_list(name, colors, N=256)
            map_.set_bad(T.missing)
            if name in mpl.colormaps:
                mpl.colormaps.unregister(name)
            mpl.colormaps.register(map_)
    return T


def cmap(kind: str = "sequential", reverse: bool = False):
    """`sequential` for magnitude, `diverging` for signed values about a real midpoint."""
    return mpl.colormaps[f"lix_{kind}" + ("_r" if reverse else "")]


def ramp(n: int) -> list[str]:
    """n ordered steps (2–5) for ordered categories: one hue, quiet → loud."""
    if not 2 <= n <= 5:
        raise ValueError("an ordinal ramp has 2 to 5 steps; bin the data or use a colour bar")
    picks = {2: (1, 4), 3: (0, 2, 4), 4: (0, 1, 3, 4), 5: (0, 1, 2, 3, 4)}[n]
    return [T.ordinal[i] for i in picks]


def mark_missing(ax, matrix) -> None:
    """Put a small cross in every NaN cell of a heatmap drawn with `imshow`.

    Missing cells are left in the ground colour; the cross keeps them from being read as low values.
    """
    for row, values in enumerate(matrix):
        for column, value in enumerate(values):
            if value != value:
                ax.plot([column], [row], marker="x", markersize=px(14), markeredgewidth=px(2.5),
                        markeredgecolor=T.muted, linestyle="")


def figure(headline: str, deck: str | None = None, source: str | None = None, *,
           size: str | tuple[int, int] = "wide", nrows: int = 1, ncols: int = 1,
           width_ratios=None, height_ratios=None, gap: float = 96,
           wordmark: str | None = "lixiviant.ai", **subplot_kw):
    """A canvas with the headline, deck and footer placed, and the axes inside what is left.

    headline  the finding, as a sentence; break lines yourself with "\\n" (two at most)
    deck      what was measured, in what, and how many; one or two lines
    source    data credit and licence, for the footer
    gap       space between panels, in pixels
    """
    width, height = SIZES[size] if isinstance(size, str) else size
    fig = plt.figure(figsize=(width / DPI, height / DPI), dpi=DPI)
    renderer = fig.canvas.get_renderer()
    left = MARGIN / width
    y = height - TOP
    head = fig.text(left, y / height, headline, ha="left", va="top", family=SERIF, weight=400,
                    size=px(TYPE.headline), linespacing=1.12, color=T.text)
    y = head.get_window_extent(renderer).y0
    if deck:
        sub = fig.text(left, (y - 22) / height, deck, ha="left", va="top", size=px(TYPE.deck),
                       linespacing=1.4, color=T.muted)
        y = sub.get_window_extent(renderer).y0
    fig.add_artist(plt.Line2D([left, 1 - left], [FOOT_RULE / height] * 2, color=T.faint, linewidth=px(2)))
    if source:
        fig.text(left, FOOT_TEXT / height, source, ha="left", va="center", size=px(TYPE.note), color=T.muted)
    if wordmark:
        fig.text(1 - left, FOOT_TEXT / height, wordmark, ha="right", va="center", size=px(TYPE.note),
                 weight=500, color=T.text)
    top, bottom = y - 40, FOOT_RULE + 36
    fig.set_layout_engine("constrained", rect=(left, bottom / height, 1 - 2 * left, (top - bottom) / height),
                          w_pad=0, h_pad=0, wspace=gap / (width - 2 * MARGIN), hspace=gap / (top - bottom))
    axes = fig.subplots(nrows, ncols, gridspec_kw=dict(width_ratios=width_ratios, height_ratios=height_ratios),
                        **subplot_kw)
    fig.lx = SimpleNamespace(width=width, height=height, top=top, bottom=bottom, theme=T.name)
    return fig, axes


def axis(ax, grid: str | None = "y", *, baseline: bool = True, zero: bool = False):
    """Apply the house axis treatment.

    grid      "y", "x", "both" or None; hairlines, behind the marks
    baseline  draw the value-axis baseline (bars need it; dot plots usually do not)
    zero      draw a zero line across the plot, for signed values
    """
    ax.grid(False)
    if grid:
        ax.grid(True, axis=grid)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_visible(baseline)
    ax.tick_params(length=0)
    if zero:
        ax.axhline(0, color=T.axis, linewidth=px(2), zorder=1)
    return ax


def label(ax, x, y, text, *, dx: float = 0, dy: float = 0, ha="left", va="center",
          color=None, weight=400, size=None, **kw):
    """A direct label at a data point, offset by (dx, dy) pixels. Text ink, never the series colour."""
    return ax.annotate(text, (x, y), xytext=(px(dx), px(dy)), textcoords="offset points", ha=ha, va=va,
                       color=color or T.text, weight=weight, size=px(size or TYPE.label),
                       annotation_clip=False, **kw)


def callout(ax, xy, text, *, dx: float, dy: float, ha="left", va="center", weight=500, **kw):
    """A label joined to its point by a plain leader line (no arrowhead, no box)."""
    return ax.annotate(text, xy, xytext=(px(dx), px(dy)), textcoords="offset points", ha=ha, va=va,
                       color=T.text, weight=weight, size=px(TYPE.label), annotation_clip=False,
                       arrowprops=dict(arrowstyle="-", color=T.muted, linewidth=px(2),
                                       shrinkA=px(8), shrinkB=px(14)), **kw)


def refline(ax, value, text=None, *, orient="h", side="right", above=True):
    """A threshold or reference: dashed, muted, labelled in words where it sits."""
    dash = (0, (5, 4))
    if orient == "h":
        ax.axhline(value, color=T.muted, linewidth=px(2.5), linestyle=dash, zorder=2)
        if text:
            x = 1 if side == "right" else 0
            ax.annotate(text, (x, value), xycoords=("axes fraction", "data"),
                        xytext=(0, px(12 if above else -12)), textcoords="offset points",
                        ha=side, va="bottom" if above else "top", color=T.muted, size=px(TYPE.note))
    else:
        ax.axvline(value, color=T.muted, linewidth=px(2.5), linestyle=dash, zorder=2)
        if text:
            ax.annotate(text, (value, 1), xycoords=("data", "axes fraction"),
                        xytext=(px(12 if side == "right" else -12), 0), textcoords="offset points",
                        ha="left" if side == "right" else "right", va="top", color=T.muted, size=px(TYPE.note))


def legend(ax, *args, where: str = "above", **kw):
    """A frameless legend in one row above the plot (or `where="right"`); text in text ink."""
    if where == "above":
        opts = dict(loc="lower left", bbox_to_anchor=(0, 1.02), ncols=kw.pop("ncols", 6))
    else:
        opts = dict(loc="upper left", bbox_to_anchor=(1.02, 1), ncols=1)
    opts.update(kw)
    return ax.legend(*args, **opts)


def hero(ax, value: str, caption: str, *, color=None, y: float = 1.0):
    """A headline number with its caption, drawn in an axes' coordinate space (0–1)."""
    ax.text(0, y, value, transform=ax.transAxes, ha="left", va="top", size=px(TYPE.hero), weight=500,
            color=color or T.text)
    ax.text(0, y - px(TYPE.hero) * 1.22 / (ax.bbox.height * 72 / DPI), caption, transform=ax.transAxes,
            ha="left", va="top", size=px(TYPE.label), color=T.muted)


def _luminance(color) -> float:
    def lin(c):
        return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
    r, g, b = (lin(c) for c in to_rgb(color))
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def contrast(a, b) -> float:
    """WCAG contrast ratio between two colours."""
    la, lb = sorted((_luminance(a), _luminance(b)), reverse=True)
    return (la + 0.05) / (lb + 0.05)


def audit(fig) -> list[str]:
    """Check the rendered figure: text size, text contrast, collisions, overflow, fonts.

    Returns a list of problems; an empty list means the mechanical checks pass.
    It cannot judge whether the figure is honest or clear. Look at it.
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    width, height = fig.canvas.get_width_height()
    problems, boxes = [], []
    unused = set()  # tick labels Matplotlib keeps for ticks outside the view; they are never drawn
    for ax in fig.axes:
        for axis_ in (ax.xaxis, ax.yaxis):
            low, high = sorted(axis_.get_view_interval())
            pad = (high - low) * 1e-9
            for tick in axis_.get_major_ticks() + axis_.get_minor_ticks():
                if not low - pad <= tick.get_loc() <= high + pad:
                    unused.update((id(tick.label1), id(tick.label2)))
    if not getattr(T, "fonts_ok", True):
        problems.append("brand fonts missing: this render used fallback fonts")
    for text in fig.findobj(Text):
        string = text.get_text().strip()
        if not string or not text.get_visible() or id(text) in unused:
            continue
        box = text.get_window_extent(renderer)
        if box.width < 1 or box.height < 1:
            continue
        shown = string.replace("\n", " ")[:40]
        size = text.get_fontsize() * DPI / 72
        if size < TYPE.minimum - 0.5:
            problems.append(f"text below {TYPE.minimum}px ({size:.0f}px): '{shown}'")
        ratio = contrast(text.get_color(), T.ground)
        if ratio < 4.5:
            problems.append(f"text contrast {ratio:.1f}:1 is below 4.5:1: '{shown}'")
        if box.x0 < 0 or box.y0 < 0 or box.x1 > width or box.y1 > height:
            problems.append(f"text runs off the canvas: '{shown}'")
        boxes.append((box, shown))
    for i, (a, name_a) in enumerate(boxes):
        for b, name_b in boxes[i + 1:]:
            if min(a.x1, b.x1) - max(a.x0, b.x0) > 2 and min(a.y1, b.y1) - max(a.y0, b.y0) > 2:
                problems.append(f"text collides: '{name_a}' and '{name_b}'")
    return problems


def _say(message: str) -> None:
    try:
        print(message)
    except UnicodeEncodeError:  # a console that cannot show the text of a label
        print(message.encode("ascii", "replace").decode())


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(fig, stem, *, title: str, alt: str, caption: str | None = None, inputs=(),
         formats=("png", "svg"), strict: bool = True) -> dict:
    """Audit, then write the image files and a manifest beside them.

    stem     output path without extension, e.g. "figures/eligibility"
    title    short figure title for file metadata
    alt      alt text: what the figure shows and the numbers that matter
    inputs   the data files the figure was drawn from; their hashes go in the manifest
    strict   raise if the audit finds a problem (set False only while drafting)
    """
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    problems = audit(fig)
    for problem in problems:
        _say("lixfig audit: " + problem)
    if problems and strict:
        raise RuntimeError(f"{len(problems)} audit problem(s); fix them or pass strict=False while drafting")
    written = {}
    for kind in formats:
        path = stem.with_suffix("." + kind)
        if kind == "png":
            fig.savefig(path, dpi=DPI, metadata={"Title": title, "Description": alt, "Software": "Matplotlib"})
        elif kind == "svg":
            with mpl.rc_context({"svg.hashsalt": stem.name}):
                fig.savefig(path, metadata={"Date": None, "Title": title, "Description": alt,
                                            "Creator": "Matplotlib"})
            path.write_bytes(("\n".join(line.rstrip() for line in
                                        path.read_text(encoding="utf-8").splitlines()) + "\n").encode())
        elif kind == "pdf":
            fig.savefig(path, metadata={"Title": title, "Subject": alt, "CreationDate": None, "ModDate": None})
        else:
            raise ValueError(f"unsupported format: {kind}")
        written[kind] = path
    width, height = fig.canvas.get_width_height()
    manifest = {
        "title": title, "alt": alt, "caption": caption,
        "width": width, "height": height, "theme": getattr(fig, "lx", SimpleNamespace(theme=T.name)).theme,
        "files": {path.name: _sha256(path) for path in written.values()},
        "inputs": {Path(p).name: _sha256(Path(p)) for p in inputs},
        "audit": problems,
        "environment": {"python": platform.python_version(), "matplotlib": mpl.__version__},
    }
    stem.with_suffix(".json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n",
                                         encoding="utf-8")
    return written


def preview(png, width: int = 560) -> Path:
    """Write a feed-width copy (`<name>.feed.png`) for the small-size reading test. Do not publish it."""
    from PIL import Image
    png = Path(png)
    image = Image.open(png)
    out = png.with_suffix(".feed.png")
    image.resize((width, round(image.height * width / image.width)), Image.LANCZOS).save(out)
    return out
