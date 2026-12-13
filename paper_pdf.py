"""Typeset Manuscript.md on US Letter. Requires Matplotlib, Pillow and pdftotext."""

import os, subprocess, tempfile
from pathlib import Path

cache = tempfile.TemporaryDirectory()
os.environ.update(MPLCONFIGDIR=cache.name, MPLBACKEND="Agg")
from matplotlib import pyplot as plt, rcParams
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
from PIL import Image

rcParams.update({"pdf.fonttype": 42, "text.parse_math": False, "pdf.compression": 9})
ink = "#112F45"
teal = "#00776F"
grey = "#496377"
pale = "#EEF4F6"
W, H = 612, 792
left = 41
span = W - 2 * left


def box(x, y, w, h, c):
    fig.add_artist(
        Rectangle((x / W, 1 - (y + h) / H), w / W, h / H, fc=c, ec="none", zorder=-1)
    )


def put(x, y, t, z, c=ink, b=False, f="DejaVu Sans", **kw):
    fig.text(
        x / W,
        1 - y / H,
        t,
        va="top",
        fontsize=z,
        color=c,
        family=f,
        weight="bold" if b else "normal",
        **kw,
    )


def width(t, z, b=False, f="DejaVu Sans"):
    return ren.get_text_width_height_descent(
        t, FontProperties(family=f, size=z, weight="bold" if b else "normal"), False
    )[0]


def para(t, z, b=False, c=ink, f="DejaVu Serif", gap=10, url=None):
    global y
    line = ""
    for w in t.split() + [None]:
        t = (line + " " + (w or "")).strip()
        if w and width(t, z, b, f) < span - 4:
            line = t
        else:
            assert line and width(line, z, b, f) < span
            put(left, y, line, z, c, b, f, url=url)
            y += z * 1.38
            line = w
    y += gap


def table(t):
    global y
    rows = [[c.strip() for c in ln.strip("|").split("|")] for ln in t.splitlines()]
    del rows[1]
    z = 9.1
    while True:
        ws = [
            max(width(s, z, i == 0) for i, s in enumerate(col))
            for col in zip(*rows, strict=True)
        ]
        if sum(ws) + len(ws) * 10 < span:
            break
        z -= 0.1
    assert z >= 7.2, z
    gap = (span - sum(ws)) / len(ws)
    for j, row in enumerate(rows):
        if not j or j % 2 == 0:
            box(left, y, span, 18, pale if j else ink)
        x = left + gap / 2
        for w, s in zip(ws, row):
            put(x, y + (18 - z) / 2, s, z, ink if j else "white", not j)
            x += gap + w
        y += 18
    y += 11


def render(t):
    global y
    if t.startswith("# "):
        for part in t[2:].replace(" near Gaia", " near|Gaia").split("|"):
            para(part, 22, True, ink, "DejaVu Sans", 1)
        y += 6
    elif t.startswith("## "):
        para(t[3:], 17, True, ink, "DejaVu Sans", 11)
    elif t.startswith("### "):
        para(t[4:], 12, True, teal, "DejaVu Sans", 5)
    elif t.startswith("Ronak"):
        para(t, 11, True, teal, "DejaVu Sans", 16)
    elif t.startswith("|"):
        table(t)
    elif t.startswith("!["):
        im = Image.open(t.split("](")[1][:-1])
        h = span * im.height / im.width
        ax = fig.add_axes([left / W, 1 - (y + h) / H, span / W, h / H])
        ax.imshow(im, interpolation="none")
        ax.axis("off")
        y += h + 7
    elif t.startswith("Figure "):
        para(t, 9, False, grey, "DejaVu Sans", 14)
    elif t.startswith("- ["):
        s, url = t[3:-1].split("](")
        para(s, 9.6, False, teal, "DejaVu Sans", 3, url)
    else:
        para(t, size)


pages = Path("Manuscript.md").read_text().strip().split("\n\n---\n\n")
with PdfPages(
    "Manuscript.pdf",
    metadata={
        "Title": pages[0].splitlines()[0][2:],
        "Author": "Ronak Patel · Avon Labs",
        "CreationDate": None,
    },
) as pdf:
    for i, page in enumerate(pages, 1):
        fig = plt.figure(figsize=(8.5, 11), dpi=72)
        ren = fig.canvas.get_renderer()
        box(left, 38, span, 1.1, teal)
        box(left, 749, span, 0.75, grey)
        put(left, 21, "AVON LABS     /     OBSERVATIONAL ASTRONOMY", 8.1, teal, True)
        put(W - left, 21, "GAIA DR3     +     ALLWISE", 8.1, grey, True, ha="right")
        put(left, 760, "R. PATEL     /     MID-INFRARED LOCALIZATION", 8, grey, True)
        put(
            W - left,
            760,
            f"{i:02d}    /    {len(pages):02d}",
            8,
            teal,
            True,
            ha="right",
        )
        for size in [11.2, 11, 10.8, 10.6, 10.4, 10.2, 10, 9.8, 9.6]:
            y = 55
            nt = len(fig.texts)
            na = len(fig.artists)
            for block in page.split("\n\n"):
                render(block)
            if y < 751:
                break
            for t in list(fig.texts)[nt:] + list(fig.artists)[na:] + list(fig.axes):
                t.remove()
        print("Page", i, "body", size, "bottom", round(y))
        assert y < 751
        pdf.savefig(fig, dpi=285)
        plt.close(fig)


def guard():
    text = subprocess.check_output(["pdftotext", "Manuscript.pdf", "-"]).decode()
    assert text.count("*") == 0
    assert text.count("\f") == len(pages)
    print(f"PDF pages {len(pages)}, literal asterisks 0")


guard()
