"""
Canonical PNG names for the figures that live in the PowerPoint deck.

INPUT
  A folder of per-slide PNGs, as PowerPoint writes with "Save as Pictures".
  Default: slides/, which holds the slides used plus Figure_1_final.png.

OUTPUT, into EDITS_ONLY/figures_v2/ beside the built figures
  Figure_1.png                 slides/Figure_1_final.png
  Supplementary_Figure_1.png   slide 2
  Supplementary_Figure_2.png   slide 5
  Supplementary_Figure_3.png   slide 4
  Supplementary_Figure_4.png   slide 6
  Supplementary_Figure_7.png   slide 8
  each with a _preview.png at one third scale, as the built figures have.

  Supplementary Figures 5 and 6 are built by build_figures_v2.py.

SIZE
  Each slide is trimmed to its content, then scaled to 2126 px wide, which is
  180 mm at 300 dpi, matching every other figure. Heights come out 175-225 mm.
  A 20 px white border is put back so no panel sits on the cut edge.

Run:  py export_slide_figures.py ["<slide export folder>"]
"""
import os
import sys

from PIL import Image, ImageChops

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT_DIR = os.path.join(REPO, "EDITS_ONLY", "figures_v2")
DEFAULT_SRC = os.path.join(HERE, "slides")

CANVAS_W = 2126          # 180 mm at 300 dpi
MARGIN = 20

# Figure name <- slide number. A file listed here is used instead of the slide.
OVERRIDES = {"Figure_1": os.path.join(HERE, "slides", "Figure_1_final.png")}

SLIDES = [("Figure_1", 1),
          ("Supplementary_Figure_1", 2),
          ("Supplementary_Figure_2", 5),
          ("Supplementary_Figure_3", 4),
          ("Supplementary_Figure_4", 6),
          ("Supplementary_Figure_7", 8)]


def trimmed(path):
    """The slide with its white margin removed."""
    im = Image.open(path).convert("RGB")
    box = ImageChops.difference(im, Image.new("RGB", im.size, (255, 255, 255))
                                ).getbbox()
    return im.crop(box) if box else im


def export(path, name):
    im = trimmed(path)
    inner = CANVAS_W - 2 * MARGIN
    im = im.resize((inner, round(im.height * inner / im.width)), Image.LANCZOS)
    page = Image.new("RGB", (CANVAS_W, im.height + 2 * MARGIN), (255, 255, 255))
    page.paste(im, (MARGIN, MARGIN))

    out = os.path.join(OUT_DIR, name + ".png")
    page.save(out, dpi=(300, 300))
    page.resize((page.width // 3, page.height // 3), Image.LANCZOS).save(
        os.path.join(OUT_DIR, name + "_preview.png"))
    print("  %-28s %d x %d px  (180 x %.0f mm)"
          % (name + ".png", page.width, page.height,
             page.height / 300 * 25.4))


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_SRC
    print("slides from %s" % src)
    for name, n in SLIDES:
        path = OVERRIDES.get(name, "")
        if path and os.path.exists(path):
            print("  (from %s)" % os.path.basename(path))
        else:
            path = os.path.join(src, "Slide%d.PNG" % n)
        if not os.path.exists(path):
            print("  MISSING  %s  (for %s)" % (os.path.basename(path), name))
            continue
        export(path, name)
    print("\ninto %s" % OUT_DIR)


if __name__ == "__main__":
    main()
