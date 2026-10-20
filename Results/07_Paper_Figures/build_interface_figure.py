"""
The deployed system, as a workflow figure, from interface screenshots.

WHY PYTHON AND NOT ggplot
  This composes raster screenshots, crops them and letters them. There is no data
  being plotted, so the house R toolchain buys nothing here and precise cropping is
  much easier with PIL.

WHAT IT BUILDS
  A  entry point on the gene page: the AI route is a SEPARATE, BETA-labelled button
     beside the existing one, and published comments carry an "AI-assisted" badge
     that also records whether the author edited them.
  B  source by PubMed identifier, including the duplicate guard that fires when a
     comment already exists for that gene and paper.
  C  source by PDF upload, the route used by 19 of the 37 comments, with the
     in-browser extraction notice.
  D  review and publish: the generated draft is editable, "Restore original" is
     available, and publishing is gated behind an explicit confirmation tick.
  E  the published comment, carrying the AI-assisted badge, the provenance
     statement and a "Show edits to AI-generated text" control.

  Panel D is cropped to its head and its foot with an elision band between, because
  the full review screen is 1,652 px tall and most of it is body text that is
  unreadable at figure scale anyway. The two parts that carry the argument are the
  editable draft at the top and the confirmation gate at the bottom.

  The worked example is ASAF1 (TGGT1_212780), which is deliberate: this is one of the
  two comments where the author replaced the generated headline with the pipeline's
  own recommended product description, so panels D and E show the generated headline
  and the posted one, in situ.

Run:  py build_interface_figure.py
"""
import os

from PIL import Image, ImageDraw, ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))
ASSETS = os.path.join(HERE, "assets")
OUT_DIR = os.path.join(HERE, "figures")
os.makedirs(OUT_DIR, exist_ok=True)

# 180 mm at 300 dpi, the Bioinformatics full column width.
CANVAS_W = 2126
MARGIN = 40
GAP = 34
PANEL_GAP = 46

INK = (26, 26, 26)
MUTED = (90, 90, 90)
ACCENT = (0, 114, 178)        # Okabe-Ito blue, matches the data figures
RULE = (210, 210, 210)

FONTS = "C:/Windows/Fonts/"


def font(name, size):
    for cand in (name, "arial.ttf", "DejaVuSans.ttf"):
        try:
            return ImageFont.truetype(os.path.join(FONTS, cand), size)
        except OSError:
            continue
    return ImageFont.load_default()


F_TAG = font("arialbd.ttf", 54)      # panel letter
F_HEAD = font("arialbd.ttf", 38)     # panel heading
F_BODY = font("arial.ttf", 32)       # panel caption
F_NOTE = font("ariali.ttf", 28)      # elision note


def load(name):
    return Image.open(os.path.join(ASSETS, name)).convert("RGB")


def scaled(img, width):
    w, h = img.size
    return img.resize((width, max(1, round(h * width / w))), Image.LANCZOS)


def framed(img):
    """Thin border so a screenshot on white does not bleed into the page."""
    out = Image.new("RGB", (img.width + 2, img.height + 2), RULE)
    out.paste(img, (1, 1))
    return out


def crop_box(img, x0=0.0, x1=1.0, y0=0.0, y1=1.0):
    """Crop by fractions of width and height."""
    w, h = img.size
    return img.crop((int(w * x0), int(h * y0), int(w * x1), int(h * y1)))


def crop_top(img, frac):
    """Keep the top fraction of a screenshot."""
    w, h = img.size
    return img.crop((0, 0, w, int(h * frac)))


def elide(img, head_frac, foot_frac, band=26, head_from=0.0):
    """Keep a slice of the top and the bottom of a tall screenshot, gap between."""
    w, h = img.size
    head = img.crop((0, int(h * head_from), w, int(h * head_frac)))
    foot = img.crop((0, int(h * (1 - foot_frac)), w, h))
    out = Image.new("RGB", (w, head.height + band + foot.height), "white")
    out.paste(head, (0, 0))
    out.paste(foot, (0, head.height + band))
    d = ImageDraw.Draw(out)
    y = head.height + band // 2
    for x in range(0, w, 26):                      # dashed elision rule
        d.line([(x, y), (x + 13, y)], fill=RULE, width=3)
    return out


def wrap(draw, text, fnt, width):
    words, lines, cur = text.split(), [], ""
    for word in words:
        trial = (cur + " " + word).strip()
        if draw.textlength(trial, font=fnt) <= width:
            cur = trial
        else:
            lines.append(cur)
            cur = word
    if cur:
        lines.append(cur)
    return lines


class Canvas:
    """Draws onto an oversized sheet and crops to content at the end."""

    def __init__(self, width, height=12000):
        self.img = Image.new("RGB", (width, height), "white")
        self.d = ImageDraw.Draw(self.img)
        self.y = MARGIN

    def caption(self, x, width, tag, head, body=None):
        """
        Panel letter and a short heading. `body` is accepted and ignored: the
        explanatory text belongs in the figure legend, not drawn on the figure.
        """
        y0 = self.y
        self.d.text((x, y0), tag, font=F_TAG, fill=INK)
        self.d.text((x + 62, y0 + 6), head, font=F_HEAD, fill=INK)
        return 62

    def panel(self, x, width, tag, head, body, img):
        used = self.caption(x, width, tag, head, body)
        pic = framed(scaled(img, width))
        self.img.paste(pic, (x, self.y + used + 14))
        return used + 14 + pic.height

    def save(self, path, bottom):
        self.img.crop((0, 0, self.img.width, bottom + MARGIN)).save(path, dpi=(300, 300))


def main():
    c = Canvas(CANVAS_W)
    inner = CANVAS_W - 2 * MARGIN
    half = (inner - PANEL_GAP) // 2

    # ---- A, full width -----------------------------------------------------
    h = c.panel(MARGIN, inner, "A", "Entry point on the gene page",
                "The AI route is a separate, BETA-labelled button beside the existing one. "
                "Published comments carry an AI-assisted badge that also states whether the "
                "author edited the draft.",
                load("UserComments_pt1.png"))
    c.y += h + PANEL_GAP

    # ---- B and C, side by side --------------------------------------------
    top = c.y
    hb = c.panel(MARGIN, half, "B", "Source: PubMed identifier",
                 "The publication is resolved and shown back to the user. A guard fires where "
                 "an AI-assisted comment already exists for that gene and paper, and generating "
                 "another needs an explicit tick.",
                 load("UserComments_pt2_1_2.png"))
    c.y = top
    hc = c.panel(MARGIN + half + PANEL_GAP, half, "C", "Source: PDF upload",
                 "Used for 19 of the 37 comments posted to date, reaching literature outside "
                 "the open-access subset. The PDF is parsed in the browser and only extracted "
                 "text is sent on.",
                 load("UserComments_pt2_2.png"))
    c.y = top + max(hb, hc) + PANEL_GAP

    # ---- D, full width ------------------------------------------------------
    # Cropped hard. At half width this panel was unreadable, because most of the
    # review screen is a large body-text box that carries nothing at figure scale.
    # What matters is the editable headline at the top and the confirmation gate at
    # the bottom, so the body between them is elided.
    # Cropped to the left third as well as vertically. The review form's controls
    # all sit on the left; the right two thirds is empty form background, and
    # keeping it shrank everything that matters to an unreadable size.
    d_img = elide(crop_box(load("UserComments_pt3.png"), x1=0.34),
                  head_from=0.158, head_frac=0.226, foot_frac=0.075)
    # Three-quarter width: at full width this panel is legible but makes the figure
    # taller than a page.
    h = c.panel(MARGIN, int(inner * 0.75), "D", "Review and publish",
                "The draft is fully editable, the original can be restored, and publication is "
                "gated behind an explicit confirmation. Nothing reaches the database without a "
                "human agreeing to it. The publication table and the body of the draft are elided.",
                d_img)
    c.y += h + PANEL_GAP

    # ---- E and F, side by side ---------------------------------------------
    # The lower part of this screenshot repeats the publication table already shown
    # in panel B, so it is cut.
    top = c.y
    he = c.panel(MARGIN, half, "E", "The published comment",
                 "Carries the AI-assisted badge, a statement of how it was generated, and a "
                 "control that shows the author's edits against the AI text.",
                 crop_top(load("UserComments_pt4.png"), 0.655))

    c.y = top
    fx = MARGIN + half + PANEL_GAP
    used = c.caption(fx, half, "F", "First 50 days in production",
                     "Every comment generated with the tool and posted since release, "
                     "21 August 2026.")
    y = top + used + 18
    stats = [("37", "comments, by 18 users, on 34 genes"),
             ("20", "posted exactly as generated"),
             ("19", "generated from an uploaded PDF, reaching literature outside the "
                    "open-access subset"),
             ("0", "median characters added where the draft was edited: editing is "
                   "trimming, not rewriting")]
    for big, rest in stats:
        c.d.text((fx + 62, y), big, font=F_TAG, fill=ACCENT)
        tx = fx + 62 + int(c.d.textlength(big, font=F_TAG)) + 18
        ly = y + 12
        for line in wrap(c.d, rest, F_BODY, half - (tx - fx) - 10):
            c.d.text((tx, ly), line, font=F_BODY, fill=INK)
            ly += 40
        y = max(y + 62, ly + 16)
    for i, line in enumerate(
            ["Concentrated among a few users, and the period overlaps an annual",
             "comment campaign: early use, not a representative sample."]):
        c.d.text((fx + 62, y + 6 + i * 34), line, font=F_NOTE, fill=MUTED)

    bottom = top + max(he, y + 80 - top)

    out = os.path.join(OUT_DIR, "Figure_interface.png")
    c.save(out, bottom)
    w, h = Image.open(out).size
    print("wrote %s  (%d x %d px, %.0f x %.0f mm at 300 dpi)"
          % (out, w, h, w / 300 * 25.4, h / 300 * 25.4))
    print("worked example: ASAF1 / TGGT1_212780, PMID 41315181")
    print("  D shows the GENERATED headline, E the POSTED one: the author replaced it")
    print("  with the pipeline's own recommended product description.")


def figure4b():
    """
    Main-text Figure 4B: the published comment, full width.

    An earlier version put the review screen beside it at half width, where it was
    too small to read anything. One legible panel beats two illegible ones, and the
    review gate is covered by the legend and by the supplementary walkthrough.
    No text is drawn on the panel.
    """
    img = framed(scaled(crop_top(load("UserComments_pt4.png"), 0.655),
                        CANVAS_W - 2 * MARGIN))
    out_img = Image.new("RGB", (CANVAS_W, img.height + 2 * MARGIN), "white")
    out_img.paste(img, (MARGIN, MARGIN))
    out = os.path.join(ASSETS, "user_interface.png")
    out_img.save(out, dpi=(300, 300))
    print("wrote %s  (%d x %d px)" % (out, out_img.width, out_img.height))


if __name__ == "__main__":
    main()
    figure4b()
