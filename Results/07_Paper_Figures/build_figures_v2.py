"""
Assemble the v2 main figures and Supplementary Figures 2E-F, 5 and 6.

HOUSE RULES APPLIED HERE
  * panel letter only, drawn by this script; plot panels carry their own short
    title with the letter already in it, screenshots carry nothing
  * no explanatory text, annotations or call-outs inside any panel
  * every panel in a figure is the same width with the same border

WHAT IS NOT BUILT HERE
  Figure 1 and Supplementary Figures 1-4 and 7 are PowerPoint slides. They need the
  edits listed in the plan made in the deck and re-exported; nothing in this
  repository can generate them.

AUTHOR NAME REDACTION
  The interface screenshots show a named contributor and their affiliation. The
  plan asks for consent or redaction; this script redacts by default, which is
  the safe default to hand to an editor. The coordinates were measured on the
  supplied screenshots, so they must be rechecked if the screenshots are retaken.
  The date and the AI-assisted badge are deliberately left visible: both carry
  information the legend relies on.

Run:  py build_figures_v2.py
"""
import os

from PIL import Image, ImageDraw, ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))
ASSETS = os.path.join(HERE, "assets")
PANELS = os.path.join(HERE, "panels_v2")
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT_DIR = os.path.join(REPO, "EDITS_ONLY", "figures_v2")
os.makedirs(OUT_DIR, exist_ok=True)

CANVAS_W = 2126          # 180 mm at 300 dpi
MARGIN = 36
GAP = 40
TAG_STRIP = 62

INK = (26, 26, 26)
RULE = (205, 205, 205)
REDACT_FILL = (228, 228, 228)
REDACT_INK = (110, 110, 110)

FONTS = "C:/Windows/Fonts/"


def font(name, size):
    for cand in (name, "arial.ttf", "DejaVuSans.ttf"):
        try:
            return ImageFont.truetype(os.path.join(FONTS, cand), size)
        except OSError:
            continue
    return ImageFont.load_default()


F_TAG = font("arialbd.ttf", 52)
F_KEY = font("arial.ttf", 30)
F_REDACT = font("ariali.ttf", 22)

# (left, top, right, bottom) in source pixels, measured on the supplied files.
REDACTIONS = {
    "UserComments_pt1.png": [(872, 262, 1095, 311)],
    "UserComments_pt4.png": [(46, 351, 552, 379)],
}


def load(name, redact=True):
    # Flatten any alpha onto WHITE. The PowerPoint exports carry transparency, and
    # a plain .convert("RGB") turns every transparent pixel black, which gave the
    # decision tree a black background.
    raw = Image.open(os.path.join(ASSETS, name))
    if raw.mode in ("RGBA", "LA") or "transparency" in raw.info:
        raw = raw.convert("RGBA")
        img = Image.new("RGB", raw.size, "white")
        img.paste(raw, mask=raw.split()[-1])
    else:
        img = raw.convert("RGB")
    if redact and name in REDACTIONS:
        d = ImageDraw.Draw(img)
        for box in REDACTIONS[name]:
            d.rectangle(box, fill=REDACT_FILL)
            d.text((box[0] + 6, box[1] + (box[3] - box[1]) // 2 - 12),
                   "[name redacted]", font=F_REDACT, fill=REDACT_INK)
    return img


def panel_img(name):
    return Image.open(os.path.join(PANELS, name)).convert("RGB")


def crop_box(img, x0=0.0, x1=1.0, y0=0.0, y1=1.0):
    w, h = img.size
    return img.crop((int(w * x0), int(h * y0), int(w * x1), int(h * y1)))


def elide_x(img, bands, band=22):
    """Keep the given fractional x ranges, dashed rule between each pair.

    The mirror of elide, for splicing unused columns out of a table screenshot.
    """
    w, h = img.size
    slices = [img.crop((int(w * a), 0, int(w * b), h)) for a, b in bands]
    total = sum(sl.width for sl in slices) + band * (len(slices) - 1)
    out = Image.new("RGB", (total, h), "white")
    d = ImageDraw.Draw(out)
    x = 0
    for i, sl in enumerate(slices):
        out.paste(sl, (x, 0))
        x += sl.width
        if i < len(slices) - 1:
            for y in range(0, h, 24):
                d.line([(x + band // 2, y), (x + band // 2, y + 12)],
                       fill=RULE, width=3)
            x += band
    return out


def elide(img, bands, band=22):
    """Keep the given fractional y ranges, dashed rule between each pair.

    bands is a list of (from, to) fractions of the image height, in order; the
    last may end at 1.0. Everything between them is dropped.
    """
    w, h = img.size
    slices = [img.crop((0, int(h * a), w, int(h * b))) for a, b in bands]
    total = sum(sl.height for sl in slices) + band * (len(slices) - 1)
    out = Image.new("RGB", (w, total), "white")
    d = ImageDraw.Draw(out)
    y = 0
    for i, sl in enumerate(slices):
        out.paste(sl, (0, y))
        y += sl.height
        if i < len(slices) - 1:
            for x in range(0, w, 24):
                d.line([(x, y + band // 2), (x + 12, y + band // 2)],
                       fill=RULE, width=3)
            y += band
    return out


def scaled(img, width):
    return img.resize((width, max(1, round(img.height * width / img.width))),
                      Image.LANCZOS)


def framed(img, border=True):
    if not border:
        return img
    out = Image.new("RGB", (img.width + 2, img.height + 2), RULE)
    out.paste(img, (1, 1))
    return out


class Sheet:
    def __init__(self, width=CANVAS_W):
        self.img = Image.new("RGB", (width, 16000), "white")
        self.d = ImageDraw.Draw(self.img)
        self.y = MARGIN
        self.w = width

    def place(self, img, x, width, tag=None, border=False):
        """Returns the height used, including any tag strip."""
        top = self.y
        if tag:
            self.d.text((x, top), tag, font=F_TAG, fill=INK)
            top += TAG_STRIP
        pic = framed(scaled(img, width), border)
        self.img.paste(pic, (x, top))
        return (top - self.y) + pic.height

    def row(self, items, gap=GAP):
        """items: list of (img, tag, border). Equal widths across the row."""
        n = len(items)
        w = (self.w - 2 * MARGIN - gap * (n - 1)) // n
        used = 0
        y0 = self.y
        for i, (img, tag, border) in enumerate(items):
            self.y = y0
            used = max(used, self.place(img, MARGIN + i * (w + gap), w, tag, border))
        self.y = y0 + used + GAP
        return used

    def full(self, img, tag=None, border=False, frac=1.0):
        w = int((self.w - 2 * MARGIN) * frac)
        used = self.place(img, MARGIN, w, tag, border)
        self.y += used + GAP
        return used

    def key(self, entries, swatch=34, pad=26, gap=58):
        """One shared colour key, centred, drawn once beneath a row."""
        widths = [swatch + 10 + self.d.textlength(lab, font=F_KEY)
                  for lab, _ in entries]
        total = sum(widths) + gap * (len(entries) - 1)
        x = (self.w - total) // 2
        y = self.y
        for (lab, col), wdt in zip(entries, widths):
            self.d.rectangle([x, y + 4, x + swatch, y + 4 + swatch], fill=col)
            self.d.text((x + swatch + 10, y), lab, font=F_KEY, fill=INK)
            x += wdt + gap
        self.y += swatch + pad
        return swatch + pad

    def save(self, name):
        out = os.path.join(OUT_DIR, name)
        self.img.crop((0, 0, self.w, self.y - GAP + MARGIN)).save(out, dpi=(300, 300))
        im = Image.open(out)
        im.resize((im.width // 3, im.height // 3), Image.LANCZOS).save(
            out.replace(".png", "_preview.png"))
        print("  %-26s %d x %d px  (180 x %.0f mm)"
              % (name, im.width, im.height, im.height / 300 * 25.4))


# --------------------------------------------------------------------------- #
#  FIGURE 2   development and calibration                                      #
#  A|B, C|D, then the decision tree. Panel letters are already in the plot
#  titles, so no tag is drawn over them; the tree gets one.
# --------------------------------------------------------------------------- #
def figure2():
    s = Sheet()
    s.row([(panel_img("p2a_match_rate.png"), None, False),
           (panel_img("p2b_biomedbert.png"), None, False)])
    s.row([(panel_img("p2c_levenshtein.png"), None, False),
           (panel_img("p2d_grade_dev.png"), None, False)])
    # decision_tree_v2: the BioMedBERT interval is 0.86-0.98, the exact-excluded
    # fit. Exact matches are Gold by rule and never reach either gate, so the
    # thresholds are reported from the fit that excludes them; the all-96 fit
    # gives 0.88-1.00. The Levenshtein interval, 0.42-0.56, is identical in both
    # fits. Both are hardcoded, so a refit does not update them: check them
    # against decision_tree_thresholds_exact_excluded.csv after any refit.
    s.full(decision_tree(), tag="E")
    s.save("Figure_2.png")


# --------------------------------------------------------------------------- #
#  FIGURE 3   large-scale validation                                           #
# --------------------------------------------------------------------------- #
def figure3():
    s = Sheet()
    s.row([(panel_img("p3a_tier_genus.png"), None, False),
           (panel_img("p3b_grade_bronze.png"), None, False)])
    s.row([(panel_img("p3c_specificity.png"), None, False),
           (panel_img("p3d_failure_type.png"), None, False)])
    s.save("Figure_3.png")


# --------------------------------------------------------------------------- #
#  FIGURE 4   user comments and deployment                                     #
#  A is a plot with no title, so it takes a drawn tag like the screenshots.
# --------------------------------------------------------------------------- #
# The middle band is the AI-suggested product descriptions, so the panel shows
# the description inside the comment body that panel D then carries as its
# headline. Its end is set to land between text lines, not through one.
# Kept for the component export; the figure itself now redraws this panel.
REVIEW_BANDS = [(0.158, 0.226), (0.408, 0.514), (0.925, 1.0)]

# Panel B: the two columns that carry nothing for the figure, Status and
# # Uploaded Files, are spliced out; the fractions are the column rules measured
# on UserComments_pt1.png. The first band runs past the # Related Genes column
# rule because the Add AI-assisted comment control overhangs it, and the control
# is the point of the panel.
B_CROP = dict(y0=0.245, y1=0.866)
B_BANDS = [(0.015, 0.440), (0.646, 0.988)]
# The control itself, in source pixels, measured on the file. It is outlined in
# the figure because nothing else distinguishes the one new button on a page of
# existing ones. That is an annotation, which the house rules otherwise keep off
# the panels; it is here because the panel makes no point without it.
B_BUTTON = (241, 114, 582, 164)
# Running the band past the column rule at x = 562 also drags in the left sliver
# of the Status column, which then reads as a stray cell. Blanked below the
# header rule, so the table ends at its own rule and the button stays whole.
B_MASK = (563, 178, 590, 411)
HILITE = (213, 94, 0)            # Okabe-Ito vermillion, not an interface colour


def gene_page(redact=True):
    img = load("UserComments_pt1.png", redact=redact)
    ImageDraw.Draw(img).rectangle(B_MASK, fill="white")
    return highlight(elide_x(crop_box(img, **B_CROP), B_BANDS), B_BUTTON,
                     int(1332 * B_BANDS[0][0]), int(411 * B_CROP["y0"]))


def highlight(img, box, x_off, y_off):
    d = ImageDraw.Draw(img)
    d.rounded_rectangle([box[0] - x_off, box[1] - y_off,
                         box[2] - x_off, box[3] - y_off],
                        radius=10, outline=HILITE, width=6)
    return img

# --------------------------------------------------------------------------- #
#  PANEL 4C, REDRAWN                                                           #
#  The screenshot of the review screen is a 2,417 px capture whose body text is
#  about 15 px tall. At 180 mm that prints at roughly 4 pt, and upscaling a
#  15 px glyph only blurs it, so no crop of it can be made readable. This draws
#  the same screen from the comment record itself (comment 100307723), with the
#  text set at 9 pt.
#
#  It is deliberately a diagram, not an imitation: no browser chrome, no logos,
#  no interface styling beyond the boxes needed to show which parts are fields
#  and which are controls. The authentic capture stays beside it in
#  figure_components as Fig4C_screenshot.png, and the legend must say the panel
#  is redrawn. Dashed rules mark omitted content, the same convention the rest
#  of the figure uses.
# --------------------------------------------------------------------------- #
PT = 300 / 72.0                      # points to pixels at 300 dpi
GREY = (110, 110, 110)
CODE_INK = (0, 114, 178)             # Okabe-Ito blue

F_C_HEAD = font("arialbd.ttf", round(10.5 * PT))
F_C_LAB = font("arialbd.ttf", round(8.5 * PT))
F_C_BODY = font("arial.ttf", round(9 * PT))
F_C_BOLD = font("arialbd.ttf", round(9 * PT))
F_C_SMALL = font("arial.ttf", round(8 * PT))


# --------------------------------------------------------------------------- #
#  PANEL 2E, THE DECISION TREE, REDRAWN                                        #
#  Was a PowerPoint export (assets/decision_tree_v2.png, kept as provenance).
#  Drawn here instead because three labels on it had to change and editing text
#  inside a raster export is not a thing this repository can do:
#    * the Bronze leaf read "(<= Acceptable)" and now reads "(below Good)", the
#      wording the Methods use for the tier-to-grade mapping
#    * the gates read 0.55 and 0.92, which are the deployed thresholds rounded.
#      The rounding has already caused one inconsistency in the main text, so
#      the panel now carries the thresholds themselves
#  The confidence intervals are unchanged and are the decision_tree_thresholds
#  .csv fit, the file of record. Geometry and colours follow the original.
# --------------------------------------------------------------------------- #
TREE_FILL = (252, 228, 182)
TIER_FILL = {"BRONZE": (176, 141, 87), "SILVER": (127, 140, 141),
             "GOLD": (212, 175, 55)}
THRESH_LEV, THRESH_BERT = "0.549", "0.917"

F_T_Q = font("arialbd.ttf", round(11 * PT))
F_T_CI = font("arial.ttf", round(9.5 * PT))
F_T_LEAF = font("arialbd.ttf", round(12 * PT))
F_T_EDGE = font("arialbi.ttf", round(10 * PT))


def _centre(d, xy, text, fnt, fill):
    d.text(xy, text, font=fnt, fill=fill, anchor="mm")


def _diamond(d, cx, cy, hw, hh, question, ci):
    d.polygon([(cx, cy - hh), (cx + hw, cy), (cx, cy + hh), (cx - hw, cy)],
              fill=TREE_FILL, outline=INK, width=9)
    _centre(d, (cx, cy - 22), question, F_T_Q, INK)
    _centre(d, (cx, cy + 34), ci, F_T_CI, INK)


def _leaf(d, box, label):
    d.rounded_rectangle(box, radius=18, fill=TIER_FILL[label.split()[0]],
                        outline=INK, width=9)
    _centre(d, ((box[0] + box[2]) // 2, (box[1] + box[3]) // 2 - 2), label,
            F_T_LEAF, (255, 255, 255))


def _arrow(d, start, end, label, lab_xy):
    dx, dy = end[0] - start[0], end[1] - start[1]
    n = max((dx * dx + dy * dy) ** 0.5, 1)
    ux, uy = dx / n, dy / n
    back = (end[0] - ux * 46, end[1] - uy * 46)
    d.line([start, back], fill=INK, width=11)
    d.polygon([end, (back[0] - uy * 24, back[1] + ux * 24),
               (back[0] + uy * 24, back[1] - ux * 24)], fill=INK)
    _centre(d, lab_xy, label, F_T_EDGE, INK)


def decision_tree(width=CANVAS_W - 2 * MARGIN):
    img = Image.new("RGB", (width, 700), "white")
    d = ImageDraw.Draw(img)

    _diamond(d, 900, 160, 500, 150, "Levenshtein ≥ %s ?" % THRESH_LEV,
             "(95% CI 0.42–0.56)")
    _diamond(d, 1500, 390, 520, 150, "BioMedBERT ≥ %s ?" % THRESH_BERT,
             "(95% CI 0.86–0.98)")
    _leaf(d, (20, 270, 700, 390), "BRONZE (below Good)")
    _leaf(d, (560, 500, 1240, 620), "SILVER (Good)")
    _leaf(d, (1340, 560, 2020, 680), "GOLD (Excellent)")

    _arrow(d, (590, 235), (470, 266), "no", (505, 205))
    _arrow(d, (1215, 235), (1330, 290), "yes", (1300, 212))
    _arrow(d, (1160, 462), (1030, 496), "no", (1070, 432))
    _arrow(d, (1835, 468), (1930, 556), "yes", (1935, 470))

    return img.crop((0, 0, width, 700))

REVIEW_GENE = "TGGT1_212780"
REVIEW_SOURCE = "PMID 41315181   Li et al.   Nat Commun 2025;16:10149"
REVIEW_HEADLINE = ("ASAF1 is an essential scaffold for apical polar ring assembly "
                   "and daughter cell formation in T. gondii")
REVIEW_PDS = [("APR scaffold assembly factor ASAF1", "IDA; IMP"),
              ("Apical polar ring microtubule-organising centre assembly factor, "
               "putative", "IMP"),
              ("Coiled-coil containing protein, conserved", "ISM; IDA")]
REVIEW_JUSTIFICATION = (
    "The author-provided name ASAF1 (APR scaffold assembly factor 1) is directly "
    "supported by experimental evidence: localisation to the apical polar ring was "
    "demonstrated by STED and expansion microscopy (IDA), and conditional knockout "
    "causing complete failure of daughter cell formation and loss of ordered "
    "conoid complex assembly was shown by mutant phenotype analysis (IMP).")
REVIEW_CONFIRM = "I have reviewed this content and it is appropriate for public release."


def _wrap(d, text, fnt, width):
    out, line = [], ""
    for word in text.split():
        trial = (line + " " + word).strip()
        if d.textlength(trial, font=fnt) <= width or not line:
            line = trial
        else:
            out.append(line)
            line = word
    return out + [line] if line else out


def _dashes(d, x0, x1, y):
    for x in range(int(x0), int(x1), 24):
        d.line([(x, y), (x + 12, y)], fill=RULE, width=3)


def review_card(width=CANVAS_W - 2 * MARGIN):
    """The review-and-publish screen, redrawn at a legible size."""
    img = Image.new("RGB", (width, 4000), "white")
    d = ImageDraw.Draw(img)
    pad, lab_w = 22, 460
    x_lab, x_val = pad, pad + lab_w
    val_w = width - x_val - pad
    lead = round(9 * PT * 1.36)
    y = pad

    d.text((x_lab, y), "Review AI-assisted comment for gene " + REVIEW_GENE,
           font=F_C_HEAD, fill=INK)
    y += round(10.5 * PT * 1.9)

    d.text((x_lab, y + 4), "Source publication", font=F_C_LAB, fill=GREY)
    d.text((x_val, y), REVIEW_SOURCE, font=F_C_BODY, fill=INK)
    y += lead + 16

    d.text((x_lab, y + 14), "Headline", font=F_C_LAB, fill=GREY)
    head = _wrap(d, REVIEW_HEADLINE, F_C_BODY, val_w - 28)
    box_h = len(head) * lead + 22
    d.rectangle([x_val, y, x_val + val_w, y + box_h], outline=RULE, width=3)
    for i, ln in enumerate(head):
        d.text((x_val + 14, y + 11 + i * lead), ln, font=F_C_BODY, fill=INK)
    y += box_h + 34

    for i, ln in enumerate(["AI-suggested product", "descriptions"]):
        d.text((x_lab, y + 4 + i * lead), ln, font=F_C_LAB, fill=GREY)
    for n, (desc, codes) in enumerate(REVIEW_PDS, 1):
        d.text((x_val, y), "%d" % n, font=F_C_BOLD, fill=GREY)
        for i, ln in enumerate(_wrap(d, desc, F_C_BODY, val_w - 300)):
            d.text((x_val + 46, y + i * lead), ln, font=F_C_BODY, fill=INK)
            last = y + i * lead
        d.text((x_val + val_w - d.textlength("[%s]" % codes, font=F_C_BODY),
                last), "[%s]" % codes, font=F_C_BODY, fill=CODE_INK)
        y = last + lead + 6
        if n == 1:
            for ln in _wrap(d, REVIEW_JUSTIFICATION, F_C_SMALL, val_w - 46):
                d.text((x_val + 46, y), ln, font=F_C_SMALL, fill=GREY)
                y += round(8 * PT * 1.4)
        else:
            _dashes(d, x_val + 46, x_val + val_w, y + 10)
            y += 26
        y += 14

    y += 12
    box = round(9 * PT)
    d.rectangle([x_val, y + 6, x_val + box, y + 6 + box], outline=INK, width=3)
    d.line([(x_val + 7, y + 6 + box * 0.55), (x_val + box * 0.42, y + 2 + box),
            (x_val + box - 5, y + 10)], fill=INK, width=5, joint="curve")
    d.text((x_val + box + 18, y), REVIEW_CONFIRM, font=F_C_BODY, fill=INK)
    y += lead + 30

    for lab, fill in [("Publish comment", True), ("Try a different publication", False)]:
        w = d.textlength(lab, font=F_C_BODY) + 56
        d.rounded_rectangle([x_val, y, x_val + w, y + lead + 22], radius=10,
                            fill=CODE_INK if fill else None,
                            outline=CODE_INK, width=3)
        d.text((x_val + 28, y + 11), lab, font=F_C_BODY,
               fill=(255, 255, 255) if fill else CODE_INK)
        x_val += w + 26
    y += lead + 22 + pad

    return img.crop((0, 0, width, y))


def figure4():
    s = Sheet()
    s.full(panel_img("p4a_output_tier.png"), tag="A")
    # B is cropped to the control that starts the workflow and the one comment
    # row it produced; the columns that say nothing here are spliced out.
    s.full(gene_page(), tag="B", border=True, frac=0.72)
    s.full(review_card(), tag="C", border=True)
    # The published comment, cropped to the card: the page title, the filter tabs
    # and the PubMed table beneath it are all repeated from B and C.
    s.full(crop_box(load("UserComments_pt4.png"), y0=0.204, y1=0.628),
           tag="D", border=True)
    s.save("Figure_4.png")


# --------------------------------------------------------------------------- #
#  SUPPLEMENTARY FIGURE 6   the two source screens                             #
# --------------------------------------------------------------------------- #
def supp6():
    s = Sheet()
    s.row([(load("UserComments_pt2_1_2.png"), "A", True),
           (load("UserComments_pt2_2.png"), "B", True)])
    s.save("Supplementary_Figure_6.png")


# --------------------------------------------------------------------------- #
#  SUPPLEMENTARY FIGURE 2 E-F   null baseline, annotation-free                 #
#  Drop-in replacements for the two panels on slide 5. Both on-panel captions
#  were verified correct before removal (95.8% and 50.4%); they come off only
#  because no explanatory text belongs on a panel.
# --------------------------------------------------------------------------- #
def supp2ef():
    s = Sheet()
    s.row([(panel_img("ps2e_null_levenshtein.png"), None, False),
           (panel_img("ps2f_null_biomedbert.png"), None, False)])
    s.save("Supplementary_Figure_2EF.png")


# --------------------------------------------------------------------------- #
#  SUPPLEMENTARY FIGURE 5   processed pairs by database and by genus           #
#  Rebuilt in R (render_panels_v2.R) instead of re-exported from slide 9C, so
#  the panel letters are drawn rather than masked over the baked ones.
# --------------------------------------------------------------------------- #
def supp5():
    s = Sheet()
    s.row([(panel_img("ps6a_database.png"), None, False),
           (panel_img("ps6b_genus.png"), None, False)])
    s.y -= GAP // 2
    s.key([("1 Needs a description", (0xD5, 0x5E, 0x00)),
           ("2 Potential for alternative PD", (0x00, 0x72, 0xB2)),
           ("3 Already covered", (0xBB, 0xBB, 0xBB))])
    s.y += GAP
    s.save("Supplementary_Figure_5.png")


# --------------------------------------------------------------------------- #
#  COMPONENT EXPORT, raster panels                                             #
#  The plot panels are exported by render_panels_v2.R / render_null_v2.R. This
#  covers the screenshots, the decision tree and the shared key, so every panel
#  of every figure exists as its own file for re-arrangement in PowerPoint.
#
#  Screenshots containing the contributor's name are written twice: the default
#  is redacted, and "_named" is the original, for use if consent is obtained.
# --------------------------------------------------------------------------- #
COMP = os.path.join(REPO, "EDITS_ONLY", "figure_components")


def _put(fig, label, img):
    d = os.path.join(COMP, fig)
    os.makedirs(d, exist_ok=True)
    img.save(os.path.join(d, label + ".png"), dpi=(300, 300))


def components():
    print("\nexporting raster components")

    # Figure 2E, the decision tree.
    _put("Fig2", "Fig2E", decision_tree())
    _put("Fig2", "Fig2E_powerpoint", load("decision_tree_v2.png", redact=False))

    # Figure 4 B-D.
    _put("Fig4", "Fig4B", gene_page())
    _put("Fig4", "Fig4B_named", gene_page(redact=False))
    _put("Fig4", "Fig4B_full", load("UserComments_pt1.png"))
    _put("Fig4", "Fig4D",
         crop_box(load("UserComments_pt4.png"), y0=0.204, y1=0.628))
    _put("Fig4", "Fig4D_named",
         crop_box(load("UserComments_pt4.png", redact=False), y0=0.204, y1=0.628))
    _put("Fig4", "Fig4D_full", load("UserComments_pt4.png"))

    # 4C is redrawn, so the screenshot it stands in for is exported beside it:
    # the elided crop the figure used before, and the whole screen.
    _put("Fig4", "Fig4C", review_card())
    _put("Fig4", "Fig4C_screenshot",
         elide(crop_box(load("UserComments_pt3.png"), x1=0.34), REVIEW_BANDS))
    _put("Fig4", "Fig4C_uncropped", load("UserComments_pt3.png"))

    # Supplementary Figure 6.
    _put("FigS6", "FigS6A", load("UserComments_pt2_1_2.png"))
    _put("FigS6", "FigS6B", load("UserComments_pt2_2.png"))
    _put("FigS6", "FigS6_pubmed_empty", load("UserComments_pt2_1_1.png"))

    # The shared key for Supplementary Figure 5, which sits under both panels.
    k = Sheet(width=1500)
    k.y = 10
    k.key([("1 Needs a description", (0xD5, 0x5E, 0x00)),
           ("2 Potential for alternative PD", (0x00, 0x72, 0xB2)),
           ("3 Already covered", (0xBB, 0xBB, 0xBB))])
    _put("FigS5", "FigS5_key", k.img.crop((0, 0, 1500, k.y)))

    for fig in sorted(os.listdir(COMP)):
        d = os.path.join(COMP, fig)
        if not os.path.isdir(d):   # the folder also holds a README
            continue
        print("  %-8s %d files" % (fig, len(os.listdir(d))))


if __name__ == "__main__":
    print("building v2 figures into %s" % OUT_DIR)
    figure2()
    figure3()
    supp2ef()
    supp5()
    # The interface screenshots in assets/ are not distributed (they show a
    # contributor's name), so a clone builds everything except these.
    if os.path.isdir(ASSETS):
        figure4()
        supp6()
        components()
    else:
        print("\nassets/ not found: skipping Figure 4, Supplementary Figure 6 and "
              "the raster components. Use figures_published/ for those.")
    print("\nNOT built here (PowerPoint): Figure 1, Supplementary Figures 1-4, 7.")
