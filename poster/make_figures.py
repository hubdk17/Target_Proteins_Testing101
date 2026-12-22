"""Poster figures as plain SVG: vector, so they scale to A0 without blurring,
and no plotting library is involved. Stdlib only."""
import os

OUT = "/mnt/project-files/poster_figures"
INK = "#1a1a1a"
GREY = "#8a8a8a"
LIGHT = "#d9d9d9"
BLUE = "#2f6fb0"
ORANGE = "#d1702a"
RED = "#b03a3a"
GREEN = "#3f7d5a"

def esc(s):
    return (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))

def txt(x, y, s, size=14, fill=INK, anchor="start", weight="normal", style="normal"):
    return ('<text x="%.1f" y="%.1f" font-family="Helvetica,Arial,sans-serif" '
            'font-size="%d" fill="%s" text-anchor="%s" font-weight="%s" '
            'font-style="%s">%s</text>' % (x, y, size, fill, anchor, weight, style, esc(s)))

def rect(x, y, w, h, fill, op=1.0, rx=0):
    return ('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" '
            'opacity="%.2f" rx="%d"/>' % (x, y, w, h, fill, op, rx))

def line(x1, y1, x2, y2, stroke=INK, w=1.0, dash=None):
    d = ' stroke-dasharray="%s"' % dash if dash else ""
    return ('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" '
            'stroke-width="%.1f"%s/>' % (x1, y1, x2, y2, stroke, w, d))

def circ(x, y, r, fill, op=1.0, stroke=None, sw=1.0):
    s = ' stroke="%s" stroke-width="%.1f"' % (stroke, sw) if stroke else ""
    return ('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" opacity="%.3f"%s/>'
            % (x, y, r, fill, op, s))

def svg(w, h, body, name):
    doc = ('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
           'viewBox="0 0 %d %d">\n<rect width="%d" height="%d" fill="#ffffff"/>\n%s\n</svg>\n'
           % (w, h, w, h, w, h, "\n".join(body)))
    with open(os.path.join(OUT, name), "w") as fh:
        fh.write(doc)
    print("wrote", name)

# ---------------------------------------------------------------- figure 1
W, H = 980, 600
b = []
b.append(txt(40, 46, "A confident prediction names one state, not how many exist", 24, INK, weight="bold"))
b.append(txt(40, 74, "CA RMSD of the single predicted model to each experimentally solved state", 15, GREY))

panels = [
    ("Adenylate kinase", [("closed  1AKE", 1.87, GREEN), ("open  4AKE", 6.05, RED)], 7.13,
     "every unit individually correct: 0.40-1.47 A",
     "one state chosen, confidently, and nothing said about the other"),
    ("Calmodulin", [("extended  1CLL", 9.95, RED), ("collapsed  1PRW", 10.78, RED)], 16.00,
     "both lobes individually correct: 0.55-1.29 A",
     "lobes right, placed in a third arrangement matching neither"),
]
x0, scale = 330, 24.0
y = 140
for title, bars, sep, unitnote, caption in panels:
    b.append(txt(40, y + 2, title, 20, INK, weight="bold"))
    b.append(txt(40, y + 26, unitnote, 13, GREY))
    for i, (lab, v, col) in enumerate(bars):
        yy = y + i * 46
        b.append(txt(x0 - 14, yy + 6, lab, 14, INK, anchor="end"))
        b.append(rect(x0, yy - 11, v * scale, 24, col, 0.85, 2))
        b.append(txt(x0 + v * scale + 12, yy + 6, "%.2f A" % v, 16, col, weight="bold"))
    yy = y + len(bars) * 46 + 12
    b.append(txt(x0 - 14, yy + 5, "the two states differ by", 13, GREY, anchor="end"))
    b.append(line(x0, yy, x0 + sep * scale, yy, GREY, 2, "6,4"))
    b.append(txt(x0 + sep * scale + 12, yy + 5, "%.2f A" % sep, 14, GREY))
    b.append(txt(40, yy + 40, caption, 14, INK, style="italic"))
    y += 200
b.append(line(40, 520, 940, 520, LIGHT, 1))
b.append(txt(40, 548, "Predicted error reports confidence in the structure that was drawn.", 16, INK, weight="bold"))
b.append(txt(40, 572, "It does not report how many structures the protein has.", 16, INK, weight="bold"))
svg(W, H, b, "fig1_confident_is_not_unique.svg")

# ---------------------------------------------------------------- figure 2
rows = []
for ln in open("/tmp/fig_enum_scores.tsv"):
    if ln.startswith("#") or ln.startswith("gap"):
        continue
    p = ln.split()
    rows.append((float(p[1]), float(p[2])))
print("points:", len(rows))
best_e = min(rows, key=lambda r: r[0])
best_c = min(rows, key=lambda r: r[1])

W, H = 1120, 760
PX, PY, PW, PH = 110, 120, 520, 470
hi = 20.0
def sx(v): return PX + (v / hi) * PW
def sy(v): return PY + PH - (v / hi) * PH
b = []
b.append(txt(40, 46, "The set covers both solved states - and invented ones just as well", 24, INK, weight="bold"))
b.append(txt(40, 74, "3,166 arrangements of the two predicted lobes, accepted out of 20,000 draws", 15, GREY))
b.append(rect(PX, PY, PW, PH, "#fbfbfb"))
for t in range(0, 21, 5):
    b.append(line(PX, sy(t), PX + PW, sy(t), LIGHT, 1))
    b.append(line(sx(t), PY, sx(t), PY + PH, LIGHT, 1))
    b.append(txt(PX - 10, sy(t) + 5, str(t), 13, GREY, anchor="end"))
    b.append(txt(sx(t), PY + PH + 22, str(t), 13, GREY, anchor="middle"))
for (a, c) in rows:
    b.append(circ(sx(a), sy(c), 2.2, BLUE, 0.16))
b.append(txt(PX + PW / 2, PY + PH + 52, "CA RMSD to extended state 1CLL  (A)", 15, INK, anchor="middle"))
b.append('<text x="%.1f" y="%.1f" font-family="Helvetica,Arial,sans-serif" font-size="15" '
         'fill="%s" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">%s</text>'
         % (42, PY + PH / 2, INK, 42, PY + PH / 2, "CA RMSD to collapsed state 1PRW  (A)"))
# the single prediction, at its true coordinates
b.append(circ(sx(9.83), sy(10.83), 10, "none", 1.0, RED, 3))
b.append(line(sx(9.83) + 10, sy(10.83) - 8, sx(9.83) + 54, sy(10.83) - 44, RED, 1.5))
b.append(txt(sx(9.83) + 58, sy(10.83) - 48, "the single prediction", 15, RED, weight="bold"))
b.append(txt(sx(9.83) + 58, sy(10.83) - 30, "9.83 and 10.83 A: near neither", 13, RED))
# the two closest members, at their true coordinates
b.append(circ(sx(best_e[0]), sy(best_e[1]), 6.5, GREEN, 1.0, "#ffffff", 1.5))
b.append(txt(sx(best_e[0]) + 14, sy(best_e[1]) - 6, "closest to extended", 13, GREEN, weight="bold"))
b.append(txt(sx(best_e[0]) + 14, sy(best_e[1]) + 11, "%.2f A" % best_e[0], 13, GREEN))
b.append(circ(sx(best_c[0]), sy(best_c[1]), 6.5, GREEN, 1.0, "#ffffff", 1.5))
b.append(txt(sx(best_c[0]) + 14, sy(best_c[1]) - 6, "closest to collapsed", 13, GREEN, weight="bold", anchor="end"))
b.append(txt(sx(best_c[0]) + 14, sy(best_c[1]) + 11, "%.2f A" % best_c[1], 13, GREEN, anchor="end"))
b.append(line(PX, PY, PX, PY + PH, INK, 1.5))
b.append(line(PX, PY + PH, PX + PW, PY + PH, INK, 1.5))
# control strip
cx, cw = 700, 110
b.append(txt(cx, PY - 14, "the control", 16, INK, weight="bold"))
b.append(rect(cx, PY, cw, PH, "#fbfbfb"))
for t in range(0, 21, 5):
    b.append(line(cx, sy(t), cx + cw, sy(t), LIGHT, 1))
    b.append(txt(cx + cw + 8, sy(t) + 5, str(t), 12, GREY))
decoys = [3.19, 2.95, 5.74, 3.19, 5.55, 3.90, 3.19, 4.09, 3.92, 4.82]
for v in decoys:
    b.append(line(cx + 16, sy(v), cx + cw - 16, sy(v), GREY, 2.5))
for v in (3.55, 3.21):
    b.append(line(cx + 4, sy(v), cx + cw - 4, sy(v), GREEN, 3.5))
b.append(txt(cx, PY + PH + 22, "closest approach (A)", 13, GREY))
lx = 860
b.append(rect(lx, PY, 220, 150, "#fbfbfb", 1, 4))
b.append(line(lx + 14, PY + 34, lx + 54, PY + 34, GREY, 2.5))
b.append(txt(lx + 64, PY + 39, "ten FABRICATED", 13, INK))
b.append(txt(lx + 64, PY + 56, "states: the second lobe", 13, INK))
b.append(txt(lx + 64, PY + 73, "rotated at random", 13, INK))
b.append(line(lx + 14, PY + 104, lx + 54, PY + 104, GREEN, 3.5))
b.append(txt(lx + 64, PY + 109, "the two REAL", 13, GREEN, weight="bold"))
b.append(txt(lx + 64, PY + 126, "solved states", 13, GREEN, weight="bold"))
b.append(txt(lx, PY + 196, "Nobody has ever measured", 13, GREY))
b.append(txt(lx, PY + 214, "the grey arrangements.", 13, GREY))
b.append(txt(lx, PY + 232, "The set gets as close to", 13, GREY))
b.append(txt(lx, PY + 250, "them as to the real ones.", 13, GREY))
b.append(line(40, 672, 1080, 672, LIGHT, 1))
b.append(txt(40, 702, "The set reaches invented arrangements at 2.95-5.74 A and the measured ones at 3.21-3.55 A.", 16, INK, weight="bold"))
b.append(txt(40, 726, "It enumerates the plausible space; it does not identify which member is real.", 16, INK, weight="bold"))
svg(W, H, b, "fig2_coverage_not_identification.svg")

# ---------------------------------------------------------------- figure 3
W, H = 880, 440
b = []
b.append(txt(40, 44, "What the linker model does, and what it does not do", 22, INK, weight="bold"))
b.append(txt(40, 70, "Same 20,000 draws, junction length changed from the real 14 bonds to an impossible 2", 14, GREY))
x0, scale = 330, 26.0
pairs = [("real junction, 14 bonds", 15.8, BLUE), ("impossible junction, 2 bonds", 0.4, GREY)]
y = 120
b.append(txt(40, y - 16, "arrangements accepted", 15, INK, weight="bold"))
for lab, v, col in pairs:
    b.append(txt(x0 - 14, y + 6, lab, 14, INK, anchor="end"))
    b.append(rect(x0, y - 11, max(v * scale, 2), 23, col, 0.9, 2))
    b.append(txt(x0 + max(v * scale, 2) + 10, y + 6, "%.1f%%" % v, 15, col, weight="bold"))
    y += 40
b.append(txt(40, y + 10, "A 40-fold drop: the linker model really does decide what is accepted.", 13, INK, style="italic"))
y += 56
b.append(txt(40, y - 10, "how close the set still gets to the collapsed state", 15, INK, weight="bold"))
for lab, v, col in (("real junction", 3.21, BLUE), ("impossible junction", 5.12, ORANGE)):
    b.append(txt(x0 - 14, y + 20, lab, 14, INK, anchor="end"))
    b.append(rect(x0, y + 3, v * 26, 23, col, 0.9, 2))
    b.append(txt(x0 + v * 26 + 10, y + 20, "%.2f A" % v, 15, col, weight="bold"))
    y += 40
b.append(txt(40, y + 18, "An impossible linker still lands within about 5 A of the collapsed state, because a short", 13, INK, style="italic"))
b.append(txt(40, y + 36, "junction forces compact arrangements and that state is compact. The control bites on", 13, INK, style="italic"))
b.append(txt(40, y + 54, "acceptance, not on closeness - so closeness is not the thing to claim.", 13, INK, style="italic"))
svg(W, H, b, "fig3_controls.svg")
