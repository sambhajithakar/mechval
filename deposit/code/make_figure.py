#!/usr/bin/env python3
"""Draw the hit@k null-sensitivity figure as SVG, from sensitivity.csv.

Deterministic vector output, generated from the deposited reference set by this
script. No model, no simulated performance, and no drawing tool: the geometry is
computed from the data. Nothing on this figure is a result — every curve is a
floor that a reported hit@k would have to clear.

Usage:
    python3 -I make_figure.py --sens <sensitivity.csv> --out <figure.svg>
"""
import argparse
import csv
import math

W, H = 760, 470
L, R, T, B = 86, 232, 46, 62          # margins; R leaves room for the legend
PW, PH = W - L - R, H - T - B

Y_MIN, Y_MAX = 1e-6, 1.0              # log decades: 1e-6 .. 1e0
K_MIN, K_MAX = 1, 10

SERIES = (
    # (csv column,                       stratum,  label,  colour, dash, width)
    ("constant_ranker_in_sample", "enzyme_grade_A",
     "Fixed guess, in-sample, grade A (n = 9)", "#b2182b", None, 2.6),
    ("constant_ranker_leave_one_row_out", "enzyme_grade_A",
     "Fixed guess, estimated, grade A", "#b2182b", "5,3", 2.0),
    ("constant_ranker_in_sample", "all_scoreable",
     "Fixed guess, in-sample, all scoreable (n = 29)", "#ef8a62", None, 2.6),
    ("constant_ranker_in_sample", "therapeutic_and_host_effect",
     "Fixed guess, therapeutic + host effect (n = 25)", "#d6604d", "5,3", 2.0),
    ("uniform_null_n100", "all_scoreable",
     "Uniform null, 100 candidates", "#2166ac", "6,3", 1.7),
    ("uniform_null_n1000", "all_scoreable",
     "Uniform null, 1,000 candidates", "#4393c3", "6,3", 1.7),
    ("uniform_null_n1e6", "all_scoreable",
     "Uniform null, 1,000,000 candidates", "#92c5de", "2,3", 1.7),
)


def sx(k):
    return L + (k - K_MIN) / (K_MAX - K_MIN) * PW


def sy(v):
    v = max(v, Y_MIN)
    lo, hi = math.log10(Y_MIN), math.log10(Y_MAX)
    return T + PH - (math.log10(v) - lo) / (hi - lo) * PH


def esc(s):
    return (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sens", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    data = {}
    with open(a.sens, encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            data.setdefault(row["stratum"], {})[int(row["k"])] = row

    o = []
    w = o.append
    w('<?xml version="1.0" encoding="UTF-8"?>')
    w('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
      'viewBox="0 0 %d %d" font-family="Helvetica,Arial,sans-serif">' % (W, H, W, H))
    w('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))

    # --- y grid, one line per decade ---
    for e in range(-6, 1):
        v = 10.0 ** e
        y = sy(v)
        w('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#e6e6e6" '
          'stroke-width="1"/>' % (L, y, L + PW, y))
        # Exponents are drawn as a separate, explicitly positioned <text> so the
        # label does not depend on a superscript glyph or on baseline-shift
        # support in the renderer. U+2212 MINUS SIGN is present in the core
        # fonts; U+207B SUPERSCRIPT MINUS is not, and rendered as tofu.
        if e == 0:
            w('<text x="%d" y="%.1f" font-size="11" fill="#333" '
              'text-anchor="end">1</text>' % (L - 9, y + 4))
        elif e == -1:
            w('<text x="%d" y="%.1f" font-size="11" fill="#333" '
              'text-anchor="end">0.1</text>' % (L - 9, y + 4))
        else:
            w('<text x="%d" y="%.1f" font-size="11" fill="#333" '
              'text-anchor="end">10</text>' % (L - 22, y + 4))
            w('<text x="%d" y="%.1f" font-size="8" fill="#333" '
              'text-anchor="start">−%d</text>' % (L - 21, y - 1, -e))

    # --- x grid and ticks ---
    for k in range(K_MIN, K_MAX + 1):
        x = sx(k)
        w('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#f0f0f0" '
          'stroke-width="1"/>' % (x, T, x, T + PH))
        w('<text x="%.1f" y="%d" font-size="11" fill="#333" '
          'text-anchor="middle">%d</text>' % (x, T + PH + 19, k))

    # --- axes ---
    w('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#333" stroke-width="1.2"/>'
      % (L, T + PH, L + PW, T + PH))
    w('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#333" stroke-width="1.2"/>'
      % (L, T, L, T + PH))
    w('<text x="%.1f" y="%d" font-size="12.5" fill="#000" text-anchor="middle">'
      'k (number of top-ranked features examined)</text>'
      % (L + PW / 2.0, T + PH + 42))
    w('<text x="20" y="%.1f" font-size="12.5" fill="#000" text-anchor="middle" '
      'transform="rotate(-90 20 %.1f)">hit@k attainable without a model</text>'
      % (T + PH / 2.0, T + PH / 2.0))

    # --- series ---
    for col, stratum, label, colour, dash, width in SERIES:
        pts = []
        for k in range(K_MIN, K_MAX + 1):
            row = data.get(stratum, {}).get(k)
            if row and row.get(col):
                pts.append((sx(k), sy(float(row[col]))))
        if not pts:
            continue
        d = " ".join(("M" if i == 0 else "L") + "%.1f %.1f" % p
                     for i, p in enumerate(pts))
        da = ' stroke-dasharray="%s"' % dash if dash else ""
        w('<path d="%s" fill="none" stroke="%s" stroke-width="%.1f"%s '
          'stroke-linejoin="round"/>' % (d, colour, width, da))
        if not dash:
            for x, y in pts:
                w('<circle cx="%.1f" cy="%.1f" r="3.1" fill="%s"/>'
                  % (x, y, colour))

    # --- the 1.0 ceiling annotation: where the constant ranker saturates ---
    for stratum, colour in (("enzyme_grade_A", "#b2182b"),
                            ("all_scoreable", "#ef8a62")):
        sat = None
        for k in range(K_MIN, K_MAX + 1):
            row = data.get(stratum, {}).get(k)
            if row and abs(float(row["constant_ranker_in_sample"]) - 1.0) < 1e-9:
                sat = k
                break
        if sat:
            w('<circle cx="%.1f" cy="%.1f" r="6.5" fill="none" stroke="%s" '
              'stroke-width="1.4"/>' % (sx(sat), sy(1.0), colour))

    # --- legend ---
    lx, ly = L + PW + 16, T + 8
    for i, (col, stratum, label, colour, dash, width) in enumerate(SERIES):
        y = ly + i * 21
        da = ' stroke-dasharray="%s"' % dash if dash else ""
        w('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="%s" '
          'stroke-width="%.1f"%s/>' % (lx, y, lx + 26, y, colour, width, da))
        if not dash:
            w('<circle cx="%d" cy="%d" r="3.1" fill="%s"/>'
              % (lx + 13, y, colour))
        w('<text x="%d" y="%d" font-size="10.5" fill="#222">%s</text>'
          % (lx + 32, y + 4, esc(label)))

    # --- note under the legend ---
    note = ("Circled points: the constant ranker reaches hit@k = 1.0, "
            "so the benchmark can no longer separate any model from a "
            "fixed guess at that k.")
    words, line, lines = note.split(), "", []
    for wd in words:
        if len(line) + len(wd) + 1 > 34:
            lines.append(line)
            line = wd
        else:
            line = (line + " " + wd).strip()
    lines.append(line)
    for i, ln in enumerate(lines):
        w('<text x="%d" y="%d" font-size="9.5" fill="#555">%s</text>'
          % (lx, ly + len(SERIES) * 21 + 16 + i * 13, esc(ln)))

    w('</svg>')
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write("\n".join(o) + "\n")
    print("wrote %s" % a.out)


if __name__ == "__main__":
    main()
