"""Generates docs/img/pto.svg and docs/img/ap.svg for the public README (usage: python3 docs/img/make_diagrams.py docs/img)."""
import sys
from pathlib import Path

OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)

BLACK, GRAY, RED, BLUE, ORANGE, FAINT = "#1a1a1a", "#8a8a8a", "#c0392b", "#1f5fbf", "#d35400", "#c8c8c8"
FONT = "font-family='Helvetica, Arial, sans-serif'"


def fix(svg):
    """renderers drop leading spaces of a tspan: use no-break spaces"""
    import re
    return svg.replace("<text ", "<text xml:space='preserve' ")


def markers(colors):
    s = []
    for name, c in colors.items():
        s.append(f"<marker id='ah-{name}' viewBox='0 0 10 10' refX='9' refY='5' markerWidth='7' markerHeight='7' "
                 f"orient='auto'><path d='M0,0 L10,5 L0,10 z' fill='{c}'/></marker>")
    return "<defs>" + "".join(s) + "</defs>"


def label(name):
    """'q1' -> q with subscript 1"""
    if len(name) >= 2 and name[0].isalpha() and name[1:].isdigit():
        return f"{name[0]}<tspan font-size='10' dy='3'>{name[1:]}</tspan>"
    return name


def vertex(x, y, kind, name=""):
    r = 13
    if kind == "path":
        c = f"<circle cx='{x}' cy='{y}' r='{r}' fill='{BLACK}'/>"
        tc = "#ffffff"
    elif kind == "free":
        c = f"<circle cx='{x}' cy='{y}' r='{r}' fill='#ffffff' stroke='{BLACK}' stroke-width='1.6'/>"
        tc = BLACK
    else:
        c = f"<circle cx='{x}' cy='{y}' r='{r - 3}' fill='{GRAY}'/>"
        tc = None
    t = f"<text x='{x}' y='{y + 4}' text-anchor='middle' font-size='13' fill='{tc}' {FONT}>{label(name)}</text>" if name and tc else ""
    return c + t


def arc(x1, y1, x2, y2, h, color, marker, dash=None, width=2.0):
    """quadratic arc from (x1,y1) to (x2,y2) whose apex is h pixels above (h<0: below) the chord"""
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2 - 2 * h
    d = f" stroke-dasharray='{dash}'" if dash else ""
    return (f"<path d='M{x1:.1f},{y1:.1f} Q{mx:.1f},{my:.1f} {x2:.1f},{y2:.1f}' fill='none' stroke='{color}' "
            f"stroke-width='{width}'{d} marker-end='url(#ah-{marker})'/>")


def line(x1, y1, x2, y2, color, marker=None, dash=None, width=2.0, r=15):
    """straight arc between vertex centres, shortened by r at both ends"""
    import math
    L = math.hypot(x2 - x1, y2 - y1)
    ux, uy = (x2 - x1) / L, (y2 - y1) / L
    a, b = (x1 + ux * r, y1 + uy * r), (x2 - ux * r, y2 - uy * r)
    d = f" stroke-dasharray='{dash}'" if dash else ""
    m = f" marker-end='url(#ah-{marker})'" if marker else ""
    return f"<line x1='{a[0]:.1f}' y1='{a[1]:.1f}' x2='{b[0]:.1f}' y2='{b[1]:.1f}' stroke='{color}' stroke-width='{width}'{d}{m}/>"


def text(x, y, s, size=13, color=BLACK, anchor="start", weight="normal", style="normal"):
    return (f"<text x='{x}' y='{y}' font-size='{size}' fill='{color}' text-anchor='{anchor}' font-weight='{weight}' "
            f"font-style='{style}' {FONT}>{s}</text>")


# ------------------------------------------------------------------ PTO: opening a gap
W, H = 880, 490
X = [70 + 74 * i for i in range(11)]


def above(i, j, y, color=BLACK, marker="black", dash=None, width=2.0):
    return arc(X[i] + 6, y - 11, X[j] - 6, y - 11, 14 + 9 * (j - i), color, marker, dash, width)


def below(i, j, y, color, marker, dash=None):
    s = 1 if j > i else -1
    return arc(X[i] + 6 * s, y + 11, X[j] - 6 * s, y + 11, -(12 + 8 * abs(j - i)), color, marker, dash)


s = [f"<svg xmlns='http://www.w3.org/2000/svg' width='{W}' height='{H}' viewBox='0 0 {W} {H}'>",
     markers({"black": BLACK, "gray": GRAY, "red": RED, "blue": BLUE}),
     f"<rect x='0' y='0' width='{W}' height='{H}' rx='10' fill='#ffffff'/>"]

# row 1: before
y1 = 130
s.append(text(24, 30, "Before: an order of the vertices in which the path P (black) goes left to right", 15, weight="bold"))
s.append(f"<rect x='{X[2] - 28}' y='{y1 - 24}' width='{X[9] - X[2] + 56}' height='48' rx='10' fill='#ececec'/>")
row1 = [("other", ""), ("other", ""), ("path", "q1"), ("free", "b1"), ("path", "q2"), ("free", "b2"), ("free", "b3"),
        ("path", "q3"), ("free", "b4"), ("path", "q4"), ("other", "")]
for i, j in [(0, 1), (1, 2), (2, 4), (4, 7), (7, 9), (9, 10)]:
    s.append(above(i, j, y1))
s.append(below(6, 3, y1, RED, "red", "6,4"))
s.append(below(8, 5, y1, RED, "red", "6,4"))
for i, (k, n) in enumerate(row1):
    s.append(vertex(X[i], y1, k, n))
s.append(text(X[2] - 22, y1 + 46, "component X", 12, GRAY))
s.append(text(X[8] + 40, y1 + 62, "backward arcs (dashed) only occur inside a component;", 12, RED, "end"))
s.append(text(X[8] + 40, y1 + 78, "the dynamic program ignores them", 12, RED, "end"))

# row 2: after opening the gap after q1 with sigma = (b3, b1, b4, b2)
y2 = 340
s.append(text(24, 232, "After opening the gap after q", 15, weight="bold")
         [:-7] + "<tspan font-size='11' dy='3'>1</tspan><tspan dy='-3'>: the free vertices of X are moved into it, in DFS reverse post-order</tspan></text>")
s.append(f"<rect x='{X[2] - 28}' y='{y2 - 24}' width='{X[9] - X[2] + 56}' height='48' rx='10' fill='#ececec'/>")
s.append(f"<rect x='{X[3] - 22}' y='{y2 - 20}' width='{X[6] - X[3] + 44}' height='40' rx='8' fill='#dce8fa'/>")
row2 = [("other", ""), ("other", ""), ("path", "q1"), ("free", "b3"), ("free", "b1"), ("free", "b4"), ("free", "b2"),
        ("path", "q2"), ("path", "q3"), ("path", "q4"), ("other", "")]
for i, j in [(0, 1), (1, 2), (8, 9), (9, 10)]:
    s.append(above(i, j, y2))
for i, j in [(2, 7), (7, 8)]:
    s.append(above(i, j, y2, GRAY, "gray", width=1.6))
for i, j in [(2, 3), (3, 4), (4, 8)]:
    s.append(below(i, j, y2, BLUE, "blue", "7,4"))
for i, (k, n) in enumerate(row2):
    s.append(vertex(X[i], y2, k, n))
s.append(text(W / 2, y2 + 86, "One linear-time DP pass over the forward arcs finds the detour q<tspan font-size='10' dy='3'>1</tspan><tspan dy='-3'> → b</tspan>"
              "<tspan font-size='10' dy='3'>3</tspan><tspan dy='-3'> → b</tspan><tspan font-size='10' dy='3'>1</tspan>"
              "<tspan dy='-3'> → q</tspan><tspan font-size='10' dy='3'>3</tspan><tspan dy='-3'>, which replaces q</tspan>"
              "<tspan font-size='10' dy='3'>2</tspan><tspan dy='-3'> by two new vertices.</tspan>", 13, BLUE, "middle"))

# legend
yl = 470
s.append(vertex(40, yl - 4, "path") + text(60, yl, "path vertex", 12))
s.append(vertex(170, yl - 4, "free") + text(190, yl, "free vertex of X", 12))
s.append(vertex(320, yl - 4, "other") + text(340, yl, "vertex of another component", 12))
s.append(f"<line x1='540' y1='{yl - 4}' x2='580' y2='{yl - 4}' stroke='{GRAY}' stroke-width='1.6'/>" + text(588, yl, "arc of P that the detour skips", 12))
s.append("</svg>")
(OUT / "pto.svg").write_text(fix("\n".join(s)) + "\n")

# ------------------------------------------------------------------ AP: relaxation and patching
W, H = 880, 400
s = [f"<svg xmlns='http://www.w3.org/2000/svg' width='{W}' height='{H}' viewBox='0 0 {W} {H}'>",
     markers({"black": BLACK, "gray": GRAY, "blue": BLUE, "orange": ORANGE}),
     f"<rect x='0' y='0' width='{W}' height='{H}' rx='10' fill='#ffffff'/>"]


def dbox(x, y):
    return (f"<rect x='{x - 15}' y='{y - 15}' width='30' height='30' rx='6' fill='#e3e3e3' stroke='{BLACK}' stroke-width='1.6'/>"
            + text(x, y + 5, "d", 14, BLACK, "middle", "bold"))


# panel (a)
s.append(text(24, 32, "(a) Directed graph: one path and a few cycles", 15, weight="bold"))
P = {"d": (60, 175), "p1": (150, 95), "p2": (330, 95), "p3": (420, 175),
     "c0": (175, 235), "c1": (255, 305), "c2": (330, 235), "z": (430, 290)}
s.append(dbox(*P["d"]))
s.append(line(*P["d"], *P["p1"], BLACK, "black", r=17))
s.append(text(92, 125, "0", 12, GRAY))
s.append(line(*P["p1"], *P["p2"], GRAY, None, "3,4", 1.6))
s.append(text(240, 86, "removed", 11, GRAY, "middle", style="italic"))
s.append(line(*P["p2"], *P["p3"], BLACK, "black"))
s.append(line(*P["p3"], *P["d"], BLACK, "black", r=17))
s.append(text(240, 168, "0", 12, GRAY, "middle"))
s.append(line(*P["c0"], *P["c1"], ORANGE, "orange"))
s.append(line(*P["c1"], *P["c2"], ORANGE, "orange"))
s.append(line(*P["c2"], *P["c0"], GRAY, None, "3,4", 1.6))
s.append(text(252, 252, "removed", 11, GRAY, "middle", style="italic"))
s.append(line(*P["p1"], *P["c0"], BLUE, "blue", "7,4"))
s.append(line(*P["c2"], *P["p2"], BLUE, "blue", "7,4"))
zx, zy = P["z"]
s.append(f"<path d='M{zx + 9},{zy - 10} C{zx + 45},{zy - 35} {zx + 45},{zy + 35} {zx + 9},{zy + 10}' fill='none' stroke='{GRAY}' "
         f"stroke-width='1.6' marker-end='url(#ah-gray)'/>")
s.append(text(zx + 44, zy + 4, "0", 12, GRAY))
for k in ["p1", "p2", "p3"]:
    s.append(vertex(*P[k], "path", k))
for k in ["c0", "c1", "c2", "z"]:
    s.append(vertex(*P[k], "free", k))
yc = 345
s.append(text(24, yc, "Black: path d → p<tspan font-size='10' dy='3'>1</tspan><tspan dy='-3'> → p</tspan><tspan font-size='10' dy='3'>2</tspan>"
              "<tspan dy='-3'> → p</tspan><tspan font-size='10' dy='3'>3</tspan><tspan dy='-3'> → d.  Orange: a cycle.  z: unused (picks itself).</tspan>", 12))
s.append(text(24, yc + 18, "Patching (blue): remove p<tspan font-size='10' dy='3'>1</tspan><tspan dy='-3'>→p</tspan><tspan font-size='10' dy='3'>2</tspan>"
              "<tspan dy='-3'> and c</tspan><tspan font-size='10' dy='3'>2</tspan><tspan dy='-3'>→c</tspan><tspan font-size='10' dy='3'>0</tspan>"
              "<tspan dy='-3'>, add p</tspan><tspan font-size='10' dy='3'>1</tspan><tspan dy='-3'>→c</tspan><tspan font-size='10' dy='3'>0</tspan>"
              "<tspan dy='-3'> and c</tspan><tspan font-size='10' dy='3'>2</tspan><tspan dy='-3'>→p</tspan><tspan font-size='10' dy='3'>2</tspan>"
              "<tspan dy='-3'>:</tspan>", 12, BLUE))
s.append(text(24, yc + 36, "one path p<tspan font-size='10' dy='3'>1</tspan><tspan dy='-3'> c</tspan><tspan font-size='10' dy='3'>0</tspan>"
              "<tspan dy='-3'> c</tspan><tspan font-size='10' dy='3'>1</tspan><tspan dy='-3'> c</tspan><tspan font-size='10' dy='3'>2</tspan>"
              "<tspan dy='-3'> p</tspan><tspan font-size='10' dy='3'>2</tspan><tspan dy='-3'> p</tspan><tspan font-size='10' dy='3'>3</tspan>"
              "<tspan dy='-3'>.</tspan>", 12, BLUE).replace("'> c<", "'> c<").replace("'> p<", "'> p<"))

# panel (b)
s.append(f"<line x1='488' y1='20' x2='488' y2='380' stroke='#dddddd' stroke-width='1.5'/>")
s.append(text(510, 32, "(b) Symmetric graph (e.g. a grid): 2-cycles", 15, weight="bold"))
gx = [610, 700, 790]
gy = [110, 210, 300]
for x in gx:
    for a, b in zip(gy, gy[1:]):
        pass
# grid 3x3 of vertices; pairs chosen by the assignment (2-cycles), faint other edges
pairs = [((0, 0), (1, 0)), ((2, 0), (2, 1)), ((0, 1), (0, 2)), ((1, 1), (1, 2))]
paired = {v for p in pairs for v in p}
edges = []
for i in range(3):
    for j in range(3):
        if i + 1 < 3:
            edges.append(((i, j), (i + 1, j)))
        if j + 1 < 3:
            edges.append(((i, j), (i, j + 1)))
for u, v in edges:
    if (u, v) in pairs or (v, u) in pairs:
        continue
    s.append(line(gx[u[0]], gy[u[1]], gx[v[0]], gy[v[1]], FAINT, None, None, 1.4))
for u, v in pairs:
    (x1, y1_), (x2, y2_) = (gx[u[0]], gy[u[1]]), (gx[v[0]], gy[v[1]])
    import math
    L = math.hypot(x2 - x1, y2_ - y1_)
    nx, ny = -(y2_ - y1_) / L * 6, (x2 - x1) / L * 6
    s.append(line(x1 + nx, y1_ + ny, x2 + nx, y2_ + ny, ORANGE, "orange", r=14))
    s.append(line(x2 - nx, y2_ - ny, x1 - nx, y1_ - ny, ORANGE, "orange", r=14))
for i in range(3):
    for j in range(3):
        s.append(vertex(gx[i], gy[j], "free" if (i, j) in paired else "free"))
s.append(dbox(530, 205))
s.append(f"<path d='M517,195 C495,165 565,165 543,195' fill='none' stroke='{GRAY}' stroke-width='1.6' marker-end='url(#ah-gray)'/>")
s.append(text(530, 245, "path", 11, GRAY, "middle"))
s.append(text(530, 259, "empty", 11, GRAY, "middle"))
s.append(text(510, yc, "Every edge u–v is a pair of arcs u→v, v→u, so the best assignment", 12))
s.append(text(510, yc + 18, "pairs up neighbours into 2-cycles: the bound is weak and the", 12))
s.append(text(510, yc + 36, "path is empty. Here the local search does all the work.", 12))
s.append("</svg>")
(OUT / "ap.svg").write_text(fix("\n".join(s)) + "\n")
print("ok")
