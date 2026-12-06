"""Draw the six schematic skin-section panels used on the site (site/assets/stages/*.svg).

Each panel shows the defining histology of its stage, drawn to the same frame so they read as a series:
  SP    sun-protected skin: thin orderly epidermis, basket-weave stratum corneum, fine collagen
  SD    chronically sun-damaged skin: solar elastosis (tangled grey-blue fibres), dilated vessels,
        a few atypical basal cells; basement membrane intact
  AK    actinic keratosis: atypical keratinocytes in the LOWER epidermis, parakeratosis on top,
        basement membrane intact, nothing in the dermis
  SCCis SCC in situ / Bowen's: atypia through the FULL thickness, basement membrane still intact
  cSCC  invasive cSCC: atypical nests cross the basement membrane, keratin pearls, inflammation
  ADV   advanced: deep invasion, tumour around a nerve (perineural) and inside a vessel

Schematic and not to scale. Run: python scripts/draw_stages.py
"""
import math
import random
from pathlib import Path

W, H = 300, 260
TEAL, TEAL_D, TEAL_L, NAVY = "#2f9a9f", "#0d4a57", "#6fbdbd", "#14324a"
CORAL, BLUSH, PINK = "#e0735a", "#f6e1dc", "#e8a99c"
SKIN_TOP, EPI, DERM = "#fbf3f0", "#fde9e2", "#fbefe9"
ELASTO = "#8c9db3"
ATYP = "#1e2f55"


def epi_bottom(x, base, amp, ridges):
    return base + amp * (0.5 + 0.5 * math.sin(x / W * math.pi * 2 * ridges))


def panel(stage: str, seed: int) -> str:
    r = random.Random(seed)
    s = []
    cfg = {
        "SP": dict(sc=8, base=70, amp=16, ridges=4, atyp_from=None, para=False),
        "SD": dict(sc=10, base=62, amp=6, ridges=3, atyp_from=0.85, para=False),
        "AK": dict(sc=24, base=84, amp=14, ridges=4, atyp_from=0.55, para=True),
        "SCCis": dict(sc=26, base=112, amp=18, ridges=3.5, atyp_from=0.0, para=True),
        "cSCC": dict(sc=26, base=108, amp=20, ridges=3, atyp_from=0.0, para=True),
        "ADV": dict(sc=22, base=100, amp=22, ridges=3, atyp_from=0.0, para=True),
    }[stage]
    top = 18 + cfg["sc"]
    bot = lambda x: top + epi_bottom(x, cfg["base"] - top + 18, cfg["amp"], cfg["ridges"])  # noqa: E731
    s.append(f'<rect width="{W}" height="{H}" rx="14" fill="{DERM}"/>')
    # dermis: collagen
    for _ in range(26):
        y = r.uniform(130, H - 10)
        x0 = r.uniform(-20, W)
        s.append(f'<path d="M{x0:.0f},{y:.0f} q15,-6 30,0 t30,0" stroke="{PINK}" stroke-opacity=".55" '
                 f'stroke-width="1.3" fill="none"/>')
    # solar elastosis (chronic sun damage) in the upper dermis
    if stage in ("SD", "AK", "SCCis", "cSCC", "ADV"):
        n = {"SD": 26, "AK": 22, "SCCis": 18, "cSCC": 14, "ADV": 10}[stage]
        for _ in range(n):
            x, y = r.uniform(10, W - 10), r.uniform(bot(150) + 14, bot(150) + 70)
            d = f"M{x:.0f},{y:.0f}"
            for _k in range(4):
                d += f" q{r.uniform(-12, 12):.0f},{r.uniform(-10, 10):.0f} {r.uniform(-14, 14):.0f},{r.uniform(-6, 6):.0f}"
            s.append(f'<path d="{d}" stroke="{ELASTO}" stroke-opacity=".7" stroke-width="1.6" fill="none" '
                     f'stroke-linecap="round"/>')
    # vessels (dilated in sun-damaged skin)
    vw = 7 if stage == "SD" else 4
    for vx in (60, 200):
        y0 = H - 6
        d = f"M{vx},{y0} C{vx + 20},{y0 - 40} {vx - 25},{y0 - 60} {vx + 10},{y0 - 95}"
        s.append(f'<path d="{d}" stroke="{CORAL}" stroke-opacity=".55" stroke-width="{vw}" fill="none" '
                 f'stroke-linecap="round"/>')
    # hair follicle in normal skin
    if stage == "SP":
        s.append(f'<path d="M150,{top} C148,120 156,170 150,215" stroke="{TEAL_L}" stroke-width="14" fill="none" '
                 f'stroke-linecap="round" opacity=".55"/><path d="M150,{top - 14} L150,215" stroke="{NAVY}" '
                 f'stroke-width="2.4"/><ellipse cx="150" cy="218" rx="11" ry="8" fill="{TEAL_L}" opacity=".7"/>')
    # epidermis
    pts = " ".join(f"L{x},{bot(x):.1f}" for x in range(W, -1, -6))
    s.append(f'<path d="M0,{top} L{W},{top} {pts} Z" fill="{EPI}"/>')
    # keratinocytes: rows from the basal layer up; atypical ones below a set fraction of the epidermis
    for x0 in range(4, W, 12):
        b = bot(x0 + 6)
        height = b - top
        y = b - 6
        row = 0
        while y > top + 5:
            frac = (b - y) / max(height, 1)          # 0 at the basal layer, 1 at the surface
            cx = x0 + 6 + (6 if row % 2 else 0) + r.uniform(-1.5, 1.5)
            if cx > W - 4:
                y -= 10
                row += 1
                continue
            flat = frac > 0.8 and cfg["atyp_from"] != 0.0
            if stage == "SD":
                atyp = frac < 0.12 and r.random() < 0.22                  # a few atypical basal cells
            elif stage == "AK":
                atyp = frac < 0.4 and r.random() < 0.85                   # lower epidermis only
            elif stage == "SP":
                atyp = False
            else:
                atyp = r.random() < 0.85                                  # full thickness
            rx, ry = (6.5, 3) if flat else (5.5, 5)
            s.append(f'<ellipse cx="{cx:.1f}" cy="{y:.1f}" rx="{rx}" ry="{ry}" fill="none" stroke="{TEAL_L}" '
                     f'stroke-opacity=".8" stroke-width=".9"/>')
            if atyp:
                s.append(f'<ellipse cx="{cx:.1f}" cy="{y:.1f}" rx="{r.uniform(2.6, 3.8):.1f}" ry="{r.uniform(2.2, 3.4):.1f}" '
                         f'transform="rotate({r.uniform(0, 180):.0f} {cx:.1f} {y:.1f})" fill="{ATYP}"/>')
            elif not flat:
                s.append(f'<circle cx="{cx:.1f}" cy="{y:.1f}" r="1.6" fill="{TEAL}" opacity=".8"/>')
            y -= 9 if not flat else 6
            row += 1
    # invasion: nests below the basement membrane (gaps in the membrane where they cross)
    nests = []
    if stage == "cSCC":
        nests = [(80, 150, 18), (140, 175, 22), (210, 150, 16), (115, 215, 14)]
    if stage == "ADV":
        nests = [(75, 168, 18), (150, 205, 22), (220, 165, 16), (110, 240, 11)]
    # basement membrane (drawn with gaps where nests cross)
    xs = list(range(0, W + 1, 3))
    seg, segs = [], []
    for x in xs:
        broken = any(abs(x - nx) < nr * 0.9 for nx, ny, nr in nests if ny - nr < bot(x) + 40)
        if broken:
            if seg:
                segs.append(seg)
            seg = []
        else:
            seg.append(f"{x},{bot(x):.1f}")
    if seg:
        segs.append(seg)
    for sg in segs:
        if len(sg) > 1:
            s.append(f'<polyline points="{" ".join(sg)}" fill="none" stroke="{TEAL}" stroke-width="2.6" '
                     f'stroke-linecap="round"/>')
    # inflammatory cells around invasive tumour
    if nests:
        for _ in range(90):
            nx, ny, nr = r.choice(nests)
            a, d = r.uniform(0, 2 * math.pi), nr + r.uniform(4, 22)
            px, py = nx + d * math.cos(a), ny + d * math.sin(a)
            if py > bot(px) + 5:
                s.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="1.5" fill="{NAVY}" opacity=".6"/>')
    for nx, ny, nr in nests:
        # invasive tongue from the epidermis down to the nest, made of atypical cells
        if ny - nr - bot(nx) < 45:
            tw = nr * .55
            s.append(f'<path d="M{nx - tw:.0f},{bot(nx) - 4:.0f} L{nx - tw * .8:.0f},{ny} L{nx + tw * .8:.0f},{ny} '
                     f'L{nx + tw:.0f},{bot(nx) - 4:.0f} Z" fill="{EPI}" stroke="{TEAL_L}" stroke-width=".8"/>')
            yy = bot(nx) + 2
            while yy < ny - nr + 2:
                for dx in (-tw * .45, tw * .45):
                    s.append(f'<ellipse cx="{nx + dx:.1f}" cy="{yy:.1f}" rx="3" ry="2.4" fill="{ATYP}"/>')
                yy += 7
        s.append(f'<circle cx="{nx}" cy="{ny}" r="{nr}" fill="{EPI}" stroke="{TEAL_L}" stroke-width="1"/>')
        for _ in range(int(nr * 1.1)):
            a, d = r.uniform(0, 2 * math.pi), r.uniform(nr * .35, nr - 3)
            cx, cy = nx + d * math.cos(a), ny + d * math.sin(a)
            s.append(f'<ellipse cx="{cx:.1f}" cy="{cy:.1f}" rx="{r.uniform(2.4, 3.6):.1f}" ry="{r.uniform(2, 3):.1f}" '
                     f'fill="{ATYP}"/>')
        for k in range(3):     # keratin pearl
            s.append(f'<circle cx="{nx}" cy="{ny}" r="{nr * .32 - k * 2:.1f}" fill="{"#f3c9bd" if k == 0 else "none"}" '
                     f'stroke="{CORAL}" stroke-opacity=".7" stroke-width="1"/>')
    if stage == "ADV":
        # nerve with tumour cells wrapped around it (perineural invasion)
        s.append(f'<rect x="175" y="232" width="125" height="15" rx="7" fill="#f1e3b8" stroke="#b9a462" stroke-width="1"/>')
        for k in range(5):
            s.append(f'<line x1="{181 + k * 23}" y1="235" x2="{193 + k * 23}" y2="244" stroke="#b9a462" stroke-width="1"/>')
        for k in range(8):
            s.append(f'<ellipse cx="{183 + k * 15}" cy="{228 if k % 2 else 251}" rx="3.2" ry="2.6" fill="{ATYP}"/>')
        # vessel containing a tumour cluster (lymphovascular invasion)
        s.append(f'<ellipse cx="38" cy="222" rx="24" ry="13" fill="{DERM}" stroke="{CORAL}" stroke-width="3"/>')
        for k in range(5):
            s.append(f'<circle cx="{28 + k * 5}" cy="{220 + (k % 2) * 4}" r="2.8" fill="{ATYP}"/>')
    # stratum corneum
    if cfg["para"]:
        s.append(f'<rect x="0" y="16" width="{W}" height="{cfg["sc"]}" fill="#f4d4c8"/>')
        for k in range(int(cfg["sc"] / 4)):
            yy = 18 + k * 4
            s.append(f'<path d="M0,{yy} ' + " ".join(f"Q{x + 10},{yy + r.uniform(-1.5, 1.5):.1f} {x + 20},{yy}"
                                                    for x in range(0, W, 20)) + f'" stroke="{CORAL}" stroke-opacity=".45" fill="none"/>')
        for _ in range(int(cfg["sc"] * 2.2)):      # parakeratosis: nuclei kept in the cornified layer
            s.append(f'<ellipse cx="{r.uniform(5, W - 5):.0f}" cy="{r.uniform(19, 14 + cfg["sc"]):.0f}" rx="2.6" ry="1.1" '
                     f'fill="{NAVY}" opacity=".7"/>')
    else:
        for k in range(3):    # basket-weave
            yy = top - 3 - k * 3
            s.append(f'<path d="M0,{yy} ' + " ".join(f"Q{x + 10},{yy - 3 + (k % 2) * 6} {x + 20},{yy}" for x in range(0, W, 20))
                     + f'" stroke="{CORAL if k == 0 else PINK}" stroke-opacity=".7" stroke-width="1.6" fill="none"/>')
    body = "\n".join(s)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" role="img">'
            f'<clipPath id="c{stage}"><rect width="{W}" height="{H}" rx="14"/></clipPath>'
            f'<g clip-path="url(#c{stage})">{body}</g>'
            f'<rect x=".5" y=".5" width="{W - 1}" height="{H - 1}" rx="14" fill="none" stroke="#d9e4e6"/></svg>')


def main():
    out = Path(__file__).resolve().parent.parent / "site" / "assets" / "stages"
    out.mkdir(parents=True, exist_ok=True)
    for i, st in enumerate(["SP", "SD", "AK", "SCCis", "cSCC", "ADV"]):
        (out / f"{st}.svg").write_text(panel(st, 11 + i * 7))
    print("wrote", out)


if __name__ == "__main__":
    main()
