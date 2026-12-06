"""Check that the pooled results recover well-established biology (a sanity check, not a discovery).

    python scripts/known_biology.py [site/data/site.json]

Each expectation is a gene or signature, a comparison and the direction the literature reports. A check
passes when the random-effects estimate points that way and its 95% CI excludes 0; "same direction" when
it points that way but the CI includes 0. Writes audit/known_biology.md.
"""
import json
import sys
from pathlib import Path

# (gene or "set:<name>", comparison, +1 up / -1 down, why)
EXPECT = [
    ("MKI67", "cSCC vs non-lesional", +1, "proliferation is higher in cSCC than in normal skin"),
    ("TOP2A", "cSCC vs non-lesional", +1, "proliferation"),
    ("CCNB1", "cSCC vs non-lesional", +1, "proliferation"),
    ("CENPF", "cSCC vs non-lesional", +1, "proliferation"),
    ("set:Proliferation", "cSCC vs non-lesional", +1, "proliferation signature"),
    ("set:Proliferation", "cSCC vs AK", +1, "proliferation rises from AK to invasive cSCC"),
    ("LAMB3", "cSCC vs non-lesional", +1, "laminin-332 is up at the invasive front of cSCC"),
    ("LAMA3", "cSCC vs non-lesional", +1, "laminin-332"),
    ("ITGA6", "cSCC vs non-lesional", +1, "basal/invasive keratinocyte integrin"),
    ("CXCL8", "cSCC vs non-lesional", +1, "inflammatory chemokine up in cSCC"),
    ("IL1B", "cSCC vs non-lesional", +1, "inflammation"),
    ("PTGS2", "cSCC vs non-lesional", +1, "COX-2 is up in cSCC and AK"),
    ("KRT2", "cSCC vs non-lesional", -1, "late differentiation keratin is lost in cSCC"),
    ("KRT2", "AK vs non-lesional", -1, "differentiation is disturbed already in AK"),
    ("set:Differentiated-keratinocyte", "cSCC vs non-lesional", -1, "loss of differentiation"),
    ("MKI67", "AK vs non-lesional", +1, "proliferation is raised in AK"),
]


def lookup(meta, key, cmp):
    if key.startswith("set:"):
        name = key[4:]
        for k, v in meta.get("sets", {}).items():
            if k.lower().removeprefix("set-") == name.lower():
                return k, v.get(cmp)
        return name, None
    return key, meta.get("genes", {}).get(key, {}).get(cmp)


def main():
    d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "site/data/site.json"))
    meta = d["meta"]
    rows, ok = [], 0
    for key, cmp, sign, why in EXPECT:
        name, r = lookup(meta, key, cmp)
        if not r:
            rows.append(f"| {name} | {cmp} | {'up' if sign > 0 else 'down'} | – | not enough data | {why} |")
            continue
        g, lo, hi, p, k = r[:5]
        if sign * g > 0 and (lo > 0 if sign > 0 else hi < 0):
            verdict = "✓ recovered"
            ok += 1
        elif sign * g > 0:
            verdict = "same direction, CI includes 0"
        else:
            verdict = "✗ opposite"
        rows.append(f"| {name} | {cmp} | {'up' if sign > 0 else 'down'} | g = {g:+.2f} ({lo:+.2f} to {hi:+.2f}), "
                    f"{k} datasets | {verdict} | {why} |")
    text = "\n".join([
        "# Known biology check", "",
        f"{ok} of {len(EXPECT)} expectations recovered with a 95% CI that excludes 0 "
        f"(data generated {d.get('generated', '?')}).", "",
        "| Gene / signature | Comparison | Expected | Pooled Hedges' g | Result | Why expected |",
        "|---|---|---|---|---|---|", *rows, ""])
    Path("audit").mkdir(exist_ok=True)
    Path("audit/known_biology.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
