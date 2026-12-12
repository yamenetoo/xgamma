"""Generate the xgamma logo (docs/logo/icon.svg).

The white curve is the Xgamma density, the two filled shapes are its two mixture
components: exponential and Gamma(3).

    python tools/make_logo.py     # needs numpy and scipy; cairosvg for the PNG
"""
from pathlib import Path

import numpy as np
from scipy import stats

OUT = Path(__file__).resolve().parents[1] / "docs" / "logo"
NAVY, NAVY2, TEAL, ORANGE = "#0E2A4A", "#1C4E80", "#2EC4B6", "#FF9F1C"
THETA = 1.6


def main():
    base, x0, x1 = 204, 34, 226
    t = np.linspace(0, 1, 200)
    z = t * 5.2
    w = THETA / (1 + THETA)
    exp_part = w * stats.gamma(1, scale=1 / THETA).pdf(z)
    gam_part = (1 - w) * stats.gamma(3, scale=1 / THETA).pdf(z)
    total = exp_part + gam_part
    xs, k = x0 + t * (x1 - x0), 150 / total.max()

    def line(y):
        return "M" + " L".join(f"{a:.1f},{base - k * b:.1f}" for a, b in zip(xs, y))

    def area(y, colour):
        return (f'<path d="{line(y)} L{x1},{base} L{x0},{base} Z" fill="{colour}" fill-opacity="0.55" '
                f'stroke="{colour}" stroke-width="4" stroke-linejoin="round"/>')

    svg = "\n".join([
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 256 256" width="256" height="256">',
        f'<defs><linearGradient id="bg" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="{NAVY}"/>'
        f'<stop offset="1" stop-color="{NAVY2}"/></linearGradient></defs>',
        '<rect width="256" height="256" rx="56" fill="url(#bg)"/>',
        area(exp_part, TEAL), area(gam_part, ORANGE),
        f'<path d="{line(total)}" fill="none" stroke="#FFFFFF" stroke-width="8" stroke-linecap="round" '
        'stroke-linejoin="round"/>',
        f'<line x1="{x0 - 6}" y1="{base}" x2="{x1 + 4}" y2="{base}" stroke="#FFFFFF" stroke-width="6" '
        'stroke-linecap="round"/>', '</svg>', ''])
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "icon.svg").write_text(svg)
    try:
        import cairosvg
    except ImportError:
        return
    cairosvg.svg2png(url=str(OUT / "icon.svg"), write_to=str(OUT / "icon.png"), output_width=512)


if __name__ == "__main__":
    main()
