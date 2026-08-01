"""Compose the three revision figures from panels rendered at their final printed size.

Every panel is emitted by its R script at exactly the inches it will occupy, so nothing is
rescaled here beyond a final nudge to the 2250 px (7.5 in) PLOS column width. Output is
TIFF, 300 dpi, LZW, RGB.
"""
import os
from PIL import Image

R = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(R, "figures_final")
os.makedirs(OUT, exist_ok=True)
GAP, WHITE, TARGET_W, MAX_H = 20, (255, 255, 255), 2250, 2625


def op(name):
    return Image.open(os.path.join(R, name)).convert("RGB")


def hcat(imgs, gap=GAP):
    h = max(i.height for i in imgs)
    w = sum(i.width for i in imgs) + gap * (len(imgs) - 1)
    out = Image.new("RGB", (w, h), WHITE)
    x = 0
    for i in imgs:
        out.paste(i, (x, 0))
        x += i.width + gap
    return out


def vcat(imgs, gap=GAP):
    w = max(i.width for i in imgs)
    h = sum(i.height for i in imgs) + gap * (len(imgs) - 1)
    out = Image.new("RGB", (w, h), WHITE)
    y = 0
    for i in imgs:
        out.paste(i, ((w - i.width) // 2, y))
        y += i.height + gap
    return out


def save(img, name, exact=True):
    # Panels are rendered at their final printed size, so the composite must already be
    # 2250 px wide. Assert rather than resize: a silent rescale here would quietly shrink
    # every label in the figure.
    if exact and img.width != TARGET_W:
        raise SystemExit(f"{name}: composed width is {img.width} px, expected {TARGET_W}. "
                         f"Adjust a panel's ggsave width instead of rescaling here.")
    if not exact and img.width != TARGET_W:
        img = img.resize((TARGET_W, round(img.height * TARGET_W / img.width)), Image.LANCZOS)
    p = os.path.join(OUT, name)
    img.save(p, format="TIFF", dpi=(300, 300), compression="tiff_lzw")
    img.save(p.replace(".tif", ".png"), format="PNG")
    flag = "" if img.height <= MAX_H else "   <-- OVER PLOS HEIGHT LIMIT (8.75 in)"
    print(f"{name}: {img.width}x{img.height} px = {img.width/300:.2f} x {img.height/300:.2f} in"
          f"  {os.path.getsize(p)//1024} KB{flag}")


# Fig 1 — A over C on the left, the 38-DEG heatmap tall on the right (R1 layout kept)
save(hcat([vcat([op("Fig1_pA.png"), op("Fig1_pC.png")]), op("Fig1_B.png")]), "Fig1.tif")

# Fig 2 — placement, composition, then the association results
save(vcat([op("Fig2_pA.png"), op("Fig2_pB.png"), op("Fig2_pC.png")]), "Fig2.tif")

# Fig 3 — rank test across the top, per-gene view and inflammation context below
save(vcat([op("Fig3_pA.png"), hcat([op("Fig3_pB.png"), op("Fig3_pC.png")])]), "Fig3.tif")

# supporting figures carried over unchanged from the R1 submission
for s in ("S1_Fig.tif", "S2_Fig.tif"):
    src = os.path.join(R, "..", "submission_PLOS_v3", "figures", s)
    im = Image.open(src).convert("RGB")
    p = os.path.join(OUT, s)
    im.save(p, format="TIFF", dpi=(300, 300), compression="tiff_lzw")
    print(f"{s}: {im.width}x{im.height} px (carried over unchanged)")
print("DONE")
