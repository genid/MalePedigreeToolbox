"""Make the app icons (icon.ico for Windows, icon.png for macOS/Linux) from the full-size logo.

Usage: python scripts/make_icons.py <Logo.png> [--out MalePedigreeToolbox/gui/assets]

- The emblem (pedigree above the toolbox) is cropped from the logo and its white background made transparent.
- Small sizes (<= 32 px) use only the toolbox with the Y: the little people turn into mush at that size.
"""
import argparse
from pathlib import Path

import numpy as np
from PIL import Image, ImageFilter
from scipy import ndimage

# boxes in the 1536x1024 logo: the whole emblem, and the toolbox (with handle) only
EMBLEM_BOX = (30, 105, 700, 822)  # stops left of the logo's vertical divider line
TOOLBOX_BOX = (60, 455, 672, 822)
# enclosed white below this logo row (the Y, the lid highlight) belongs to the toolbox and stays white
BOX_TOP_Y = 525
ICO_SIZES = [16, 20, 24, 32, 40, 48, 64, 128, 256]
SMALL = 32


def transparent_background(im: Image.Image, top: int) -> Image.Image:
    """White becomes transparent, except the face circles and the white inside the toolbox (the Y).

    top: logo row of the crop's first row, to place BOX_TOP_Y.
    """
    rgb = np.asarray(im.convert("RGB")).astype(int)
    light = rgb.min(axis=2) >= 200
    labels, _ = ndimage.label(light)
    keep = []
    for i, (rows, cols) in enumerate(ndimage.find_objects(labels), 1):
        h, w = rows.stop - rows.start, cols.stop - cols.start
        touches_border = rows.start == 0 or cols.start == 0 or rows.stop == light.shape[0] or cols.stop == light.shape[1]
        fill = (labels[rows, cols] == i).sum() / (h * w)
        circle = 0.85 <= w / h <= 1.15 and fill < 0.6 and h > 20  # a ring with a face in it
        if not touches_border and (circle or rows.start + top >= BOX_TOP_Y):
            keep.append(i)
    background = light & ~np.isin(labels, keep)
    # soften the edge by one pixel so it does not look jagged after scaling
    alpha = np.where(background, 0, 255).astype(np.uint8)
    alpha = np.asarray(Image.fromarray(alpha).filter(ImageFilter.GaussianBlur(0.6)))
    return Image.fromarray(np.dstack([rgb.astype(np.uint8), alpha]), "RGBA")


def square(im: Image.Image, margin: float = 0.02) -> Image.Image:
    """Trim to the visible part and centre it on a transparent square."""
    im = im.crop(im.getchannel("A").getbbox())
    side = int(max(im.size) * (1 + 2 * margin))
    canvas = Image.new("RGBA", (side, side), (0, 0, 0, 0))
    canvas.paste(im, ((side - im.width) // 2, (side - im.height) // 2), im)
    return canvas


def scaled(im: Image.Image, size: int) -> Image.Image:
    out = im.resize((size, size), Image.LANCZOS)
    return out.filter(ImageFilter.UnsharpMask(radius=0.8, percent=60 if size > SMALL else 90, threshold=1))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("logo", type=Path, help="full-size logo (1536x1024)")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1] / "MalePedigreeToolbox/gui/assets")
    args = parser.parse_args()
    logo = Image.open(args.logo)
    assert logo.size == (1536, 1024), f"expected the 1536x1024 logo, got {logo.size}"
    emblem = square(transparent_background(logo.crop(EMBLEM_BOX), EMBLEM_BOX[1]))
    toolbox = square(transparent_background(logo.crop(TOOLBOX_BOX), TOOLBOX_BOX[1]))
    frames = [scaled(toolbox if s <= SMALL else emblem, s) for s in ICO_SIZES]
    # Pillow writes one frame per size from append_images
    frames[-1].save(args.out / "icon.ico", format="ICO", sizes=[(s, s) for s in ICO_SIZES], append_images=frames[:-1])
    scaled(emblem, 512).save(args.out / "icon.png")
    print("written", args.out / "icon.ico", ICO_SIZES, "and", args.out / "icon.png", "(512)")


if __name__ == "__main__":
    main()
