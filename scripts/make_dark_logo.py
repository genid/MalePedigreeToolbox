"""Make the dark-mode logo (gui/assets/logo_dark.png) from the original logo: white background -> transparent,
navy text -> light, tree lines -> blue. Usage: python make_dark_logo.py Logo.png logo_dark.png preview.png"""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage
src, out, preview = sys.argv[1:4]
im = np.asarray(Image.open(src).convert("RGB")).astype(float)
h, w, _ = im.shape
# background = near-white pixels connected to the image border (circle interiors stay white)
near_white = im.min(axis=2) > 200
labels, _ = ndimage.label(near_white)
border = set(np.unique(np.concatenate([labels[0], labels[-1], labels[:, 0], labels[:, -1]]))) - {0}
background = np.isin(labels, list(border))
# enclosed white areas that are background too: between the tree lines, inside the handle, letter holes.
# Circle interiors, the Y and the box highlight stay white. The tree area also holds the bottom-left person's
# circle interior, which is kept as a disc mirrored from the bottom-right one.
yy, xx = np.mgrid[0:h, 0:w]
for i, sl in enumerate(ndimage.find_objects(labels), 1):
    if i in border or sl is None:
        continue
    comp = labels[sl] == i
    x0, x1, y0, y1 = sl[1].start, sl[1].stop, sl[0].start, sl[0].stop
    size = comp.sum()
    if x0 >= 740 or size > 30000 or (y1 - y0 < 40 and (x1 - x0) > 150):
        region = labels == i
        if size > 30000:
            region &= (xx - 219) ** 2 + (yy - 500) ** 2 > 36 ** 2
        background |= region
    elif 500 < x0 < 520 and 450 < y0 < 460:  # bottom-right person: keep only its circle interior
        background |= (labels == i) & ((xx - 555) ** 2 + (yy - 500) ** 2 > 36 ** 2)
edge = ndimage.binary_dilation(background, iterations=3) & ~background
# colour to alpha against white on background + its anti-aliased edge
alpha = np.ones((h, w))
alpha[background] = 0
a_edge = np.clip((255 - im[edge].min(axis=1)) / 255, 0, 1)
alpha[edge] = a_edge
rgb = im.copy()
safe = np.maximum(alpha[edge], 1e-3)[:, None]
rgb[edge] = np.clip((im[edge] - (1 - alpha[edge])[:, None] * 255) / safe, 0, 255)
# navy text (right of the divider) -> light; keep the blue "Toolbox"
text = np.zeros((h, w), bool); text[:, 740:] = True
luma = rgb @ [0.299, 0.587, 0.114]
navy = text & (luma < 75) & (alpha > 0)
rgb[navy] = [234, 241, 251]
# thin navy tree lines next to the background -> blue, so they stay visible on dark
near_bg = ndimage.binary_dilation(background, iterations=4)
lines = near_bg & (luma < 75) & (alpha > 0) & (yy < 450) & (xx < 700)
rgb[lines] = [61, 139, 217]
img = Image.fromarray(np.dstack([rgb, alpha * 255]).astype(np.uint8), "RGBA")
img.resize((900, 600), Image.LANCZOS).save(out, optimize=True)
bg = Image.new("RGBA", (900, 600), (29, 29, 29, 255)); bg.alpha_composite(Image.open(out)); bg.convert("RGB").save(preview)
