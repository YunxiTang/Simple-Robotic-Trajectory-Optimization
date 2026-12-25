"""Flatten renders onto white and crop to the content with a margin."""
import sys
import numpy as np
from PIL import Image

for src, dst in zip(sys.argv[1::2], sys.argv[2::2]):
    im = np.asarray(Image.open(src).convert("RGBA")).astype(float) / 255
    rgb = im[..., :3] * im[..., 3:] + (1 - im[..., 3:])
    ink = np.abs(rgb - rgb[2, 2]).sum(-1) > 0.3  # differs from the corner colour, not faint floor shading
    ys, xs = np.nonzero(ink)
    m = int(0.05 * max(rgb.shape[:2]))
    y0, y1 = max(ys.min() - m, 0), min(ys.max() + m, rgb.shape[0])
    x0, x1 = max(xs.min() - m, 0), min(xs.max() + m, rgb.shape[1])
    Image.fromarray((rgb[y0:y1, x0:x1] * 255).round().astype(np.uint8)).save(dst)
    print(dst, x1 - x0, y1 - y0)
