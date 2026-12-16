#!/usr/bin/env python3
"""Stack Manhattan/QQ panels vertically into one figure (PNG + 300-dpi TIFF).
The x-axis titles ("Chromosome", "Expected -log10(P)") are kept only on the last panel:
the bottom strip of every other panel is trimmed (fraction set by --trim, default 0.11).
Usage: python3 stack_panels.py [--trim 0.11] out_prefix panel1.png panel2.png ..."""
import sys
from PIL import Image
a = sys.argv[1:]; trim = 0.11
if a[0] == "--trim": trim = float(a[1]); a = a[2:]
out, files = a[0], a[1:]
ims = [Image.open(f).convert("RGB") for f in files]
w = max(i.width for i in ims); ims = [i.resize((w, round(i.height * w / i.width))) for i in ims]
ims = [i.crop((0, 0, i.width, round(i.height * (1 - trim)))) if k < len(ims) - 1 else i for k, i in enumerate(ims)]
fig = Image.new("RGB", (w, sum(i.height for i in ims)), "white"); y = 0
for i in ims: fig.paste(i, (0, y)); y += i.height
fig.save(out + ".png", dpi=(300, 300)); fig.save(out + ".tif", dpi=(300, 300), compression="tiff_lzw")
print("saved", out + ".png/.tif", fig.size)
