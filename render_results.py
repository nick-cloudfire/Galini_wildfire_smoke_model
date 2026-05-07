from osgeo import gdal
import numpy as np
import os
import sys
import re

def parse_namelist(filepath):
    result = {}
    with open(filepath) as f:
        text = f.read()
    for line in text.splitlines():
        line = line.split('!')[0].strip()
        m = re.match(r'(\w+)\s*=\s*(.+)', line)
        if m:
            key = m.group(1).upper()
            val = m.group(2).strip().rstrip(',').strip()
            if val.startswith("'") and val.endswith("'"):
                val = val[1:-1]
            elif val.startswith('"') and val.endswith('"'):
                val = val[1:-1]
            result[key] = val
    return result

if len(sys.argv) < 2:
    print('Usage: render_results.py <galini_input_file>')
    sys.exit(1)

input_file = os.path.abspath(sys.argv[1])
input_dir  = os.path.dirname(input_file)

params      = parse_namelist(input_file)
outputs_dir = params.get('OUTPUTS_DIR', './galini/').rstrip('/')
here        = os.path.normpath(os.path.join(input_dir, outputs_dir))
TIMESTEP_S  = float(params.get('TIMESTEP', 10.0))

print(f'Output directory: {here}')
print(f'Timestep: {TIMESTEP_S} s')
print('Importing rasters')

files = {
    'conc':        gdal.Open(os.path.join(here, 'galini.tif')),
    'flaming':     gdal.Open(os.path.join(here, 'flaming_mult.tif')),
    'smoldering':  gdal.Open(os.path.join(here, 'smoldering_mult.tif')),
}

NODATA = -9999
nbands = files['conc'].RasterCount

def raster_max(ds):
    vals = [ds.GetRasterBand(b+1).ReadAsArray() for b in range(ds.RasterCount)]
    data = np.concatenate([v[v != NODATA] for v in vals])
    return float(data.max()) if data.size > 0 else 1.0

maxes = {
    "conc":        raster_max(files['conc']),
    "flaming":     raster_max(files['flaming']),
    "smoldering":  raster_max(files['smoldering']),
}

from PIL import Image, ImageDraw, ImageFont
import matplotlib.cm as cm
from matplotlib import colormaps

cmap_hot    = colormaps['hot']
cmap_greens = colormaps['Greens']
cmap_blues  = colormaps['Blues']

print('Pregenerating Colormaps')

w = files['conc'].RasterXSize
h = files['conc'].RasterYSize

def to_rgba(ds, band_idx, vmax, cmap, variable_alpha):
    arr = ds.GetRasterBand(band_idx).ReadAsArray().astype(np.float32)
    arr[arr == NODATA] = 0.0
    normed = np.clip(arr/vmax, 0,1)
    rgba = (cmap(normed)*255).astype(np.uint8)
    if variable_alpha:
        rgba[:,:,3] = (normed*255).astype(np.uint8)
    else:
        rgba[:,:,3] = np.where(arr > 0, 255, 0).astype(np.uint8)
    return Image.fromarray(rgba, 'RGBA')

import matplotlib.pyplot as plt
import matplotlib.animation as animation

print('Generating Frames')

fig, ax = plt.subplots(figsize=(1920 / 100, 1080 / 100), dpi=100)
ax.axis('off')
fig.tight_layout()
from matplotlib.colors import Normalize
import matplotlib.colorbar as cbar

norm = Normalize(vmin=0, vmax=300)
sm = cm.ScalarMappable(norm=norm, cmap=cmap_hot) # type: ignore[attr-defined]
sm.set_array([])

cbar_obj = fig.colorbar(sm, ax=ax, fraction=0.046, pad=0.04)
cbar_obj.set_label("Concentration")

def make_frame(b):
    frame = Image.new('RGBA', (w, h), (255, 255, 255, 255))
    frame = Image.alpha_composite(frame, to_rgba(files['conc'],       b, maxes['conc'],       cmap_hot,    True))
    frame = Image.alpha_composite(frame, to_rgba(files['flaming'],    b, maxes['flaming'],    cmap_greens, False))
    frame = Image.alpha_composite(frame, to_rgba(files['smoldering'], b, maxes['smoldering'], cmap_blues,  False))
    return np.array(frame.convert('RGB'))

im = ax.imshow(make_frame(1))

timestamp = ax.text(
    0.02, 0.97, f't = 0 s',
    transform=ax.transAxes, fontsize=14, color='white', fontweight='bold',
    va='top', ha='left',
    bbox=dict(facecolor='black', alpha=0.5, edgecolor='none', pad=3),
)

def update(b):
    im.set_data(make_frame(b + 1))
    timestamp.set_text(f't = {b * TIMESTEP_S} s')
    return [im, timestamp]

print('Rendering')

anim = animation.FuncAnimation(fig, update, frames=nbands, interval=100, blit=True)

anim.save(os.path.join(here, 'galini_output.mp4'), writer=animation.FFMpegWriter(fps=10))