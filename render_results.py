from osgeo import gdal
import numpy as np

print('Importing rasters')

files = {
    'conc': gdal.Open('out/galini.tif'),
    'flaming': gdal.Open('out/flaming_mult.tif'),
    'smoldering': gdal.Open('out/smoldering_mult.tif')
}

NODATA = -9999
nbands = files['conc'].RasterCount

maxes = {
    "conc": 0,
    "flaming": 1,
    "smoldering": 1,
}
print('Computing Concentration Maximum')

vals=[]
for i in range(1,files['conc'].RasterCount + 1):
    arr = files['conc'].GetRasterBand(i).ReadAsArray().astype(np.float32)
    valid = arr[arr != NODATA]
    if len(valid): vals.append(valid.max())
maxes['conc'] = max(vals)

from PIL import Image, ImageDraw, ImageFont
import matplotlib.cm as cm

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

fig, ax = plt.subplots(figsize=(w / 100, h / 100), dpi=200)
ax.axis('off')
fig.tight_layout(pad=0)

def make_frame(b):
    frame = Image.new('RGBA', (w, h), (255, 255, 255, 255))
    frame = Image.alpha_composite(frame, to_rgba(files['flaming'],    b, maxes['flaming'],    cm.Greens, False))
    frame = Image.alpha_composite(frame, to_rgba(files['smoldering'], b, maxes['smoldering'], cm.Reds,   False))
    frame = Image.alpha_composite(frame, to_rgba(files['conc'],       b, maxes['conc'],       cm.hot,    True))
    return np.array(frame.convert('RGB'))

im = ax.imshow(make_frame(1))

def update(b):
    im.set_data(make_frame(b + 1))
    return [im]

print('Rendering')

anim = animation.FuncAnimation(fig, update, frames=nbands, interval=100, blit=True)

anim.save('galini_output.mp4', writer=animation.FFMpegWriter(fps=10))