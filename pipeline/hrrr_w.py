import os
# weight for blending the 3 km US model into the global one: 1 well inside its area, fading to 0 over ~3 degrees at its edge
import numpy as np, rasterio
from scipy.ndimage import distance_transform_edt
from PIL import Image
with rasterio.open(os.environ['WORK']+'/grib/hrrr_ll.tif') as s: H=s.read(1)
d=distance_transform_edt(H>=0)
w=np.clip(d/100.0,0,1); w=w*w*(3-2*w)   # smooth step
Image.fromarray(np.round(w*255).astype(np.uint8),'L').save(os.environ['OUT']+'/snow_hrrrw.png',optimize=True)
np.save(os.environ['WORK']+'/grib/hrrr_w.npy',w.astype(np.float32))
print('ok')
