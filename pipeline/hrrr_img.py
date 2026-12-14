import os, numpy as np, rasterio
from PIL import Image
with rasterio.open(os.environ['WORK']+'/grib/hrrr_ll.tif') as s: H=s.read(1)
q=np.where(H<0,255,np.clip(np.round(H*100/2),0,254)).astype(np.uint8)
Image.fromarray(q,'L').save(os.environ['OUT']+'/snow_hrrr.png',optimize=True)
