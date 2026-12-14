# prints "GFSRUN HRRRRUN" (YYYYMMDD/HH): newest GFS cycle whose 168 h file is out, newest HRRR analysis
import datetime as dt, urllib.request
def ok(u):
    try: urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=30); return True
    except Exception: return False
now=dt.datetime.utcnow().replace(minute=0,second=0,microsecond=0)
t=now.replace(hour=now.hour//6*6)
for _ in range(8):
    if ok(f'https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{t:%Y%m%d}/{t:%H}/atmos/gfs.t{t:%H}z.pgrb2.0p25.f168.idx'): break
    t-=dt.timedelta(hours=6)
g=t; t=now
for _ in range(12):
    if ok(f'https://noaa-hrrr-bdp-pds.s3.amazonaws.com/hrrr.{t:%Y%m%d}/conus/hrrr.t{t:%H}z.wrfsfcf00.grib2.idx'): break
    t-=dt.timedelta(hours=1)
print(f'{g:%Y%m%d/%H} {t:%Y%m%d/%H}')
