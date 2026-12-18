#!/usr/bin/env bash
# Rebuilds the live snow + weather files. Needs: gdal-bin, curl, python3 with numpy scipy pillow rasterio pygrib.
# OUT = folder that receives resorts.json, meta.json, g_*.png, snow_*.png ; WORK = scratch
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
export OUT=${OUT:-$PWD/site} WORK=${WORK:-$PWD/work}
mkdir -p "$OUT" "$WORK/grib" "$WORK/ghcn"
cp "$HERE/base/resorts.json" "$HERE/base/meta.json" "$OUT/"
read GFS HRRR < <(python3 "$HERE/latest_runs.py")
echo "GFS run $GFS, HRRR run $HRRR"
# HRRR 3 km snow depth analysis (US + southern Canada)
d=${HRRR%/*}; h=${HRRR#*/}
B=https://noaa-hrrr-bdp-pds.s3.amazonaws.com/hrrr.$d/conus/hrrr.t${h}z.wrfsfcf00.grib2
idx=$(curl -sSf "$B.idx"); line=$(echo "$idx" | grep -n ':SNOD:surface:anl:' | cut -d: -f1)
s=$(echo "$idx" | sed -n "${line}p" | cut -d: -f2); e=$(echo "$idx" | sed -n "$((line+1))p" | cut -d: -f2)
curl -sSf -r $s-$((e-1)) -o "$WORK/grib/hrrr_snod.grb2" "$B"
gdalwarp -q -overwrite -t_srs EPSG:4326 -te -134.1 21.1 -60.9 53.0 -tr 0.03 0.03 -r bilinear -dstnodata -1 "$WORK/grib/hrrr_snod.grb2" "$WORK/grib/hrrr_ll.tif"
python3 "$HERE/hrrr_img.py"; python3 "$HERE/hrrr_w.py"
# GFS 0.25 deg: depth, snowfall, temperature, wind -> grids + per-resort values
python3 "$HERE/snow2.py" "$GFS"
# measured snow depth at weather stations (GHCN-Daily, last days)
# NOAA's yearly file can lag by days, so take the last 14 days of it; if it fails, keep the uncorrected map
stations_step(){
  Y=$(date -u +%Y); CUT=$(date -u -d '14 days ago' +%Y%m%d); Y0=${CUT:0:4}
  curl -sSf -o "$WORK/ghcn/stations.txt" https://noaa-ghcn-pds.s3.amazonaws.com/ghcnd-stations.txt
  : > "$WORK/ghcn/snwd_dec.csv"
  for y in $(echo $Y0 $Y | tr ' ' '\n' | sort -u); do
    curl -sSf https://noaa-ghcn-pds.s3.amazonaws.com/csv.gz/by_year/$y.csv.gz | gunzip -c | awk -F, -v c=$CUT '$3=="SNWD" && $2>=c' >> "$WORK/ghcn/snwd_dec.csv"
  done
  python3 "$HERE/stations.py" && python3 "$HERE/station_corr.py"
}
stations_step || echo "::warning::Station snow reports unavailable this run; snow map not station-corrected"
# rain and ice risk, applied to the index
rm -f "$WORK/resorts_pre_ice.json"; python3 "$HERE/ice.py" "$GFS"
python3 - <<'PY'
import json,os,datetime as dt
p=os.environ['OUT']+'/meta.json'; m=json.load(open(p)); m['built']=dt.datetime.utcnow().strftime('%Y-%m-%d %H:%M'); json.dump(m,open(p,'w'))
PY
echo done; ls "$OUT" | wc -l
