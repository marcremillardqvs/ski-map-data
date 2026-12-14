# Ski Map live data

Rebuilds the snow and weather files for the Ski Map app every 3 hours (GitHub Actions) and serves them on GitHub Pages.

Sources: NOAA GFS 0.25° and HRRR (AWS Open Data), NOAA GHCN-Daily station snow depth. Resort list: OpenSkiMap / OpenSkiStats (© OpenStreetMap contributors, ODbL).

Run locally: `OUT=site WORK=work bash pipeline/update.sh`
