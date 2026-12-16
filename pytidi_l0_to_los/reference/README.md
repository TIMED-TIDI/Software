# PyTIDI reference files

These files let you set up PyTIDI with just the raw telemetry and spacecraft position and attitude directories.

- `calibration/bins/` defines detector binning. `calibration/instrument/` contains the instrument calibration parameters.
- `calibration/background/` contains the reusable background shape and `calibration/profiles/` holds the dated baseline cross-talk profiles. PyTIDI computes the daily background and cross-talk files using these inputs.
- `calibration/white/smooth_wft_FWC12.cdf` is the 9,075-record April 30, 2026 startup history. It derives from the TIDI team’s history, with the boundary smoothed again using measurements through April only. PyTIDI can use earlier measurements in the same file for historical runs. The May fits are generated during the run.
- `astronomy/` contains the Earth-orientation and leap-second files from the `astropy-iers-data` wheel version `0.2026.11.16.0.37.44`. The Earth-orientation series ends October 9, 2026. The leap-second file lists an expiration of June 28, 2027. Use the setup options to supply current tables when needed.
- `../_engine/` includes three fixed runtime resources. They are the 3519AC instrument definition, the S0270 scattering model, and the legacy magnetic-model coefficients read from `sfc_conv.F`. The Python code reads these coefficients as data.

The file `SHA256SUMS` records the tested versions of the included reference files.
