# PyTIDI — from raw TIDI measurements to winds

PyTIDI is a ground-up Python rewrite of the Level 0 to Level 1 processing for the TIMED Doppler Interferometer (TIDI). Give it a date, and it turns the instrument’s raw measurements into a daily file of upper-atmosphere winds. Each wind tells you how fast the air was moving toward or away from one of TIDI’s four telescopes.

The code reads the spectra sent down by the instrument, calibrates them, fits the airglow signal, and uses the spacecraft’s position and pointing to locate each observation. It applies the daily wind correction and writes a line-of-sight (LOS) file with the winds, locations, and quality flags. The processing is written in Python and uses NumPy, SciPy and Astropy. You don’t need a Fortran compiler.

## What you need

- **Python 3.11** and a writable copy of this folder. Run the commands below from this folder in a Linux or macOS shell.
- **Raw telemetry (TL0) and spacecraft position and attitude files (POS).** For one output date, have both types available from three days before through three days after. The extra days supply calibration history and observations that cross midnight. Keep the preceding day available too when processing a day in isolation. Some incoming observations need one more day of white-light history.
- **Reference files.** The distribution includes the fixed instrument and calibration tables in `reference/` and `_engine/`. It also includes a white-light history through April 30, 2026 and the astronomy tables used for the May test. The astronomy tables must cover the dates you process. See [Reference files](reference/README.md) for what’s included and when to replace it.

## Set up once

Create an environment and install the Python libraries:

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
```

Then tell PyTIDI where your files live. Replace the two example paths with your own.

```sh
python pytidi.py setup --l0 /data/tidi/level0 --pos /data/tidi/pos
```

Setup checks the fixed reference files and saves your paths in `site/`. If you have a newer white-light history or astronomy tables, use `--history`, `--iers-b` or `--leap-seconds` with setup. The three JSON files under `site/` hold the settings in case you need to edit them later. Run `python -m unittest -v test_smoke` to check the installation without processing a day.

## Run one day

```sh
python pytidi.py run 2009-01-02
```

For this example, you need input files from December 30 through January 5. PyTIDI uses January 5 as the calibration cutoff and prints the full path to the finished January 2 LOS file. It keeps processing history and outputs under `state/`. Use that same directory for the next day. In a new shell, activate the environment again with `. .venv/bin/activate`.

For dates after 2014, there’s one scientific choice to make. The old software didn’t specify how to extend the F03 filter’s wind reference to those years. Our May 2026 test used the archived program’s behavior. If you choose that assumption, run, for example, `python pytidi.py run 2026-05-01 --archived-f03`. The physical calibration of F03 for recent years is still unverified.

## How calibration works

The run fits white-light lamp measurements directly from raw telemetry. If a sequence starts before midnight and the fit needs its bias measurements, PyTIDI checks the preceding raw file. It keeps each measurement on its own UTC date. The code uses the supplied history up to the start of its continuous raw calibration coverage and rebuilds the smoothed history using only measurements available by the cutoff. The same dated history can seed earlier runs when it covers their required historical reference dates.

The run also builds the daily backgrounds, cross-talk and wind-zero corrections and reuses verified work in `state/`. Keep processing successive days with the same state directory so the white-light history can carry forward.

## Reading the output

Start with `s`, the wind in metres per second. For a first look at good winds, select rows with `p_status == 0` and `data_ok == 'T'`. The file keeps flagged observations too. A row can contain a fitted wind and still have bad telemetry. In that case you may see `p_status = -99`, meaning that PyTIDI withheld a good status.

This is an engineering preview. In a five-day May 2026 comparison, most winds accepted by both PyTIDI and the official processor agreed within 5 m/s for the O₂ filters and 20 m/s for the red and green filters. The green-line differences grew on the nightside. To compare the same observation in two files, match GPS seconds (`time`), milliseconds (`ms_time`), and telescope (`tel_id`). The printed UTC times differed by three seconds in those May files even when the GPS times matched exactly.

See [Known issues and planned work](KNOWN_ISSUES.md) for current limitations and follow-up work.

## Finding your way around the code

Run `pytidi.py` for setup and daily processing. The templates are in `config/`, and the reusable reference files are in `reference/`. The processing code is under `_engine/`. Start with `daily/run.py` for the sequence, `calibration/` for calibration, `retrieval/` for the wind fit and `delivery/` for the finished LOS file.
