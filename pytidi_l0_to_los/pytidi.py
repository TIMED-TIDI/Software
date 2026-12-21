"""Set up PyTIDI once, then process one UTC date at a time."""
import argparse
from datetime import date, timedelta
import json
import os
from pathlib import Path
import tempfile
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "_engine"))


def setup(args):
    from prepare_resources import prepare
    site = args.site.resolve()
    if site.exists():
        raise ValueError(f'{site} already exists. Edit its JSON files or choose another --site directory.')
    ref = args.reference.resolve()
    configs = {name: json.loads((ROOT / 'config' / name).read_text())
               for name in ('site.json', 'native_site.json', 'xtk.json')}
    main = configs["site.json"]
    native = configs["native_site.json"]
    xtk = configs["xtk.json"]
    for config, keys in [(main, ('bin_index', 'seed_history', 'iers_b', 'leap_seconds')),
                         (native, ('cpf', 'shp')), (xtk, ('trend_file', 'profile_directory'))]:
        for key in keys:
            config[key] = str((ref / 'config' / config[key]).resolve())
    if args.history is not None:
        main['seed_history'] = xtk['trend_file'] = str(args.history.resolve())
    if args.iers_b is not None:
        main['iers_b'] = str(args.iers_b.resolve())
    if args.leap_seconds is not None:
        main['leap_seconds'] = str(args.leap_seconds.resolve())
    native.update(tl0_directory=str(args.l0.resolve()), pos_directory=str(args.pos.resolve()))
    prepare(ref)
    from daily.run import load_site
    site.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=site.parent) as temp:
        draft = Path(temp) / 'site'
        draft.mkdir()
        for name, values in configs.items():
            (draft / name).write_text(json.dumps(values, indent=2) + '\n')
        load_site(draft / 'site.json')
        draft.rename(site)
    print(f'Configuration saved in {site}')


def run(args):
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    from daily.run import advance_day
    day = args.day
    if day.year > 2014 and not args.archived_f03:
        raise ValueError('For dates after 2014, review the F03 note in the README. Use --archived-f03 to select the archived reference behavior.')
    policy = 'archived_s0704_fresh_process' if args.archived_f03 else 'require_supported_year'
    cutoff = day + timedelta(days=3)
    site = args.site / 'site.json'
    if not site.is_file():
        raise ValueError(f'Missing {site}. Run the setup command first.')
    result = advance_day(site, day.isoformat(), args.state, cutoff.isoformat(), policy)
    if result['state'] != 'complete':
        raise ValueError(f"{day}: {result['state']}. {result.get('reason', '')}")
    print((args.state / result['delivery'] / 'los' / result['result']['filename']).resolve())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(dest='command', required=True)
    init = commands.add_parser('setup', help='Connect the reference files and data directories')
    init.add_argument('--reference', default=ROOT / 'reference', type=Path, help='Reference directory (default: bundled reference/)')
    init.add_argument('--history', type=Path, help='Override the starting white-light history')
    init.add_argument('--iers-b', type=Path, help='Override the Earth-orientation table')
    init.add_argument('--leap-seconds', type=Path, help='Override the leap-second table')
    init.add_argument('--l0', required=True, type=Path, help='Raw telemetry directory')
    init.add_argument('--pos', required=True, type=Path, help='Spacecraft position and attitude directory')
    process = commands.add_parser('run', help='Produce one daily line-of-sight file')
    process.add_argument('day', type=date.fromisoformat, metavar='YYYY-MM-DD')
    process.add_argument('--state', type=Path, default=Path('state'), help='Processing history and outputs (default: ./state)')
    process.add_argument('--archived-f03', action='store_true', help='Select the archived F03 reference behavior for recent dates')
    for cmd in (init, process):
        cmd.add_argument('--site', type=Path, default=Path('site'), help='Local configuration directory (default: ./site)')
    args = p.parse_args()
    try:
        (setup if args.command == 'setup' else run)(args)
    except (OSError, ValueError) as exc:
        p.exit(2, f'{exc}\n')


if __name__ == '__main__':
    main()
