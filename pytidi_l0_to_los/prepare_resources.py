"""Stage the three fixed mission resources from a PyTIDI reference distribution."""
import argparse
import hashlib
import os
from pathlib import Path
import tempfile

ROOT = Path(__file__).resolve().parent / "_engine"
RESOURCES = {
    '3519AC_InstParam.txt': 'd6063f74a34fb097636f47eca0fa25cc90968765101f20935c77c5efb89d45c0',
    'calibration/scattering_s0270.json': 'c55716503bdf930a7464130f93926f18c3a3c3917ef08fadec59fa985190aef0',
    'original_official_retrieve_dirs/retrieveS0704/sfc_conv.F': 'ac7d85350c304a8770f1637b306673562c4e0033dfe5bfcd1241323e02b376dc',
}

def prepare(source):
    pending = {}
    for name, expected in RESOURCES.items():
        dest = ROOT / name
        original = name.replace('calibration/scattering_s0270.json', 'tidi_ancillary/scattering_s0270.json')
        path = dest if dest.exists() else source / original
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f'Unexpected resource checksum for {path}')
        if not dest.exists():
            pending[dest] = data
    for dest, data in pending.items():
        dest.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=dest.parent) as tmp:
            tmp.write(data)
            tmp.flush()
            os.link(tmp.name, dest)
    print('Verified three mission resources.')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference_directory', type=Path)
    prepare(parser.parse_args().reference_directory)
