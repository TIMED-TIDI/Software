"""Immutable stage cache and atomic progress; paths are local configuration."""
import contextlib,hashlib,json,os,tempfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
def sha(path):
    value=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda:stream.read(1048576),b''): value.update(chunk)
    return value.hexdigest()

def fingerprint(value): return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def read(path): return json.loads(Path(path).read_text())
def save(path,value):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    fd,name=tempfile.mkstemp(prefix='.'+path.name,dir=path.parent)
    try:
        with os.fdopen(fd,'w') as stream:
            json.dump(value,stream,sort_keys=True,indent=2,allow_nan=False); stream.write('\n'); stream.flush(); os.fsync(stream.fileno())
        os.replace(name,path)
    finally:
        if os.path.exists(name): os.unlink(name)

@contextlib.contextmanager
def lock(directory):
    """OS releases the advisory lock after interruption; no stale lock deletion."""
    import fcntl
    directory=Path(directory); directory.mkdir(parents=True,exist_ok=True)
    with (directory/'.lock').open('a') as stream:
        try: fcntl.flock(stream,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError: raise RuntimeError('Another incremental invocation owns this state directory')
        try: yield
        finally: fcntl.flock(stream,fcntl.LOCK_UN)

def verify(directory,identity=None):
    directory=Path(directory); report=read(directory/'stage.json')
    if not report.get('complete') or identity is not None and report['identity']!=identity: raise ValueError('Cached stage identity differs')
    for name,digest in report['files_sha256'].items():
        path=(directory/name).resolve()
        if not path.is_relative_to(directory.resolve()) or sha(path)!=digest: raise ValueError(f'Cached stage changed: {name}')
    actual={str(p.relative_to(directory)) for p in directory.rglob('*') if p.is_file() and p.name!='stage.json'}
    if actual!=set(report['files_sha256']): raise ValueError('Cached stage file set changed')
    return report

def stage(state,kind,identity,producer):
    """Only completed, verified stages are reused; a failed build leaves no receipt."""
    base=Path(state)/'cache'/kind; key=fingerprint(identity); output=base/key
    if output.exists(): return output,verify(output,identity),True
    base.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.stage-',dir=base) as temporary:
        work=Path(temporary)/'result'; work.mkdir(); result=producer(work)
        files={str(p.relative_to(work)):sha(p) for p in sorted(work.rglob('*')) if p.is_file()}
        report=dict(complete=True,identity=identity,result=result,files_sha256=files)
        save(work/'stage.json',report)
        if output.exists(): raise FileExistsError('Concurrent publication without state lock')
        os.rename(work,output)
    return output,verify(output,identity),False

def code_identity():
    """Hash operational modules and source-derived runtime definitions only."""
    names = {p for p in ROOT.rglob('*.py') if not p.name.startswith('test_')}
    for name in ('3519AC_InstParam.txt','los_format/schema.json','calibration/scattering_s0270.json','calibration/wind_coefficients_source.json','original_official_retrieve_dirs/retrieveS0704/sfc_conv.F'):
        names.add(ROOT/name)
    return {str(p.relative_to(ROOT)):sha(p) for p in sorted(names)}
