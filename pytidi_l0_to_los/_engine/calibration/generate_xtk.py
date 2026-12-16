"""Generate one day's compatible XTK files from explicit, reference-free inputs."""
import argparse,datetime as dt,hashlib,json,os,shutil,sys,tempfile
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from .time_offsets import historical_offset,offset_from_pos,validate_offset
from .trend import WhiteTrend
from .xtk import matrices,prepare_inputs,select_profiles

VERSION='01.00'
SCHEMA='tidi-xtk-generator-1'

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for data in iter(lambda:stream.read(1024*1024),b''): h.update(data)
    return h.hexdigest()

def save(path,value): path.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')

def load_config(path):
    path=Path(path).resolve(); raw=path.read_bytes(); config=json.loads(raw)
    allowed={'schema','profile_directory','trend_file','date_policy','coverage_policy','reference_offsets'}
    if set(config)-allowed: raise ValueError(f'Unknown configuration keys: {sorted(set(config)-allowed)}')
    if config.get('schema')!=SCHEMA or config.get('date_policy') not in ('gregorian','strict_source'): raise ValueError('Explicit schema/date policy required')
    policy=config.get('coverage_policy',{}); mode=policy.get('mode')
    if mode=='source_nearest' and set(policy)=={'mode'}: maximum=None
    elif mode=='max_age' and set(policy)=={'mode','seconds'}:
        maximum=policy['seconds']
        if isinstance(maximum,bool) or not isinstance(maximum,(int,float)) or not np.isfinite(maximum) or maximum<0: raise ValueError('Invalid configured trend age limit')
    else: raise ValueError('Choose source_nearest or max_age coverage policy explicitly')
    config['max_age_s']=maximum; config['_path']=path; config['_sha256']=hashlib.sha256(raw).hexdigest()
    for key in ('profile_directory','trend_file'):
        if not isinstance(config.get(key),str) or not config[key]: raise ValueError(f'Missing {key}')
        config[key]=(path.parent/config[key]).resolve()
    if not config['profile_directory'].is_dir() or not config['trend_file'].is_file(): raise FileNotFoundError('Missing profile directory or trend file')
    if not isinstance(config.get('reference_offsets',{}),dict): raise ValueError('reference_offsets must map calibration dates to integer offsets')
    offsets={}
    for key,value in config.get('reference_offsets',{}).items():
        if not key.isdigit() or len(key)!=7: raise ValueError('Reference offset keys must be YYYYDOY')
        code=int(key); year,doy=divmod(code,1000); date=dt.date(year,1,1)+dt.timedelta(days=doy-1)
        if doy<1 or date.year!=year: raise ValueError('Invalid reference offset date')
        offsets[code]=validate_offset(value)
    config['reference_offsets']=offsets
    return config

def _write_file(path,day,configuration,forward,inverse,provenance,created):
    """Use the legacy variable/dimension/type contract; identify Python explicitly."""
    if path.exists(): raise FileExistsError(path)
    code=day.year*1000+day.timetuple().tm_yday
    with netcdf_file(path,'w',version=1) as data:
        attrs=dict(title='cross talk removal model',data_product_type='Calibration Data',mission='TIMED',source='TIDI_PYTHON',software_name='TIDI Python XTK generator',software_version=VERSION,reference_software_version='02.70',product_format_version='01.10',data_product_version=np.int16(5),filter_wheel_config=np.int16(configuration),flight_direction='A',initial_date=np.int32(code),final_date=np.int32(code),ref_temperature=np.float32(0),shift=np.float32(provenance['shifts'][0]),date_created=created.strftime('%Y%j%H%M%S'),created_utc=created.isoformat(timespec='seconds'),input_file=provenance['profiles'][0]['file'],input_files_json=json.dumps([p['file'] for p in provenance['profiles']]),filename=path.name,date_policy=provenance['date_policy'],coverage_policy=json.dumps(provenance['coverage_policy'],sort_keys=True),trend_sha256=provenance['trend']['sha256'],source_model_sha256=provenance['source_model_sha256'],provenance_json=json.dumps(provenance,sort_keys=True,allow_nan=False))
        for name,value in attrs.items(): setattr(data,name,value)
        data.createDimension('nrow',255); data.createDimension('ncol',255)
        for name,values,label in [('distr_matrix',forward,'the light distribution matrix'),('norm_matrix',inverse,'the cross talk removal matrix')]:
            values=np.asarray(values)
            if values.shape!=(255,255) or values.dtype.kind!='f' or values.dtype.itemsize!=4 or not np.all(np.isfinite(values)): raise ValueError('Invalid generated matrix')
            variable=data.createVariable(name,'f',('ncol','nrow')); variable[:]=values; variable.units='unitless'; variable.long_name=label; variable.valid_min=np.float32(-1e5); variable.valid_max=np.float32(1e5); variable.missing_value=np.float32(-9e5)
    # Verify actual persisted values and orientation before a file is published.
    with netcdf_file(path,mmap=False) as data:
        for name,values in [('distr_matrix',forward),('norm_matrix',inverse)]:
            variable=data.variables[name]
            if variable.dimensions!=('ncol','nrow') or not np.array_equal(variable[:],values): raise ValueError('XTK serialization changed matrix data')
        if int(data.filter_wheel_config)!=configuration or int(data.initial_date)!=code: raise ValueError('XTK serialization changed identity')

def process_day(config,day,output,*,gps_utc_offset=None,pos=None):
    """Generate all F03–F06 files atomically. No day-specific file mapping needed."""
    cfg=load_config(config); date=dt.date.fromisoformat(day); output=Path(output)
    if date.isoformat()!=day: raise ValueError('Day must use YYYY-MM-DD')
    if output.exists(): raise FileExistsError(output)
    if (gps_utc_offset is None)==(pos is None): raise ValueError('Supply either POS or an explicit target GPS-UTC offset')
    if pos is None: offset=validate_offset(gps_utc_offset); clock=dict(source='explicit',gps_utc_offset_seconds=offset)
    else:
        pos=Path(pos); pos_hash=sha(pos); offset=offset_from_pos(pos,day); clock=dict(source='POS',file=pos.name,sha256=pos_hash,gps_utc_offset_seconds=offset)
    trend_hash=sha(cfg['trend_file']); model_path=Path(__file__).with_name('scattering_s0270.json'); model_hash=sha(model_path); model=json.loads(model_path.read_text()); trend=WhiteTrend.read(cfg['trend_file']); prepared=[]
    for configuration in (3,4,5,6):
        offsets=dict(cfg['reference_offsets'])
        for path,profile in select_profiles(cfg['profile_directory'],date,configuration):
            code=profile.measurement_date
            if code not in offsets:
                year,doy=divmod(code,1000); offsets[code]=historical_offset(dt.date(year,1,1)+dt.timedelta(days=doy-1))
        inputs=prepare_inputs(cfg['profile_directory'],trend,day,configuration,offset,offsets,max_age_s=cfg['max_age_s'])
        forward,inverse=matrices(inputs,day,configuration,cfg['date_policy'])
        provenance=dict(**inputs['provenance'],date_policy=cfg['date_policy'],coverage_policy=cfg['coverage_policy'],trend=dict(file=cfg['trend_file'].name,sha256=trend_hash),target_clock=clock,reference_offsets={str(k):v for k,v in offsets.items()},source_model_sha256=model['source_sha256'],model_table_sha256=model_hash,generator=dict(name='TIDI Python XTK generator',version=VERSION))
        prepared.append((configuration,forward,inverse,provenance))
    # Check every used input again; concurrent updates never yield mixed products.
    checks={cfg['trend_file']:trend_hash,model_path:model_hash,cfg['_path']:cfg['_sha256']}
    for configuration,forward,inverse,provenance in prepared:
        for profile in provenance['profiles']: checks[cfg['profile_directory']/profile['file']]=profile['sha256']
    if pos is not None: checks[pos]=pos_hash
    if any(sha(path)!=digest for path,digest in checks.items()): raise ValueError('An ancillary input changed during generation')
    output.parent.mkdir(parents=True,exist_ok=True); temporary=Path(tempfile.mkdtemp(prefix='.xtk-',dir=output.parent)); created=dt.datetime.now(dt.timezone.utc); products=[]
    try:
        for configuration,forward,inverse,provenance in prepared:
            code=date.year*1000+date.timetuple().tm_yday; name=f'TIDI_PY_F{configuration:02d}_{code}_YA_P0110_S0100_D005_R01.XTK'; path=temporary/name
            _write_file(path,date,configuration,forward,inverse,provenance,created)
            products.append(dict(filter=configuration,file=name,sha256=sha(path),bytes=path.stat().st_size,provenance=provenance))
        target=prepared[0][3]['target_lookup']; references=[profile['reference_lookup'] for configuration,forward,inverse,provenance in prepared for profile in provenance['profiles']]
        coverage=dict(target_age_seconds=target['age_seconds'],maximum_reference_age_seconds=max(x['age_seconds'] for x in references),maximum_bracket_gap_seconds=max(x['bracket_gap_seconds'] for x in [target]+references),freshness_state=target['freshness_state'],smoothing_window_has_invalid_position=any(x['smoothing_window_has_invalid_position'] for x in [target]+references))
        report=dict(schema=SCHEMA,complete=True,day=day,products=products,configuration=dict(file=cfg['_path'].name,sha256=cfg['_sha256']),independent_native_generation=True,official_observations_used=False,reference_comparison_performed=False,source_model='S0270/D005',generator_version=VERSION,date_policy=cfg['date_policy'],coverage_policy=cfg['coverage_policy'],coverage_summary=coverage,created_utc=created.isoformat(timespec='seconds'),code_sha256={name:sha(Path(__file__).with_name(name)) for name in ['generate_xtk.py','time_offsets.py','xtk.py','trend.py','numerics.py']})
        save(temporary/'completion.json',report)
        if output.exists(): raise FileExistsError(output)
        os.rename(temporary,output)
    finally:
        if temporary.exists(): shutil.rmtree(temporary)
    return report

def verify_output(output):
    output=Path(output); report=json.loads((output/'completion.json').read_text())
    if not report.get('complete') or report.get('schema')!=SCHEMA or sorted(p['filter'] for p in report['products'])!=[3,4,5,6]: raise ValueError('Incomplete XTK publication')
    for product in report['products']:
        path=output/product['file']
        if path.parent!=output or path.suffix!='.XTK' or sha(path)!=product['sha256']: raise ValueError('XTK publication checksum/path mismatch')
        with netcdf_file(path,mmap=False) as data:
            code=dt.date.fromisoformat(report['day']); code=code.year*1000+code.timetuple().tm_yday
            if int(data.initial_date)!=code or int(data.final_date)!=code or int(data.filter_wheel_config)!=product['filter']: raise ValueError('Wrong published XTK identity')
            for name in ('distr_matrix','norm_matrix'):
                v=data.variables[name]
                if v.shape!=(255,255) or v.dimensions!=('ncol','nrow') or v.typecode()!='f' or not np.all(np.isfinite(v[:])): raise ValueError('Invalid published XTK schema')
    return dict(complete=True,day=report['day'],files=4,all_hashes_verified=True)

def deny_official(event,args):
    if event!='open' or not isinstance(args[0],(str,bytes,os.PathLike)): return
    path=str(args[0]).upper()
    if path.endswith(('.LOS','.LOS-TMP','.LOS-TMP-SPEC','.PSTAT')) or '/PSTAT/' in path: raise PermissionError('Official observations are excluded from XTK generation')

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--config',type=Path,required=True); p.add_argument('--day',required=True); p.add_argument('--output',type=Path,required=True)
    clock=p.add_mutually_exclusive_group(required=True); clock.add_argument('--pos',type=Path); clock.add_argument('--gps-utc-offset',type=int)
    args=p.parse_args(); sys.addaudithook(deny_official)
    result=process_day(args.config,args.day,args.output,gps_utc_offset=args.gps_utc_offset,pos=args.pos)
    print(json.dumps(dict(day=result['day'],output=str(args.output),files=4,coverage=result['coverage_summary'],verification=verify_output(args.output)),indent=2))

if __name__=='__main__': main()
