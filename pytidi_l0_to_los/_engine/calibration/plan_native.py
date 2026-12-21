"""Build native-day manifests from reusable directories and explicit revision choices."""
import argparse,datetime as dt,hashlib,json,os,re,tempfile
from pathlib import Path
from .generate_xtk import sha,save,load_config as xtk_config
from .time_offsets import offset_from_pos

SCHEMA='tidi-native-site-1'
TL0=re.compile(r'^TIDI_[^_]+_(\d{7})\d{6}_\d{13}_[^_]+\.TL0$',re.I)
POS=re.compile(r'^MDC__?(\d{7})_.*\.pos$',re.I)

def iso(value):
    date=dt.date.fromisoformat(value)
    if date.isoformat()!=value: raise ValueError('Dates must use YYYY-MM-DD')
    return date

def nominal(code):
    year,doy=divmod(int(code),1000); date=dt.date(year,1,1)+dt.timedelta(days=doy-1)
    if doy<1 or date.year!=year: raise ValueError('Invalid nominal filename date')
    return date.isoformat()

def load_site(path):
    path=Path(path).resolve(); encoded=path.read_bytes(); config=json.loads(encoded)
    keys={'schema','tl0_directory','pos_directory','cpf','shp','xtk_config','binning_table_ids','input_overrides'}
    if set(config)-keys or config.get('schema')!=SCHEMA: raise ValueError('Unknown native site schema/roles')
    for key in ('tl0_directory','pos_directory','cpf','shp','xtk_config'):
        if not isinstance(config.get(key),str): raise ValueError(f'Missing {key}')
        config[key]=(path.parent/config[key]).resolve()
        if not (config[key].is_dir() if key.endswith('_directory') else config[key].is_file()): raise FileNotFoundError(config[key])
    tables=config.get('binning_table_ids')
    if not isinstance(tables,list) or not tables or any(isinstance(v,bool) or not isinstance(v,int) for v in tables) or len(tables)!=len(set(tables)): raise ValueError('Explicit unique binning table IDs required')
    overrides=config.get('input_overrides',{})
    if not isinstance(overrides,dict): raise ValueError('input_overrides must be an explicit date/role mapping')
    for day,roles in overrides.items():
        iso(day)
        if not isinstance(roles,dict) or not roles or set(roles)-{'tl0','pos'}: raise ValueError('Only explicit TL0/POS revision overrides are permitted')
        overrides[day]={role:(path.parent/value).resolve() for role,value in roles.items()}
    config['input_overrides']=overrides; config['_path']=path; config['_sha256']=hashlib.sha256(encoded).hexdigest()
    xtk_config(config['xtk_config'])
    return config

def index_files(directory,role):
    pattern=TL0 if role=='tl0' else POS; result={}
    for path in sorted(directory.rglob('*')):
        if not path.is_file() or path.suffix.lower()!=('.tl0' if role=='tl0' else '.pos'): continue
        match=pattern.fullmatch(path.name)
        if not match: continue  # Unrecognized names are not certified as another day.
        result.setdefault(nominal(match.group(1)),[]).append(path.resolve())
    return result

def select(paths,override,role,day):
    paths=sorted(set(paths)); expected=TL0 if role=='tl0' else POS
    if override is not None:
        if not override.is_file(): raise FileNotFoundError(override)
        match=expected.fullmatch(override.name)
        if not match or nominal(match.group(1))!=day: raise ValueError('Revision override nominal date/type differs from requested input')
        paths=list(dict.fromkeys(paths+[override])); selected=override; method='explicit_revision_override'
    elif not paths: return None,dict(state='missing',role=role)
    elif len(paths)==1: selected=paths[0]; method='unique_nominal_filename'
    else:
        hashes={sha(p) for p in paths}
        if len(hashes)!=1: raise ValueError(f'Ambiguous {role} revisions for {day}; provide a reviewed input_overrides choice')
        selected=paths[0]; method='byte_identical_duplicates_lexical_choice'
    return selected,dict(state='selected',role=role,file=selected.name,sha256=sha(selected),method=method,candidate_files=[p.name for p in paths])

def plan(site,requested,output,*,require_neighbors=False):
    """Plan files only; native producer independently validates packets before fitting."""
    config=load_site(site); output=Path(output).resolve(); core=sorted({iso(day) for day in requested})
    if not core: raise ValueError('At least one requested day is required')
    if output.exists(): raise FileExistsError(output)
    days=sorted({day+dt.timedelta(days=offset) for day in core for offset in (-1,0,1)}); indices={role:index_files(config[role+'_directory'],role) for role in ('tl0','pos')}; rows=[]; readiness=[]
    for date in days:
        day=date.isoformat(); chosen={}; roles=[]; overrides=config['input_overrides'].get(day,{})
        for role in ('tl0','pos'):
            selected,receipt=select(indices[role].get(day,[]),overrides.get(role),role,day); roles.append(receipt)
            if selected is not None: chosen[role]=selected
        required=date in core; complete=len(chosen)==2
        if not complete and (required or require_neighbors): raise FileNotFoundError(f'Missing native {"core" if required else "support"} inputs for {day}: {[r["role"] for r in roles if r["state"]=="missing"]}')
        offset=offset_from_pos(chosen['pos'],day) if complete else None
        readiness.append(dict(day=day,role='core' if required else 'support',state='planned' if complete else 'missing_or_partial_support',gps_utc_offset_seconds=offset,inputs=roles))
        if complete: rows.append(dict(date=day,**{role:os.path.relpath(path,output) for role,path in chosen.items()}))
    native=dict(schema='tidi-native-generated-day-1',**{key:os.path.relpath(config[key],output) for key in ('cpf','shp','xtk_config')},binning_table_ids=config['binning_table_ids'],days=rows)
    if sha(site)!=config['_sha256']: raise ValueError('Site configuration changed during planning')
    for receipt in readiness:
        for item in receipt['inputs']:
            if item['state']!='selected': continue
            role=item['role']; row=next(r for r in rows if r['date']==receipt['day']) if receipt['state']=='planned' else None
            path=(output/row[role]).resolve() if row is not None else select(indices[role].get(receipt['day'],[]),config['input_overrides'].get(receipt['day'],{}).get(role),role,receipt['day'])[0]
            if sha(path)!=item['sha256']: raise ValueError('Native input changed while planning')
    report=dict(schema='tidi-native-input-plan-1',complete=True,requested_days=[d.isoformat() for d in core],readiness=readiness,site=dict(file=config['_path'].name,sha256=config['_sha256']),packet_structure_validated=False,physical_calibration_validity_certified=False,manifest_file='native_inputs.json',generated_per_run_manifest=True,manual_per_day_mapping_required=False,missing_neighbors_explicit=True)
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.native-plan-',dir=output.parent) as temporary:
        stage=Path(temporary)/'ready'; stage.mkdir(); save(stage/'native_inputs.json',native); report['manifest_sha256']=sha(stage/'native_inputs.json'); save(stage/'completion.json',report)
        if output.exists(): raise FileExistsError(output)
        os.rename(stage,output)
    return report

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--site',type=Path,required=True); p.add_argument('--day',nargs='+',required=True); p.add_argument('--output',type=Path,required=True); p.add_argument('--require-neighbors',action='store_true'); a=p.parse_args()
    result=plan(a.site,a.day,a.output,require_neighbors=a.require_neighbors); print(json.dumps(dict(requested_days=result['requested_days'],planned_days=len(result['readiness']),manifest=str(a.output/result['manifest_file']),missing_support=sum(r['state']!='planned' for r in result['readiness'])),indent=2))

if __name__=='__main__': main()
