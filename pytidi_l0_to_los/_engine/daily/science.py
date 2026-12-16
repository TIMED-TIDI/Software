"""Scoped adapters around the frozen native science and ancillary producers."""
import contextlib,json,shutil
from functools import partial
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from calibration import native_day as nd
from nominal.inputs import merge_science,merge_housekeeping,merge_pos,utc
from .storage import read,save,sha

def save_arrays(path,fields):
    if any(np.asarray(v).dtype.kind=='O' for v in fields.values()): raise ValueError('Object arrays are not a portable cache format')
    np.savez_compressed(path,**fields)

def load_arrays(path):
    with np.load(path,allow_pickle=False) as data: return {k:data[k] for k in data.files}

def context_days(config,target):
    config=nd.load_config(config); date=__import__('datetime').date.fromisoformat(target)
    return [dict(d) for d in config['days'] if abs((__import__('datetime').date.fromisoformat(d['date'])-date).days)<=1]

def enrich_identity(raw,science,owners,days):
    packet=np.asarray(raw['packet_index'],int)
    raw.update(flight_direction=np.asarray(raw['flight_dir']).copy(),table_index=science['exposure_count'][packet].astype('i4')+1,exposure_count=science['exposure_count'][packet].astype('i4'),source_packet_index=np.array([owners[p][3] for p in packet],'i4'),source_nominal_date=np.array([days[owners[p][2]]['date'] for p in packet]),packet_uid=np.array([f'0:{owners[p][0]}:{owners[p][1]}:{owners[p][4]}' for p in packet]))
    return raw

def capture_day(config,target,output,reference_policy,context_dependencies=None):
    """Retain a compressed preliminary cache and generated support after verified run.

    All callbacks are restored even on failure. The frozen producer's input
    allowlist, inventory, fitting, coefficients and completion checks run intact.
    """
    import inspect
    if 'sensitivity_index' not in inspect.signature(nd.preserved.pipeline.calibrate_spectra).parameters: raise RuntimeError('Older same-name calibration module was imported first; start a fresh python -m daily.run process')
    output=Path(output); captured={}; ancillary={}; originals=[]; completed=0
    def replace(module,name,value): originals.append((module,name,getattr(module,name))); setattr(module,name,value)
    original_write=nd.preserved.stage.write_product; original_bgd=nd.bgd.process_file; original_xtk=nd.xtk.process_day
    def writing(path,fields,kind):
        result=original_write(path,fields,kind)
        if kind=='preliminary': captured.update({k:np.asarray(v) for k,v in fields.items()})
        return result
    def background(*args,**kwargs):
        report=original_bgd(*args,**kwargs); folder=Path(args[2]); ancillary.setdefault(kwargs['day'],{})['bgd']=(report['file'],(folder/report['file']).read_bytes()); return report
    def crosstalk(*args,**kwargs):
        report=original_xtk(*args,**kwargs); folder=Path(args[2]); ancillary.setdefault(args[1],{})['xtk']={p['filter']:(p['file'],(folder/p['file']).read_bytes()) for p in report['products']}; return report
    original_geometry=nd.preserved.pipeline.geometry_for_packet
    def progress(*args,**kwargs):
        nonlocal completed
        try: return original_geometry(*args,**kwargs)
        finally:
            completed+=1
            if completed%5000==0: print(json.dumps(dict(phase='preliminary',day=target,packets=completed)),flush=True)
    try:
        replace(nd.preserved.stage,'write_product',writing); replace(nd.bgd,'process_file',background); replace(nd.xtk,'process_day',crosstalk); replace(nd.preserved.pipeline,'geometry_for_packet',progress)
        result=nd.process_day(config,target,output/'native',selection='all',reference_policy=reference_policy,work_root=output/'scratch')
    finally:
        for module,name,value in reversed(originals): setattr(module,name,value)
    if not captured or not result['operational_daily_coefficients']: raise ValueError('Complete native first pass was not retained')
    days=context_days(config,target); science,owners,_,_=merge_science(days,[target]); enrich_identity(captured,science,owners,days)
    save_arrays(output/'preliminary.npz',captured)
    for day in days:
        folder=output/'ancillary'/day['date']; folder.mkdir(parents=True)
        name,data=ancillary[day['date']]['bgd']; (folder/name).write_bytes(data); day['bgd']=folder/name; day['xtk']={}
        for filt,(name,data) in ancillary[day['date']]['xtk'].items(): (folder/name).write_bytes(data); day['xtk'][filt]=folder/name
    shutil.rmtree(output/'scratch')
    # Relative internal paths survive publication/relocation; external inputs are
    # deliberately references to the explicit site configuration, never literals.
    context=[]
    for day in days:
        row={k:(str(v) if isinstance(v,Path) else v) for k,v in day.items() if k!='xtk'}
        row['bgd']=str(day['bgd'].relative_to(output)); row['xtk']={str(f):str(p.relative_to(output)) for f,p in day['xtk'].items()}; row['xtk_dependencies']=(context_dependencies or {}).get(day['date']); context.append(row)
    save(output/'context.json',context)
    return dict(day=target,packets=result['packets'],rows=result['rows'],coefficient_keys=read(output/'native/coefficients/completion.json')['coefficient_rows'],preliminary_array_sha256=result['preliminary_array_sha256'],final_nominal_array_sha256=result['final_array_sha256'],generated_ancillaries_retained=True,operational_daily_coefficients=True,code_files_sha256=result['code_files_sha256'],official_observations_used=False)

def load_context(folder):
    folder=Path(folder); days=read(folder/'context.json')
    for day in days:
        for key in ('tl0','pos','cpf','shp','bgd'): day[key]=(folder/day[key]).resolve()
        day['xtk']={int(f):(folder/p).resolve() for f,p in day['xtk'].items()}
    return days

def subset_preliminary(days,target,local_packets,reference_policy,*,restart_policy,bin_ids):
    """Native boundary supplement; never used to estimate daily coefficients."""
    science,owners,duplicates,_=merge_science(days,[target]); hk,_=merge_housekeeping(days); pos,offsets=merge_pos(days)
    if len(offsets)!=1: raise ValueError('Mixed GPS–UTC offsets require explicit per-packet implementation')
    owner=next(d for d in days if d['date']==target); wanted=set(local_packets); chosen=[i for i,r in enumerate(owners) if days[r[2]]['date']==target and r[3] in wanted]
    if len(chosen)!=len(wanted): raise ValueError('Boundary selection is not one-to-one with native nominal packets')
    if not chosen: return None
    state = nd.retrieval_state(restart_policy)
    # Complete owner context also preserves the native channel-mask calculation.
    fitted = [i for i,r in enumerate(owners) if days[r[2]]['date']==target] if state else chosen
    selected = set(chosen)
    offset=offsets[0]; tables={int(i):nd.preserved.target_binning_table(int(i)) for i in bin_ids}; records=[]; allowed=tuple(sorted({utc(s,c,offset).date() for s,c,*_ in owners})); config=dict(days=days,context='neighbors',production_dates=[target])
    with nd.native_context(config,science,hk,pos,reference_policy):
        with netcdf_file(owner['cpf'],mmap=False) as data: brightness=float(data.variables['bright_ini'].data) if 'bright_ini' in data.variables else 1e5
        nd.preserved.tidi_s0702_forward.fit_spectrum=partial(nd.preserved.fit_spectrum,initial_brightness=brightness,source_compatible=False)
        model=nd.preserved.pipeline.Ancillary(owner['cpf'],owner['bgd'],owner['shp'],owner['pos'],owner['xtk']); settings=nd.preserved.pipeline.PipelineConfig(tables,offset,allowed,**nd.fit_options(state,brightness,fitted,owners),source_qc_bits=True,source_cosmic_normalization=True,minimum_usable_bins=0,source_photon_counts=True)
        records=[r for r in nd.preserved.pipeline.retrieve_los(owner['tl0'],ancillary=model,config=settings).records if r.packet_index in selected]; records.sort(key=lambda r:(r.packet_index,r.telescope)); raw=nd.preserved.adapt(records,days,owner,pos)
    if len(records)!=4*len(chosen): raise ValueError('Boundary telescope group incomplete')
    packet=np.array([r.packet_index for r in records]); sampled=nd.preserved.sample_housekeeping(hk,science['gps_seconds'][packet]+science['centisecond'][packet]/100)
    for name in ('coverage','fresh','gap_ok','age_seconds','gap_seconds'): raw['hk_'+name]=sampled[name]
    nd.metadata(raw,sampled,owner,offset,days)
    raw['utc_spillover']=np.array([r.utc_date.isoformat()!=target for r in records]); return enrich_identity(raw,science,owners,days)
