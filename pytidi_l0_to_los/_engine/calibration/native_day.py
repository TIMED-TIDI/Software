"""Isolated native first pass and generated daily ancillaries; compact receipts."""
import argparse,datetime as dt,hashlib,json,os,shutil,sys,tempfile,time
from collections import Counter
from contextlib import contextmanager
from functools import partial
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from spectral_fit.state_v1 import DEFAULT_POLICY, retrieval_state, fit_options
from nominal import run as preserved
from nominal.inputs import merge_science,merge_housekeeping,merge_pos,packet_rows,sha,save,utc,deny_official
from wind_reference.reference import POLICIES,reference_terms,provenance as reference_provenance
from delivery.background_context import BackgroundContext
from delivery.selection import source_rows
from . import generate_background as bgd,generate_xtk as xtk,wind_coefficients as wind
from .time_offsets import offset_from_pos

SCHEMA='tidi-native-generated-day-1'
_GUARDS=[]
_AUDIT_INSTALLED=False

def _audit(event,args):
    if event!='open' or not _GUARDS or not isinstance(args[0],(str,bytes,os.PathLike)): return
    deny_official(event,args); value=args[0].decode() if isinstance(args[0],bytes) else args[0]; path=Path(value).resolve()
    scientific=path.suffix.upper() in ('.TL0','.POS','.CPF','.SHP','.BGD','.XTK','.CDF','.NC','.NPZ') or path.name.startswith('TIDI_shift_')
    if scientific:
        for allowed,work in _GUARDS:
            if path not in allowed and not any(path.is_relative_to(root) for root in work): raise PermissionError('Native-only producer refused an undeclared/supplied scientific input')

@contextmanager
def scientific_inputs(config,days,work):
    """Active-scoped allowlist; includes bootstrap trend, never daily references."""
    global _AUDIT_INSTALLED
    cfg=xtk.load_config(config['xtk_config']); allowed={config['cpf'],config['shp'],cfg['trend_file']}
    allowed.update(p.resolve() for p in cfg['profile_directory'].glob('TIDI_shift_*.dat'))
    allowed.update(Path(d[role]).resolve() for d in days for role in ('tl0','pos')); allowed={Path(p).resolve() for p in allowed}
    if not _AUDIT_INSTALLED: sys.addaudithook(_audit); _AUDIT_INSTALLED=True
    work=work if isinstance(work,(tuple,list)) else [work]; pair=(allowed,tuple(Path(p).resolve() for p in work)); _GUARDS.append(pair)
    try: yield
    finally: _GUARDS.remove(pair)

def load_config(path):
    path=Path(path).resolve(); config=json.loads(path.read_text())
    if set(config)-{'schema','cpf','shp','xtk_config','binning_table_ids','days','wind_fit_config','restart_policy'} or config.get('schema')!=SCHEMA: raise ValueError('Native generated-day configuration contains unknown/supplied-ancillary roles')
    config.setdefault('restart_policy', DEFAULT_POLICY)
    for key in ('cpf','shp','xtk_config'):
        config[key]=(path.parent/config[key]).resolve()
        if not config[key].is_file(): raise FileNotFoundError(config[key])
    if config['cpf'].suffix.upper()!='.CPF' or config['shp'].suffix.upper()!='.SHP' or config['xtk_config'].suffix.lower()!='.json': raise ValueError('Wrong native calibration/configuration input type')
    if not config.get('days') or len({d['date'] for d in config['days']})!=len(config['days']): raise ValueError('Missing/duplicate nominal days')
    for day in config['days']:
        if set(day)!={'date','tl0','pos'}: raise ValueError('Only dated native TL0/POS inputs are permitted')
        date=dt.date.fromisoformat(day['date'])
        if date.isoformat()!=day['date']: raise ValueError('Expected ISO nominal date')
        for role in ('tl0','pos'):
            day[role]=(path.parent/day[role]).resolve()
            if not day[role].is_file(): raise FileNotFoundError(day[role])
            if day[role].suffix.upper()!='.'+role.upper(): raise ValueError('Wrong native TL0/POS input type')
        day['gps_utc_offset_seconds']=offset_from_pos(day['pos'],day['date']); day.update(cpf=config['cpf'],shp=config['shp'])
    if 'wind_fit_config' in config:
        config['wind_fit_config']=(path.parent/config['wind_fit_config']).resolve(); wind.wind_fit.load_config(config['wind_fit_config'])
    config['binning_table_ids']=tuple(map(int,config['binning_table_ids'])); config['_path']=path; config['_sha256']=sha(path); return config

def expected_inventory(tl0,day):
    """Independent directory/packet bytes before retrieval, all closed rows included."""
    before=sha(tl0); directory,information,packets=packet_rows(tl0); seen={}; duplicates=0
    for i,row in enumerate(packets):
        if row[0]!=0 or int(directory['packet_length'][i])!=475: continue
        key=(int(row[1]),int(row[2])*10)
        if key in seen:
            if seen[key]!=row[3]: raise ValueError('Conflicting same-clock nominal science packets')
            duplicates+=1
        seen[key]=row[3]
    if not seen: raise ValueError('No native nominal science packets')
    if sha(tl0)!=before: raise ValueError('Nominal TL0 changed while its independent packet inventory was frozen')
    keys=np.array(sorted(seen),dtype='<i8')
    return dict(schema='tidi-native-preliminary-completeness-1',complete=True,day=day,scope='nominal-file',reference_independent=True,expected_packets=len(keys),expected_packet_keys_sha256=hashlib.sha256(keys.tobytes()).hexdigest(),native_payloads_sha256=hashlib.sha256(''.join(seen[key] for key in sorted(seen)).encode()).hexdigest(),source_tl0=dict(file=Path(tl0).name,sha256=before),exact_internal_duplicate_packets=duplicates,closed_background_packets_included=True)

@contextmanager
def native_context(config,science,housekeeping,pos,policy):
    """Restore every shared hook; no placeholder coefficient files or disk edits."""
    import tidi_calibration
    p=preserved.pipeline; stage=preserved.stage; background=BackgroundContext(config,collect=True); original_model=p.fit_background_model
    factory=lambda path,calibration,**kwargs:background.build(original_model,path,calibration,**kwargs)
    updates=[(p,'read_science',lambda *a,**k:science),(p,'read_housekeeping',lambda *a,**k:housekeeping),(p,'read_pos',lambda *a,**k:pos),(p,'derive_channel_mask',preserved.derive_channel_mask),(p,'fit_background_model',factory),(tidi_calibration,'fit_background_model',factory),(p,'reference_terms',partial(reference_terms,policy=policy)),(stage,'read_pos',lambda *a,**k:pos),(stage,'preliminary',partial(background.enrich,stage.preliminary)),(preserved.tidi_s0702_forward,'fit_spectrum',preserved.tidi_s0702_forward.fit_spectrum)]
    before=[(module,name,getattr(module,name)) for module,name,value in updates]
    try:
        for module,name,value in updates: setattr(module,name,value)
        yield background
    finally:
        for module,name,value in before: setattr(module,name,value)

def source_metadata_mask(raw):
    keep,selection=source_rows(raw['packet_index'],raw['tel_id'],raw['table_id'],raw['shut_position']); scan=np.asarray(raw['table_id']); integration=np.asarray(raw['int_period']); flight=wind._chars(raw['flight_dir']); domain=((scan>=10010)&(scan<=29999))|((scan>=34001)&(scan<=39999)); keep&=domain&(integration!=0)&np.isin(flight,['B','F'])
    return keep,selection

def solar_beta(inclination,node,sun):
    """Source orbit-normal dot geometric geocentric Sun; returned degrees REAL*4."""
    sun=np.asarray(sun,'f8')
    if sun.shape!=(3,) or not np.isfinite(sun).all() or np.linalg.norm(sun)==0: raise ValueError('Invalid native geometric Sun vector')
    inc,raan=np.deg2rad([inclination,node]); normal=np.array([np.sin(inc)*np.sin(raan),-np.sin(inc)*np.cos(raan),np.cos(inc)])
    return float(np.float32(np.degrees(np.arcsin(np.clip(normal@(sun/np.linalg.norm(sun)),-1,1)))))

def metadata(raw,hk,owner,offset,days=None):
    """Source-retained HK means plus source-formula beta after first valid noon row."""
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time
    keep,selection=source_metadata_mask(raw); selected=np.flatnonzero(keep); result={'temperature_units':'degC'}; details=dict(metadata_scope='source_written_scan/integration/shutter/direction footprint; complete preliminary inventory remains independent',selection=selection,metadata_rows=int(keep.sum()),metadata_mask_sha256=hashlib.sha256(keep.tobytes()).hexdigest())
    generated=wind.generate_pstatus(raw)['p_status']; candidate=(generated==0)&(wind._chars(raw['data_ok'])=='T')&(np.asarray(raw['s'])!=-9999)&(np.asarray(raw['tp_alt'])>=85)&(np.asarray(raw['tp_alt'])<=np.where(np.isin(raw['fw_config'],[5,6]),350,105))
    if np.any(candidate&~keep): raise ValueError('Non-source-written native row could enter daily regression; explicit domain projection required')
    for key in ('temp_base','temp_etl_leaf','temp_etl_post','temp_etl_rod'):
        raw[key]=np.where(keep&hk['coverage'],hk[key],-99.).astype('f4')
    for key,target in [('temp_base','temp_base_ave')]:
        values=raw[key][raw[key]!=-99]; result[target]=float(wind.F(wind._sum(values)/wind.F(len(values)))) if len(values) and np.isfinite(values).all() else -99.
    means=[]
    for key in ('temp_etl_leaf','temp_etl_post','temp_etl_rod'):
        values=raw[key][raw[key]!=-99]
        if not len(values) or not np.isfinite(values).all(): break
        means.append(wind.F(wind._sum(values)/wind.F(len(values))))
    result['temp_etl_ave']=float(wind.F(wind._sum(means)/wind.F(3))) if len(means)==3 else -99.
    direction=wind._chars(raw['flight_dir'])[selected]
    result['flight_dir']=int(wind.F(wind._sum([ord(x) for x in direction])/wind.F(len(direction)))) if len(direction) and np.isin(direction,['B','F']).all() else 0
    unknown=~np.isin(wind._chars(raw['flight_dir']),['B','F'])
    if np.any(unknown):
        if not len(direction) or np.any(unknown & (keep | candidate)):
            raise ValueError('Unknown flight direction in retained metadata or eligible wind')
        result['excluded_direction_mask_sha256']=hashlib.sha256(unknown.tobytes()).hexdigest()
        print(json.dumps(dict(day=owner['date'],excluded_unknown_direction_rows=int(unknown.sum()),metadata_rows=len(direction),retained_direction_counts={v:int(np.count_nonzero(direction==v)) for v in ('B','F')})),flush=True)
    candidates=[int(i) for i in selected if utc(raw['time'][i],raw['ms_time'][i]//10,offset).hour>=12 and np.isfinite(raw['sc_track'][i]) and np.isfinite(raw['tp_alt'][i])]
    if not candidates: result['sbeta']=-99.; details['solar_beta_state']='no_valid_source_retained_postnoon_record'
    else:
        i=candidates[0]; sample_day=utc(raw['time'][i],raw['ms_time'][i]//10,offset).date().isoformat(); source=next((d for d in (days or [owner]) if d['date']==sample_day),None)
        if source is None:
            result['sbeta']=-99.; details['solar_beta_state']='missing_sample_utc_POS_element_set'; return result,details
        with netcdf_file(source['pos'],mmap=False) as data:
            elements=np.asarray(data.variables['ELEMENT_SET'][:]).reshape(-1,2,69)
            if len(elements)!=1: raise ValueError('Solar beta requires explicit single native POS element set')
            line=elements[0,1].tobytes().decode('ascii'); inclination=float(line[8:16]); node=float(line[17:25])
        clock=float(raw['time'][i])+float(raw['ms_time'][i])/1000; when=Time(clock,format='gps'); sun=(get_body_barycentric('sun',when,ephemeris='builtin')-get_body_barycentric('earth',when,ephemeris='builtin')).xyz.value
        result['sbeta']=solar_beta(inclination,node,sun); details.update(solar_beta_state='native_source_formula_builtin_ephemeris',solar_beta_sample_gps=clock,inclination=inclination,rightAsc_ANode=node,solar_beta_exact_legacy_PLEPH_reproduction=False)
    return result,details

def array_hashes(fields):
    return {name:hashlib.sha256(np.asarray(value).astype(np.asarray(value).dtype.newbyteorder('='),copy=False).tobytes()).hexdigest() for name,value in fields.items()}

def code_hashes():
    root=Path(__file__).resolve().parents[1]; paths={Path(module.__file__).resolve() for module in list(sys.modules.values()) if getattr(module,'__file__',None) and Path(module.__file__).suffix=='.py' and Path(module.__file__).resolve().is_relative_to(root)}
    return {str(path.relative_to(root)):sha(path) for path in sorted(paths)}

def process_day(config_path,day,output,*,selection='pilot',reference_policy='require_supported_year',work_root=None):
    """Native first pass→generated coefficients→correction; full arrays temporary."""
    if selection not in ('pilot','all') or reference_policy not in POLICIES: raise ValueError('Explicit supported selection/reference policy required')
    config=load_config(config_path); date=dt.date.fromisoformat(day); output=Path(output).resolve()
    state = retrieval_state(config['restart_policy'])
    if state and selection != 'all': raise ValueError('Continuing state requires complete nominal input. For a pilot explicitly configure per_spectrum.')
    if output.exists(): raise FileExistsError(output)
    days=[dict(d) for d in config['days'] if abs((dt.date.fromisoformat(d['date'])-date).days)<=1]; owner=next((d for d in days if d['date']==day),None)
    if owner is None: raise ValueError('Nominal day absent from native input manifest')
    expected=expected_inventory(owner['tl0'],day); start=time.monotonic(); initial_code=code_hashes(); output.parent.mkdir(parents=True,exist_ok=True); work_root=output.parent if work_root is None else Path(work_root); work_root.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.native-generated-',dir=work_root) as temporary,tempfile.TemporaryDirectory(prefix='.native-publish-',dir=output.parent) as publication,scientific_inputs(config,days,(temporary,publication)):
        work=Path(temporary); publish=Path(publication)/'ready'; publish.mkdir(); ancillary=[]; xcfg=xtk.load_config(config['xtk_config']); input_paths={config['_path'],config['xtk_config'],config['cpf'],config['shp'],xcfg['trend_file']}
        input_paths.update(d[role] for d in days for role in ('tl0','pos')); input_paths.update(p.resolve() for p in xcfg['profile_directory'].glob('TIDI_shift_*.dat')); input_paths.update([Path(__file__).with_name('scattering_s0270.json'),Path(__file__).with_name('wind_coefficients_source.json'),preserved.ROOT/'3519AC_InstParam.txt']); input_paths.update([config['wind_fit_config']] if 'wind_fit_config' in config else []); initial_hashes={p:sha(p) for p in input_paths}
        if expected['source_tl0']['sha256']!=initial_hashes[owner['tl0']]: raise ValueError('Nominal payload snapshot changed between inventory and processing')
        for source in days:
            key=source['date'].replace('-',''); report=bgd.process_file(source['tl0'],source['shp'],work/f'bgd_{key}',day=source['date'],gps_utc_offset=source['gps_utc_offset_seconds']); bgd.verify_output(work/f'bgd_{key}'); source['bgd']=(work/f'bgd_{key}'/report['file']).resolve()
            cross=xtk.process_day(config['xtk_config'],source['date'],work/f'xtk_{key}',pos=source['pos']); xtk.verify_output(work/f'xtk_{key}'); source['xtk']={p['filter']:(work/f'xtk_{key}'/p['file']).resolve() for p in cross['products']}
            ancillary.append(dict(day=source['date'],background=report,xtk=cross))
        science,owners,duplicates,directory_checks=merge_science(days,[day]); housekeeping,hk_duplicates=merge_housekeeping(days); pos,offsets=merge_pos(days)
        if len(offsets)!=1: raise ValueError('Mixed GPS-UTC offsets require explicit per-packet handling')
        offset=offsets[0]; chosen=preserved.select_packets(science,owners,day,days,selection,'nominal-file'); target_indices=preserved.select_packets(science,owners,day,days,'all','nominal-file')
        keys=np.column_stack((science['gps_seconds'][target_indices],science['centisecond'][target_indices]*10)).astype('<i8'); actual_hash=hashlib.sha256(np.unique(keys,axis=0).astype('<i8').tobytes()).hexdigest()
        if len(keys)!=expected['expected_packets'] or actual_hash!=expected['expected_packet_keys_sha256']: raise ValueError('Merged nominal inventory differs from independent TL0 expectation')
        frozen=dict(selection=selection,packets=len(chosen),all_nominal_packets=len(target_indices),reference_independent=True,frozen_before_retrieval=True,selection_sha256=hashlib.sha256(np.asarray(chosen,dtype='<i8').tobytes()).hexdigest(),expected_packet_keys_sha256=actual_hash)
        save(publish/'cohort.json',frozen); print(json.dumps(dict(phase='native_cohort_frozen',day=day,**frozen)),flush=True)
        tables={i:preserved.target_binning_table(i) for i in config['binning_table_ids']}; records=[]; allowed=tuple(sorted({utc(s,c,offset).date() for s,c,*_ in owners})); context_config=dict(days=days,context='neighbors',production_dates=[day])
        with native_context(context_config,science,housekeeping,pos,reference_policy) as background:
            for index in sorted({owners[p][2] for p in chosen}):
                source=days[index]; packets=tuple(int(p) for p in chosen if owners[p][2]==index)
                with netcdf_file(source['cpf'],mmap=False) as data: brightness=float(data.variables['bright_ini'].data) if 'bright_ini' in data.variables else 1e5
                preserved.tidi_s0702_forward.fit_spectrum=partial(preserved.fit_spectrum,initial_brightness=brightness,source_compatible=False)
                model=preserved.pipeline.Ancillary(source['cpf'],source['bgd'],source['shp'],source['pos'],source['xtk']); settings=preserved.pipeline.PipelineConfig(tables,offset,allowed,**fit_options(state, brightness, packets, owners),source_qc_bits=True,source_cosmic_normalization=True,minimum_usable_bins=0,source_photon_counts=True)
                records.extend(preserved.pipeline.retrieve_los(source['tl0'],ancillary=model,config=settings).records)
            records.sort(key=lambda r:(r.packet_index,r.telescope)); raw=preserved.adapt(records,days,owner,pos); coverage=background.provenance()
        if len(records)!=len(chosen)*4: raise ValueError('Native first-pass row count changed')
        packet=np.array([r.packet_index for r in records]); hk=preserved.sample_housekeeping(housekeeping,science['gps_seconds'][packet]+science['centisecond'][packet]/100)
        raw.update(utc_spillover=np.array([r.utc_date!=date for r in records]),source_packet_index=np.array([owners[p][3] for p in packet]),source_nominal_date=np.array([days[owners[p][2]]['date'] for p in packet]))
        for name in ('coverage','fresh','gap_ok','age_seconds','gap_seconds'): raw['hk_'+name]=hk[name]
        meta,meta_details=metadata(raw,hk,owner,offset,days); native=work/'preliminary.nc'; preserved.stage.write_product(native,raw,'preliminary'); preliminary_hash=sha(native); expected['preliminary_sha256']=preliminary_hash
        receipt=publish/'native_inventory.json'; save(receipt,expected)
        coefficient_report=wind.process_file(native,day,publish/'coefficients',metadata=meta,completeness_receipt=receipt if selection=='all' else None,allow_incomplete=selection!='all',fit_config=config.get('wind_fit_config')); wind.verify_output(publish/'coefficients')
        coefficients=wind.load_for_production(publish/'coefficients') if selection=='all' else wind.load_coefficients(publish/'coefficients'/coefficient_report['file']); final=preserved.stage.final_product(raw,coefficients)
        for model in coverage['source_context'].values():
            for source in model['files']:
                if 'path' in source: source['file']=Path(source.pop('path')).name
        if sha(config_path)!=config['_sha256'] or any(sha(p)!=digest for p,digest in initial_hashes.items()): raise ValueError('Native/configuration input changed during generated-day processing')
        final_code=code_hashes()
        if any(final_code.get(name)!=digest for name,digest in initial_code.items()): raise ValueError('A loaded native code module changed during processing')
        report=dict(schema=SCHEMA,complete=True,day=day,restart_policy=config['restart_policy'],restart_draws={f:s.count for f,s in state.streams.items()} if state else {},selection=selection,operational_daily_coefficients=coefficient_report['operational_ready'],full_ancillary_independence=False,white_history='explicit supplied trend bootstrap; raw white calibration unavailable',reference_policy=reference_provenance(reference_policy),rows=len(records),packets=len(chosen),all_nominal_packets=len(target_indices),utc_dates=dict(Counter(map(int,raw['ut_date']))),spillover_rows=int(raw['utc_spillover'].sum()),nextday_coefficients_generated=False,missing_coefficients=int((~final['coefficient_matched']).sum()),correction_scope='available generated nominal-date keys only; outgoing UTC rows retained with explicit missing-coefficient state',accepted_by_filter={str(f):int(np.sum(final['independent_final_good']&(final['fw_config']==f))) for f in (3,4,5,6)},preliminary_sha256=preliminary_hash,preliminary_array_sha256=array_hashes(raw),final_array_sha256=array_hashes(final),native_metadata=meta,native_metadata_provenance=meta_details,background_context=coverage,housekeeping=dict(missing=int((~hk['coverage']).sum()),stale=int((hk['coverage']&~hk['fresh']).sum()),gap=int((~hk['gap_ok']).sum())),exact_science_duplicates_removed=len(duplicates),exact_hk_duplicates_removed=hk_duplicates,official_observations_used=False,supplied_daily_background_used=False,supplied_daily_xtk_used=False,supplied_wind_coefficients_used=False,ancillary=[dict(day=r['day'],background_sha256=r['background']['sha256'],background_arrays=r['background']['array_sha256'],xtk_products=[dict(filter=p['filter'],sha256=p['sha256'],provenance=p['provenance']) for p in r['xtk']['products']]) for r in ancillary],input_hashes=[dict(file=p.name,sha256=digest) for p,digest in sorted(initial_hashes.items())],config_sha256=config['_sha256'],code_sha256=sha(__file__),elapsed_seconds=round(time.monotonic()-start,3),full_native_arrays_retained=False)
        report.update(code_files_sha256=final_code,runtime=dict(python=sys.version.split()[0],numpy=np.__version__,scipy=__import__('scipy').__version__,astropy=__import__('astropy').__version__,OPENBLAS_NUM_THREADS=os.environ.get('OPENBLAS_NUM_THREADS'),OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS')))
        save(publish/'completion.json',report)
        if output.exists(): raise FileExistsError(output)
        os.rename(publish,output)
    return report

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--config',type=Path,required=True); p.add_argument('--day',required=True); p.add_argument('--output',type=Path,required=True); p.add_argument('--reference-policy',choices=POLICIES,required=True); p.add_argument('--work-root',type=Path); choice=p.add_mutually_exclusive_group(required=True); choice.add_argument('--pilot',action='store_true'); choice.add_argument('--all',action='store_true'); a=p.parse_args()
    result=process_day(a.config,a.day,a.output,selection='all' if a.all else 'pilot',reference_policy=a.reference_policy,work_root=a.work_root); print(json.dumps({k:result[k] for k in ('day','rows','packets','selection','operational_daily_coefficients','spillover_rows','missing_coefficients','elapsed_seconds')},indent=2))

if __name__=='__main__': main()
