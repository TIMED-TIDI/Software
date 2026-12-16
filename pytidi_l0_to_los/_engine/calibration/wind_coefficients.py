"""Daily source wind corrections from native preliminary arrays, never references."""
import argparse,datetime as dt,hashlib,json,os,shutil,sys,tempfile
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from postprocessing.stage import RAW_FIELDS,generate_pstatus,load_coefficients,postprocess,_check_raw,_date_numbers
from .generate_xtk import sha,save,deny_official

from . import wind_fit

SCHEMA='tidi-native-wind-coefficients-1'
SOURCE_POLICY='modpstat_all_20140113_all_day'
SOURCE_PATHS=('tidi_idl_code_archive/updatelos/modpstat_all.pro','tidi_idl_code_archive/updatelos/run_all','tidi_idl_code_archive/updatelos/create_avgf2.pro','tidi_idl_code_archive/crosstalk/regression.pro')
KINDS={'date':'i','tele':'h','fwc':'h','ave_wind':'f','std_dev':'f','med_wind':'f','temp_base_ave':'f','temp_etl_ave':'f','flight_dir':'b','sbeta':'f','a0':'f','a1':'f','a2':'f'}
F=np.float32

def _sum(value,axis=None):
    """Ordered REAL*4 accumulation; avoids BLAS-dependent reduction ordering."""
    value=np.asarray(value,'f4')
    if axis is None: return np.cumsum(value.ravel(),dtype='f4')[-1]
    return np.take(np.cumsum(value,axis=axis,dtype='f4'),-1,axis=axis)

def regression(track,wind):
    """Supplied REGRESSION.PRO's normalized, unweighted two-predictor fit.

    Keep source single precision at expression boundaries. Independent source
    arithmetic checks bound reproduction differences; an IDL runtime is not needed.
    Undefined constant/singular cases refuse output rather than emit NaN coefficients.
    """
    track=np.asarray(track,'f4'); y=np.asarray(wind,'f4'); n=len(y)
    if track.shape!=y.shape or y.ndim!=1 or n<3 or not np.isfinite(track).all() or not np.isfinite(y).all(): raise ValueError('Regression requires >=3 finite paired samples')
    angle=F(F(F(np.pi)*track)/F(180)); x=np.array([np.cos(angle),np.sin(angle)],'f4'); count=F(n); free=F(n-1)
    ym=F(_sum(y)/count); xm=_sum(F(x*F(1/count)),axis=1); yy=F(y-ym); xx=F(x-xm[:,None])
    sy=F(np.sqrt(F(_sum(F(yy*yy))/free))); sx=F(np.sqrt(_sum(F(F(xx*xx)*F(1/free)),axis=1)))
    if sy==0 or np.any(sx==0): raise ValueError('Source regression undefined: constant wind or track predictor')
    correlation=F(_sum(F(xx*yy[None,:]),axis=1)/F(F(sx*sy)*free))
    covariance=_sum(F(xx[:,None,:]*xx[None,:,:]),axis=2); matrix=F(covariance/F(F(free*sx[:,None])*sx[None,:]))
    try: inverse=np.linalg.inv(matrix).astype('f4')
    except np.linalg.LinAlgError as error: raise ValueError('Source regression singular predictor matrix') from error
    coefficients=F(_sum(F(correlation[:,None]*inverse),axis=0)*F(sy/sx)); constant=F(ym-_sum(F(coefficients*xm)))
    result=np.array([constant,*coefficients],'f4')
    if not np.isfinite(result).all(): raise ValueError('Source regression produced nonfinite coefficients')
    return result

def _chars(values):
    a=np.asarray(values)
    if a.ndim==2 and a.shape[1]==1: a=a[:,0]
    if a.dtype.kind=='S': return a.astype('U1')
    if a.dtype.kind=='U': return a.astype('U1')
    return np.array([chr(int(x)) for x in a])

def _metadata(raw,metadata):
    """Native source temperatures are degrees Celsius; never infer/convert units."""
    result=dict(metadata or {}); missing=[]
    supplied=[k for k in ('temp_base_ave','temp_etl_ave') if k in result]
    if supplied:
        units=result.get('temperature_units')
        if units is not None and units!='degC': raise ValueError('Caller temperature averages require temperature_units=degC; no automatic conversion')
        if units is None:
            missing.append('temperature_units')
            for key in supplied: result[key]=-99.
    if 'temp_base_ave' not in result and 'temp_base' in raw:
        values=F(raw['temp_base']); values=values[values!=-99]; result['temp_base_ave']=float(F(_sum(values)/F(len(values)))) if len(values) else -99.
    if 'temp_etl_ave' not in result and all(k in raw for k in ('temp_etl_leaf','temp_etl_post','temp_etl_rod')):
        means=[]
        for k in ('temp_etl_leaf','temp_etl_post','temp_etl_rod'):
            values=F(raw[k]); values=values[values!=-99]
            if not len(values): break
            means.append(F(_sum(values)/F(len(values))))
        result['temp_etl_ave']=float(F(_sum(means)/F(3))) if len(means)==3 else -99.
    if 'flight_dir' in raw:
        values=_chars(raw['flight_dir'])
        if 'flight_dir' not in result: result['flight_dir']=int(F(_sum([ord(x) for x in values])/F(len(values))))
        unknown=~np.isin(values,['B','F'])
        if np.any(unknown) and result.get('excluded_direction_mask_sha256')!=hashlib.sha256(unknown.tobytes()).hexdigest():
            missing.append('flight_dir')
    for name in ('temp_base_ave','temp_etl_ave','sbeta'):
        if name not in result: result[name]=-99.; missing.append(name)
        if not np.isfinite(result[name]): raise ValueError(f'Nonfinite native coefficient metadata {name}')
        if float(result[name])==-99. and name not in missing: missing.append(name)
    if 'flight_dir' not in result: result['flight_dir']=0; missing.append('flight_dir')
    if isinstance(result['flight_dir'],str): result['flight_dir']=ord(result['flight_dir'])
    if not isinstance(result['flight_dir'],(int,np.integer)) or not 0<=result['flight_dir']<=127: raise ValueError('Invalid native flight_dir metadata')
    if not 66<=result['flight_dir']<=70 and 'flight_dir' not in missing: missing.append('flight_dir')
    return result,missing

def generate(raw,day,*,metadata=None,scope='nominal-file',fit_config=None):
    """Return coefficient table and explicit selection states, retaining spillover.

    Source modpstat fits every qualifying row in the nominal input file, including
    outgoing UTC spillover, and labels coefficients with the nominal date. UTC-day
    regrouping is deliberately not inferred from the input filename.
    """
    fit_config=wind_fit.load_config(fit_config)
    date=dt.date.fromisoformat(day)
    if date.isoformat()!=day or scope!='nominal-file': raise ValueError('Explicit ISO nominal day / nominal-file scope required')
    _check_raw(raw); n=len(raw['time'])
    if not n: raise ValueError('Empty preliminary native input')
    for name in ('tp_alt','data_ok'):
        if name not in raw or np.asarray(raw[name]).shape not in ((n,),(n,1)): raise ValueError(f'Missing/misaligned native {name}')
    if np.any(np.asarray(raw['p_status'])<0): raise ValueError('Negative preliminary status')
    status=generate_pstatus(raw)['p_status']; valid=_chars(raw['data_ok'])=='T'; wind=F(raw['s']); altitude=F(np.asarray(raw['tp_alt']).reshape(n)); track=F(raw['sc_track'])
    dates=_date_numbers(raw['ut_date']); code=date.year*1000+date.timetuple().tm_yday
    if code not in dates: raise ValueError('Native input does not contain its declared nominal UTC date; refusing unrelated day label')
    meta,missing=_metadata(raw,metadata); table={name:[] for name in KINDS}; states=[]
    for telescope_index,telescope in enumerate((450,45,135,225,315)):
        for config in range(16):
            selected=np.flatnonzero((status==0)&(np.asarray(raw['tel_id'])==telescope)&(np.asarray(raw['fw_config'])==config)&(altitude>=85)&(altitude<=(350 if config in (5,6) else 105))&valid&(wind!=-9999))
            count=len(selected); state='omitted_no_samples'; values=np.full(3,-9999,'f4'); average=deviation=median=F(-9999)
            if count:
                if not np.isfinite(wind[selected]).all() or not np.isfinite(track[selected]).all(): raise ValueError(f'Nonfinite eligible native wind/track T{telescope}/F{config}')
                state='missing_one_sample' if count==1 else 'source_zero_two_samples' if count==2 else 'fitted'
                if count>1:
                    y=wind[selected]; average=F(_sum(y)/F(count)); residual=F(y-average); deviation=F(np.sqrt(F(_sum(F(residual*residual))/F(count-1)))); median=np.sort(y)[count//2]
                    values=(np.zeros(3,'f4') if count==2 else regression(track[selected],y)) if fit_config['method']=='source_ols' else np.full(3,np.nan,'f4')
                fit_detail=None
                if fit_config['method']=='huber_mad':
                    try: fitted,fit_detail,_=wind_fit.fit(track[selected],wind[selected],fit_config)
                    except wind_fit.FitFailure as error: raise wind_fit.FitFailure(error.state,telescope=telescope,filter=config,**{k:v for k,v in error.detail.items() if k!='state'}) from error
                    values=fitted.astype('f4'); state='fitted_huber' if fit_detail['state']=='fitted' else fit_detail['state']
                row=dict(date=code,tele=telescope_index,fwc=config,ave_wind=average,std_dev=deviation,med_wind=median,**meta,a0=values[0],a1=values[1],a2=values[2])
                for name in KINDS: table[name].append(row[name])
            states.append(dict(telescope=telescope,tele=telescope_index,filter=config,selected_samples=count,state=state,selected_rows_sha256=hashlib.sha256(np.asarray(selected,dtype='<i8').tobytes()).hexdigest()))
            if count and fit_config['method']=='huber_mad': states[-1]['robust_fit']=fit_detail
    arrays={name:np.asarray(values,dtype={'i':'i4','h':'i2','b':'i1','f':'f4'}[KINDS[name]]) for name,values in table.items()}
    return arrays,dict(day=day,scope=scope,source_policy=SOURCE_POLICY,fit_config=fit_config,coefficient_estimator=fit_config['method'],source_utc_dates={str(d):int(np.count_nonzero(dates==d)) for d in np.unique(dates)},rows=n,spillover_rows=int(np.count_nonzero(dates!=code)),metadata_missing=missing,groups=states,status_sha256=hashlib.sha256(status.astype('<i4').tobytes()).hexdigest(),status=status)

def packet_inventory(raw):
    """Sorted unique clocks plus linear telescope counts; no per-packet rescans."""
    seconds=np.asarray(raw['time']); ms=np.asarray(raw.get('ms_time',np.zeros(len(seconds),int))); telescope=np.asarray(raw['tel_id'])
    if seconds.ndim!=1 or not len(seconds) or ms.shape!=seconds.shape or telescope.shape!=seconds.shape: raise ValueError('Invalid native packet clock/telescope dimensions')
    for name,value in (('time',seconds),('ms_time',ms),('tel_id',telescope)):
        if value.dtype.kind not in 'iuf' or not np.isfinite(value).all() or np.any(value!=np.floor(value)): raise ValueError(f'Native {name} must contain finite integers')
    if np.any(seconds<0) or np.any(seconds>=2**63) or np.any(ms<0) or np.any(ms>999): raise ValueError('Invalid native GPS second/millisecond clock')
    clocks=np.column_stack((seconds.astype('i8'),ms.astype('i8'))).astype('<i8'); unique,index=np.unique(clocks,axis=0,return_inverse=True)
    if np.any(np.bincount(index,minlength=len(unique))!=4) or any(np.any(np.bincount(index[telescope==t],minlength=len(unique))!=1) for t in (45,135,225,315)): raise ValueError('Native completeness requires all four telescope rows for every packet')
    return dict(packets=len(unique),packet_keys_sha256=hashlib.sha256(unique.astype('<i8').tobytes()).hexdigest())

def check_completeness(receipt,raw,path,day):
    if receipt is None: raise ValueError('Full native packet-inventory receipt required; diagnostics need explicit --allow-incomplete')
    record=json.loads(Path(receipt).read_text()); inventory=packet_inventory(raw)
    expected=dict(schema='tidi-native-preliminary-completeness-1',complete=True,day=day,scope='nominal-file',preliminary_sha256=sha(path),expected_packets=inventory['packets'],expected_packet_keys_sha256=inventory['packet_keys_sha256'])
    if any(record.get(k)!=v for k,v in expected.items()) or record.get('reference_independent') is not True: raise ValueError('Native completeness receipt does not match independently expected packet inventory')
    return dict(file=Path(receipt).name,sha256=sha(receipt),**inventory)

def read_native(path):
    path=Path(path)
    if path.suffix.lower()!='.nc' or path.name!='preliminary.nc': raise ValueError('Input must be a Python native preliminary.nc, never LOS/TMP/PSTAT or a coefficient file')
    with netcdf_file(path,mmap=False) as data:
        stage=getattr(data,'processing_stage',b''); schema=getattr(data,'schema_version',b'')
        if stage!=b'preliminary' or not schema.startswith(b'tidi-python-'): raise ValueError('Input lacks Python native preliminary stage/schema identity')
        raw={name:np.array(value[:]) for name,value in data.variables.items()}
    return raw

def _write(path,table,receipt):
    with netcdf_file(path,'w',version=1) as data:
        data.createDimension('nrec',None); data.p_status_filter='on'; data.source='TIDI_PYTHON'; data.software_name='TIDI Python native wind coefficients'; data.software_version='01.00'; data.source_policy=SOURCE_POLICY; data.coefficient_estimator=receipt['fit_config']['method']; data.input_scope='nominal-file'; data.operational_ready=np.int8(receipt['operational_ready']); data.filename=path.name; data.provenance_json=json.dumps({k:v for k,v in receipt.items() if k not in ('groups','source_code_sha256')},sort_keys=True,allow_nan=False)
        for name,kind in KINDS.items():
            variable=data.createVariable(name,kind,('nrec',)); variable[:]=table[name]
            if name in ('temp_base_ave','temp_etl_ave'): variable.units='degrees_Celsius'
            elif name=='sbeta': variable.units='degrees'
            elif name in ('a0','a1','a2','ave_wind','std_dev','med_wind'): variable.units='m s-1'
    with netcdf_file(path,mmap=False) as data:
        if set(data.variables)!=set(KINDS): raise ValueError('Coefficient writer changed schema')
        for name in table:
            if not np.array_equal(data.variables[name][:],table[name]): raise ValueError(f'Coefficient roundtrip differs: {name}')

def process_file(preliminary,day,output,*,metadata=None,completeness_receipt=None,allow_incomplete=False,fit_config=None):
    """Publish one compatible CDF; incomplete cohorts require diagnostic opt-in."""
    preliminary=Path(preliminary); output=Path(output)
    if output.exists(): raise FileExistsError(output)
    digest=sha(preliminary); raw=read_native(preliminary); completeness=None
    if completeness_receipt is not None: completeness=check_completeness(completeness_receipt,raw,preliminary,day)
    elif not allow_incomplete: raise ValueError('Full native inventory receipt required; use --allow-incomplete only for diagnostic cohorts')
    try: table,detail=generate(raw,day,metadata=metadata,fit_config=fit_config)
    except wind_fit.FitFailure as error:
        output.parent.mkdir(parents=True,exist_ok=True); save(output.with_name(output.name+'.rejected.json'),dict(complete=False,day=day,fit_config=wind_fit.load_config(fit_config),failure=error.detail,no_fallback=True)); raise
    status=detail.pop('status'); operational=completeness is not None and not detail['metadata_missing']
    if not operational and not allow_incomplete: raise ValueError(f"Native metadata missing: {detail['metadata_missing']}; no operational coefficient product published")
    if sha(preliminary)!=digest: raise ValueError('Native preliminary input changed during coefficient generation')
    # Future integration consumes these generated coefficients/status directly.
    final=postprocess(raw,table,pstatus=status)
    source=json.loads(Path(__file__).with_name('wind_coefficients_source.json').read_text())['files_sha256']
    receipt=dict(schema=SCHEMA,complete=True,**detail,operational_ready=operational,diagnostic_only=not operational,preliminary=dict(file=preliminary.name,sha256=digest),completeness=completeness,coefficient_rows=len(table['date']),official_observations_used=False,supplied_coefficients_used=False,generated_status_used=True,source_code_sha256=source,code_sha256=sha(__file__),postprocess_corrected_rows=int(np.count_nonzero(final['branch']=='corrected')))
    date=dt.date.fromisoformat(day); name=f'TIDI_PY_{"DIAGNOSTIC_" if not operational else ""}coef_{date.year*1000+date.timetuple().tm_yday}_D011_R01.cdf'; output.parent.mkdir(parents=True,exist_ok=True); temporary=Path(tempfile.mkdtemp(prefix='.native-coef-',dir=output.parent))
    try:
        _write(temporary/name,table,receipt); receipt.update(file=name,sha256=sha(temporary/name)); save(temporary/'completion.json',receipt)
        loaded=load_coefficients(temporary/name)
        if any(not np.array_equal(loaded[k],table[k]) for k in loaded): raise ValueError('Production coefficient reader changed arrays')
        if output.exists(): raise FileExistsError(output)
        os.rename(temporary,output)
    finally:
        if temporary.exists(): shutil.rmtree(temporary)
    return receipt

def verify_output(output):
    output=Path(output); record=json.loads((output/'completion.json').read_text()); path=output/record['file']
    if not record.get('complete') or record.get('schema')!=SCHEMA or path.parent!=output or sha(path)!=record['sha256']: raise ValueError('Incomplete/changed wind-coefficient publication')
    with netcdf_file(path,mmap=False) as data:
        if set(data.variables)!=set(KINDS) or bool(int(data.operational_ready))!=record['operational_ready']: raise ValueError('Coefficient schema/readiness identity differs')
        for name,kind in KINDS.items():
            v=data.variables[name]
            if v.dimensions!=('nrec',) or v.typecode()!=kind or len(v[:])!=record['coefficient_rows'] or not np.isfinite(v[:]).all(): raise ValueError('Invalid coefficient variable schema/values')
    loaded=load_coefficients(path)
    if len(set(zip(map(int,loaded['date']),map(int,loaded['tele']),map(int,loaded['fwc']))))!=len(loaded['date']): raise ValueError('Duplicate generated coefficient keys')
    return dict(complete=True,day=record['day'],coefficient_rows=record['coefficient_rows'],all_hashes_verified=True,operational_ready=record['operational_ready'])

def load_for_production(output):
    """Candidate integration gate: never apply diagnostic cohorts operationally."""
    output=Path(output); verification=verify_output(output)
    if not verification['operational_ready']: raise ValueError('Diagnostic/incomplete native coefficients cannot enter production')
    record=json.loads((output/'completion.json').read_text())
    return load_coefficients(output/record['file'])

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--preliminary',type=Path,required=True); p.add_argument('--day',required=True); p.add_argument('--output',type=Path,required=True); p.add_argument('--metadata',type=Path); p.add_argument('--completeness-receipt',type=Path); p.add_argument('--allow-incomplete',action='store_true'); p.add_argument('--fit-config',type=Path); a=p.parse_args(); sys.addaudithook(deny_official)
    metadata=json.loads(a.metadata.read_text()) if a.metadata is not None else None
    print(json.dumps(process_file(a.preliminary,a.day,a.output,metadata=metadata,completeness_receipt=a.completeness_receipt,allow_incomplete=a.allow_incomplete,fit_config=a.fit_config),indent=2,allow_nan=False))

if __name__=='__main__': main()
