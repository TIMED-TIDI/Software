"""Generate a source D005 background file from one nominal TL0 file and SHP."""
import argparse,datetime as dt,hashlib,json,os,shutil,sys,tempfile
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from .background import candidates,evaluate
from .generate_xtk import sha,save,deny_official
from .time_offsets import validate_offset,historical_offset,HISTORY_VALID_THROUGH

SCHEMA='tidi-background-generator-1'
UTC_POLICY='gps_minus_explicit_offset_complete_seconds_v1'

class _ClassicWriter(netcdf_file):
    """Write scalars before interleaved records (SciPy1.11 sorts scalars last)."""
    def _write_var_array(self):
        if not self.variables: return super()._write_var_array()
        from scipy.io._netcdf import NC_VARIABLE
        self.fp.write(NC_VARIABLE); self._pack_int(len(self.variables))
        names=sorted(self.variables,key=lambda name:self.variables[name].isrec)
        for name in names: self._write_var_metadata(name)
        self.__dict__['_recsize']=sum(v._vsize for v in self.variables.values() if v.isrec)
        for name in names: self._write_var_data(name)

FIELDS={
    'time':('i',('nbck',),'s'),'ms_time':('h',('nbck',),'ms'),'rec_index':('i',('nbck',),'unitless'),
    'ut_date':('c',('nbck','date_len'),'yyyydoy'),'ut_time':('i',('nbck',),'milliseconds since midnight'),
    'lamp_status':('b',('nbck',),'unitless'),'fw_positions':('b',('nbck','nfw'),'1-8'),
    'table_id':('i',('nbck',),'unitless'),'exp_count':('i',('nbck',),'unitless'),
    'elevations':('f',('nbck','ntele'),'deg'),'binningtab':('i',('nbck',),'unitless'),
    'int_period':('f',('nbck',),'s'),'spectra':('h',('nbck','nbins'),'counts'),'gain':('b',('nbck',),'unitless'),
    'p_status':('i',('nbck',),'unitless, 0=ok'),'coefs':('f',('nbck','maxorder'),'unitless'),
    'cr_cnt':('i',('nbck',),'unitless'),'norder':('i',(),'unitless')}
BOOLEAN_FIELDS={'sc_warn':'spacecraft_warning','in_saa':'in_saa','fw_error':'filter_wheel_error','elev_error':'elevation_error','data_ok':'data_invalid','sun_avoid':'sun_avoidance','tel_time_err':'telescope_timing_error','fw_time_err':'filter_wheel_timing_error','shut_time_err':'shutter_timing_error'}
for _name in BOOLEAN_FIELDS: FIELDS[_name]=('c',('nbck','onechar'),'T/F')
FIELDS['fw_pos_errors']=('c',('nbck','nfw','onechar'),'T/F'); FIELDS['shut_positions']=('c',('nbck','ntele','onechar'),'O/C')

def array_digest(value):
    array=np.asarray(value); dtype=array.dtype.newbyteorder('=')
    return hashlib.sha256(array.astype(dtype,copy=False).tobytes()).hexdigest()

def read_shapes(path,gains):
    with netcdf_file(path,mmap=False) as data:
        order=int(data.dimensions['order'])
        if not 1<=order<=8 or int(data.model_order)!=order: raise ValueError('Invalid source SHP model order')
        shapes={g:(np.array(data.variables[f'bg0_G{g}'][:],'f4'),np.array(data.variables[f'bgKernal_G{g}'][:],'f4').T) for g in gains}
    for mean,kernel in shapes.values():
        if mean.shape!=(255,) or kernel.shape!=(255,order) or not np.all(np.isfinite(mean)) or not np.all(np.isfinite(kernel)): raise ValueError('Invalid native background SHP basis')
    return order,shapes

def unique_candidates(tl0):
    """Source history resets for each nominal file; no guessed cross-file carry."""
    rows=candidates(tl0); seen={}; retained=[]; duplicates=0
    with Path(tl0).open('rb') as stream:
        for packet in rows:
            key=(packet['gps_seconds'],packet['centisecond']); stream.seek(packet['file_offset']); raw=stream.read(475)
            if len(raw)!=475: raise ValueError('Candidate packet no longer available')
            digest=hashlib.sha256(raw).hexdigest()
            if key in seen:
                if seen[key]!=digest: raise ValueError(f'Conflicting native background packets at {key}')
                duplicates+=1; continue
            seen[key]=digest; packet['packet_sha256']=digest; retained.append(packet)
    if not retained: raise ValueError('No native background coverage; no null/undefined source record published')
    keys=[(p['gps_seconds'],p['centisecond']) for p in retained]
    if keys!=sorted(keys): raise ValueError('Native background clocks are unordered')
    return retained,duplicates

def prepare_arrays(records,shapes,order,day,offset):
    n=len(records); arrays={}; date=dt.date.fromisoformat(day); epoch=dt.datetime(1980,1,6); dates=[]; ut=[]
    for packet in records:
        gps=int(packet['gps_seconds']); cs=int(packet['centisecond'])
        if not 0<=gps<=np.iinfo('i4').max or not 0<=cs<100: raise ValueError('Invalid source GPS/centisecond representation')
        utc=epoch+dt.timedelta(seconds=gps-offset,milliseconds=cs*10); current=utc.date()
        if current<=HISTORY_VALID_THROUGH and historical_offset(current)!=offset: raise ValueError('Background span crosses or disagrees with verified GPS-UTC offsets; supply split input')
        dates.append(current); ut.append(((utc.hour*60+utc.minute)*60+utc.second)*1000+cs*10)
    if date not in dates: raise ValueError('Requested nominal day has no selected native background packets')
    arrays['time']=np.array([p['gps_seconds'] for p in records],'i4'); arrays['ms_time']=np.array([p['centisecond']*10 for p in records],'i2'); arrays['rec_index']=np.arange(1,n+1,dtype='i4')
    arrays['ut_date']=np.array([list(f'{d.year:04d}{d.timetuple().tm_yday:03d}') for d in dates],'S1'); arrays['ut_time']=np.array(ut,'i4')
    for target,key in BOOLEAN_FIELDS.items(): arrays[target]=np.array([['T' if bool(p[key])!=(target=='data_ok') else 'F'] for p in records],'S1')
    arrays['fw_pos_errors']=np.array([[['T' if p[f'fw{i}_position_error'] else 'F'] for i in (1,2)] for p in records],'S1')
    arrays['shut_positions']=np.array([[['O' if p[f'shutter{i}_open'] else 'C'] for i in range(1,5)] for p in records],'S1')
    arrays['fw_positions']=np.array([[p['fw1_position'],p['fw2_position']] for p in records],'i1')
    for target,key in [('lamp_status','lamp_status'),('table_id','scan_table_id'),('exp_count','exposure_count'),('binningtab','binning_table_id'),('int_period','integration_time_s')]: arrays[target]=np.array([p[key] for p in records],FIELDS[target][0]+'4' if FIELDS[target][0] in ('i','f') else 'i1')
    arrays['elevations']=np.array([p['telescope_elevation_degrees'][::-1] for p in records],'f4'); arrays['spectra']=np.array([p['engineering_counts'] for p in records],'i2'); arrays['gain']=np.array([p['binning_table_id']%10 for p in records],'i1')
    coefs=np.zeros((n,8),'f4'); status=[]; contamination=[]; numerical_errors=[]
    for row,packet in enumerate(records):
        mean,kernel=shapes[int(arrays['gain'][row])]
        result=evaluate(packet['engineering_counts'],kernel,mean,packet['source_status_without_shutter'],packet['saturated_background'])
        if not np.all(np.isfinite(result['coefficients'])): raise ValueError('Nonfinite native background coefficients')
        coefs[row,:order]=result['coefficients']; status.append(result['p_status']); contamination.append(result['cr_count'])
        if result['cubic_status'] or result['cr_count']==255: numerical_errors.append(dict(row=row,gps_seconds=packet['gps_seconds'],cubic_status=result['cubic_status'],cr_count=result['cr_count']))
    arrays.update(coefs=coefs,p_status=np.array(status,'i4'),cr_cnt=np.array(contamination,'i4'),norder=np.array(order,'i4'))
    coverage=dict(nominal_day_rows=dates.count(date),previous_utc_rows=sum(d<date for d in dates),following_utc_rows=sum(d>date for d in dates),first_utc=dates[0].isoformat(),last_utc=dates[-1].isoformat(),spillover_retained=True,scope='nominal_file')
    return arrays,coverage,numerical_errors

def write_file(path,arrays,provenance,created):
    if path.exists(): raise FileExistsError(path)
    with _ClassicWriter(path,'w',version=1) as data:
        for name,size in [('nbck',None),('onechar',1),('date_len',7),('nfw',2),('ntele',4),('nbins',255),('maxorder',8)]: data.createDimension(name,size)
        attrs=dict(title='entire science data (packet0) records containing spectra determined to be background',data_product_type='ROUTINE, LEVEL1',mission='TIMED',source='TIDI_PYTHON',data_product_version='005',product_format_version='1.00',software_version='01.00',software_name='TIDI Python background generator',reference_software_name='GETBACKGROUND',reference_software_version='2.00',calibration_version='See instrument parameter file name',filename=path.name,input_file=provenance['tl0']['file'],shapes_file=provenance['shp']['file'],date_created=created.strftime('%Y%j%H%M%S'),missionTime_range='unlimited',python_provenance_json=json.dumps(provenance,sort_keys=True,allow_nan=False),python_scope='nominal_file_all_spillover',python_utc_metadata_policy=UTC_POLICY,python_unused_coefficient_padding='zero; only first norder coefficients are defined by source model')
        for name,value in attrs.items(): setattr(data,name,value)
        for name,(kind,dimensions,units) in FIELDS.items():
            variable=data.createVariable(name,kind,dimensions); variable.units=units; variable.long_name=name.replace('_',' ')
            if dimensions: variable[:]=arrays[name]
            else: variable.data[...]=arrays[name]
        data.variables['spectra'].missing_value=np.int16(-1)
    with netcdf_file(path,mmap=False) as data:
        for name,values in arrays.items():
            value=data.variables[name].data if name=='norder' else data.variables[name][:]
            if not np.array_equal(value,values): raise ValueError(f'Background serialization changed {name}')

def process_file(tl0,shp,output,*,day,gps_utc_offset):
    """Create one immutable nominal-file product, retaining every UTC spillover row."""
    tl0=Path(tl0); shp=Path(shp); output=Path(output); date=dt.date.fromisoformat(day); offset=validate_offset(gps_utc_offset)
    if date.isoformat()!=day: raise ValueError('Day must use YYYY-MM-DD')
    if output.exists(): raise FileExistsError(output)
    inputs=dict(tl0=dict(file=tl0.name,sha256=sha(tl0)),shp=dict(file=shp.name,sha256=sha(shp))); records,duplicates=unique_candidates(tl0)
    gains=sorted({p['binning_table_id']%10 for p in records})
    if not set(gains)<={1,2,3}: raise ValueError('Unsupported source background gain; unsafe gain4/uninitialized-source branch is not reproduced')
    order,shapes=read_shapes(shp,gains); arrays,coverage,errors=prepare_arrays(records,shapes,order,day,offset)
    if sha(tl0)!=inputs['tl0']['sha256'] or sha(shp)!=inputs['shp']['sha256']: raise ValueError('Native background input changed during generation')
    provenance=dict(**inputs,day=day,gps_utc_offset_seconds=offset,utc_metadata_policy=UTC_POLICY,wheel_error_history='source_reset_at_nominal_file_start',duplicate_background_packets=duplicates,coverage=coverage,selected_packet_sha256=hashlib.sha256(''.join(p['packet_sha256'] for p in records).encode()).hexdigest())
    output.parent.mkdir(parents=True,exist_ok=True); temporary=Path(tempfile.mkdtemp(prefix='.background-',dir=output.parent)); created=dt.datetime.now(dt.timezone.utc)
    try:
        code=date.year*1000+date.timetuple().tm_yday; path=temporary/f'TIDI_PY_{code}_P0100_S0100_D005_R01.BGD'; write_file(path,arrays,provenance,created)
        report=dict(schema=SCHEMA,complete=True,day=day,file=path.name,sha256=sha(path),bytes=path.stat().st_size,rows=len(records),norder=order,provenance=provenance,array_sha256={name:array_digest(value) for name,value in arrays.items()},native_generation_complete_before_reference_comparison=True,supplied_background_used=False,official_observations_used=False,utc_metadata_policy=UTC_POLICY,source_utc_metadata_repair=True,numerical_exception_rows=errors,code_sha256={name:sha(Path(__file__).with_name(name)) for name in ('generate_background.py','background.py','numerics.py','time_offsets.py')},root_code_sha256={'tidi_tl0_reader.py':sha(Path(__file__).resolve().parent.parent/'tidi_tl0_reader.py')},runtime=dict(python=sys.version.split()[0],numpy=np.__version__,scipy=__import__('scipy').__version__))
        save(temporary/'completion.json',report)
        if output.exists(): raise FileExistsError(output)
        os.rename(temporary,output)
    finally:
        if temporary.exists(): shutil.rmtree(temporary)
    return report

def verify_output(output):
    output=Path(output); report=json.loads((output/'completion.json').read_text()); path=output/report['file']
    if report.get('schema')!=SCHEMA or not report.get('complete') or path.parent!=output or path.suffix!='.BGD' or sha(path)!=report['sha256']: raise ValueError('Invalid background publication')
    with netcdf_file(path,mmap=False) as data:
        if set(data.variables)!=set(FIELDS) or data.python_utc_metadata_policy.decode()!=UTC_POLICY: raise ValueError('Wrong background variable/UTC policy contract')
        for name,(kind,dimensions,units) in FIELDS.items():
            v=data.variables[name]; value=v.data if name=='norder' else v[:]
            if v.dimensions!=dimensions or v.typecode()!=kind or array_digest(value)!=report['array_sha256'][name]: raise ValueError(f'Background contract/hash changed: {name}')
        clocks=np.asarray(data.variables['time'][:],'i8')*1000+data.variables['ms_time'][:]
        if len(clocks)!=report['rows'] or np.any(np.diff(clocks)<=0) or int(data.variables['norder'].data)!=report['norder']: raise ValueError('Background identity/order changed')
    return dict(complete=True,rows=report['rows'],variables_verified=len(FIELDS),all_hashes_verified=True)

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--tl0',type=Path,required=True); p.add_argument('--shp',type=Path,required=True); p.add_argument('--day',required=True); p.add_argument('--gps-utc-offset',type=int,required=True); p.add_argument('--output',type=Path,required=True); a=p.parse_args(); sys.addaudithook(deny_official)
    report=process_file(a.tl0,a.shp,a.output,day=a.day,gps_utc_offset=a.gps_utc_offset)
    print(json.dumps(dict(output=str(a.output),coverage=report['provenance']['coverage'],verification=verify_output(a.output),numerical_exception_rows=len(report['numerical_exception_rows'])),indent=2))

if __name__=='__main__': main()
