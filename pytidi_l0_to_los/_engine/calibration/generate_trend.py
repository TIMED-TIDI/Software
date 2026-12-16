"""Maintain a source-compatible white-light trend from fitted calibration records."""
import argparse,csv,datetime as dt,hashlib,json,os,shutil,sys,tempfile
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from .generate_xtk import sha,save,deny_official
from .time_offsets import historical_offset,HISTORY_VALID_THROUGH,validate_offset
from .trend import smooth_positions,WhiteTrend

SCHEMA='tidi-white-trend-generator-1'
KINDS={'time':'i','ut_date':'i','ut_time':'i','date':'f','rec_index':'i','position':'f','fit_position':'f','shift':'f','fw1_position':'i','fw2_position':'i','p_status':'h'}

def read_measurements(path):
    """CSV is an upstream data interchange, not a per-day configuration mapping."""
    path=Path(path); required={'gps_seconds','utc_date','utc_seconds','fw1_position','fw2_position','position'}; rows=[]
    with path.open(newline='') as stream:
        reader=csv.DictReader(stream)
        if not required<=set(reader.fieldnames or []): raise ValueError('Missing native white-light measurement columns')
        for row in reader:
            record={k:int(row[k]) for k in required-{'position'}}; record['position']=float(row['position']); record['p_status']=int(row.get('p_status') or 0); rows.append(record)
    return rows

def _new_row(record,date_policy):
    required={'gps_seconds','utc_date','utc_seconds','fw1_position','fw2_position','position'}
    if not required<=record.keys(): raise ValueError('Incomplete white-light measurement')
    for key in required-{'position'}:
        if isinstance(record[key],bool) or not isinstance(record[key],(int,np.integer)): raise ValueError(f'Expected integer {key}')
    year,doy=divmod(int(record['utc_date']),1000); date=dt.date(year,1,1)+dt.timedelta(days=doy-1); seconds=int(record['utc_seconds']); position=np.float32(record['position']); gps=int(record['gps_seconds']); status=record.get('p_status',0)
    if doy<1 or date.year!=year or not 0<=seconds<86400: raise ValueError('Invalid white-light UTC clock')
    if not np.isfinite(position) or isinstance(status,bool) or not isinstance(status,(int,np.integer)) or not -32768<=status<=32767: raise ValueError('Invalid white-light position/status')
    offset=validate_offset(gps-((date-dt.date(1980,1,6)).days*86400+seconds))
    if date<=HISTORY_VALID_THROUGH and offset!=historical_offset(date): raise ValueError('White-light GPS and UTC clocks disagree')
    if not 0<=gps<=np.iinfo('i4').max: raise ValueError('GPS time exceeds source classic-NetCDF int32 representation')
    fw1,fw2=int(record['fw1_position']),int(record['fw2_position'])
    if not 1<=fw1<=8 or not 1<=fw2<=8: raise ValueError('Invalid calibration wheel positions')
    if date_policy=='gregorian': days=(dt.date(year+1,1,1)-dt.date(year,1,1)).days
    elif date_policy=='source_legacy': days=366 if year in (2004,2008,2012) else 365
    else: raise ValueError('Explicit source_legacy or gregorian fractional-date policy required')
    fractional=np.float32(np.float32(year)+np.float32(np.float32(doy)+np.float32(np.float32(seconds)/np.float32(86400)))/np.float32(days))
    return dict(time=gps,ut_date=int(record['utc_date']),ut_time=seconds,date=float(fractional),position=float(position),fw1_position=fw1,fw2_position=fw2,p_status=int(status))

def process_records(history,measurements,output,*,date_policy):
    """Merge raw fitted positions and rerun source smoothing; never extrapolate."""
    if date_policy not in ('source_legacy','gregorian'): raise ValueError('Explicit fractional-date policy required')
    output=Path(output)
    if output.exists(): raise FileExistsError(output)
    rows={}; history_receipt=None
    if history is not None:
        history=Path(history); history_hash=sha(history); trend=WhiteTrend.read(history)
        with netcdf_file(history,mmap=False) as data:
            values={name:np.array(data.variables[name][:]) for name in ('time','ut_date','ut_time','date','position','fw1_position','fw2_position','p_status')}
        if np.any(values['ut_time']<0) or np.any(values['ut_time']>=86400): raise ValueError('Expected source ut_time values in seconds')
        for i,time in enumerate(values['time']): rows[int(time)]={k:(float(v[i]) if k in ('date','position') else int(v[i])) for k,v in values.items()}
        history_receipt=dict(file=history.name,sha256=history_hash,records=len(rows))
    added=duplicates=other_filters=0; measurement_hash=hashlib.sha256()
    for record in measurements:
        row=_new_row(record,date_policy)
        measurement_hash.update((json.dumps(row,sort_keys=True,allow_nan=False)+'\n').encode())
        if (row['fw1_position'],row['fw2_position'])!=(6,3): other_filters+=1; continue
        old=rows.get(row['time'])
        if old is not None:
            if any(old[k]!=row[k] for k in row if k!='date'): raise ValueError(f'Conflicting native white-light measurements at GPS {row["time"]}')
            duplicates+=1; continue
        rows[row['time']]=row; added+=1
    if not rows: raise ValueError('No FWC12 white-light measurements')
    ordered=[rows[time] for time in sorted(rows)]; values={k:np.array([r[k] for r in ordered],dtype='f4' if k in ('date','position') else 'i4') for k in ordered[0]}; fit,meta=smooth_positions(values['date'],values['position'])
    if np.any(meta['regression_status']): raise ValueError('Source smoothing regression failed; no trend published')
    values.update(fit_position=fit,shift=np.float32(values['position']-fit),rec_index=np.arange(1,len(fit)+1,dtype='i4')); values['p_status']=values['p_status'].astype('i2')
    if history is not None and sha(history)!=history_hash: raise ValueError('White-light history changed during smoothing')
    output.parent.mkdir(parents=True,exist_ok=True); temporary=Path(tempfile.mkdtemp(prefix='.white-trend-',dir=output.parent)); path=temporary/'smooth_wft_FWC12.cdf'
    try:
        with netcdf_file(path,'w',version=1) as data:
            data.title='TIDI Shift'; data.mission='TIMED'; data.software_name='TIDI Python white-light trend'; data.software_version='01.00'; data.source='TIDI_PYTHON'; data.fractional_date_policy='history_preserved_new_'+date_policy; data.filename=path.name; data.input_file=history.name if history is not None else 'native white-light fit records'; data.createDimension('nrecs',None); data.createDimension('onechar',1)
            for name,kind in KINDS.items():
                variable=data.createVariable(name,kind,('nrecs',)); variable[:]=values[name]
                if name=='time': variable.units='seconds'; variable.long_name='time since GPS epoch of the measurement'
                elif name=='ut_time': variable.units='seconds since midnight UTC'
                elif name=='ut_date': variable.units='yyyydoy'
                elif name=='p_status': variable.long_name='source processing status; 0=ok'
        check=WhiteTrend.read(path)
        if not np.array_equal(check.fit_position,fit) or not np.array_equal(check.position,values['position']): raise ValueError('White-light trend round-trip failed')
        report=dict(schema=SCHEMA,complete=True,file=path.name,sha256=sha(path),history=history_receipt,added_records=added,duplicate_records=duplicates,other_filter_records=other_filters,records=len(fit),normalized_measurements_sha256=measurement_hash.hexdigest(),date_policy='history_preserved_new_'+date_policy,source_smoothing_preserved=True,raw_calibration_extraction_performed=False,invalid_raw_positions=int(np.count_nonzero((values['position']<0)|(values['position']>160))),invalid_fitted_positions=int(np.count_nonzero((fit<0)|(fit>160))),nominal_provisional_window_days=2.5,notes='Source smoothing uses future neighbors within 2.5 days; late values are recomputed as measurements arrive. Invalid source positions are preserved, not silently filtered.',code_sha256={n:sha(Path(__file__).with_name(n)) for n in ['generate_trend.py','trend.py','numerics.py']})
        save(temporary/'completion.json',report)
        if output.exists(): raise FileExistsError(output)
        os.rename(temporary,output)
    finally:
        if temporary.exists(): shutil.rmtree(temporary)
    return report

def main():
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--history',type=Path); parser.add_argument('--measurements',type=Path); parser.add_argument('--date-policy',choices=('source_legacy','gregorian'),required=True); parser.add_argument('--output',type=Path,required=True); a=parser.parse_args(); sys.addaudithook(deny_official)
    if a.history is None and a.measurements is None: parser.error('Provide history, measurements, or both')
    print(json.dumps(process_records(a.history,[] if a.measurements is None else read_measurements(a.measurements),a.output,date_policy=a.date_policy),indent=2))

if __name__=='__main__': main()
