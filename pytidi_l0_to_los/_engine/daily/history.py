"""Causal, immutable white-trend snapshots from labelled seed/native records."""
import datetime as dt,hashlib,json,os,shutil,tempfile
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from calibration.generate_trend import KINDS,_new_row,process_records
from calibration.generate_xtk import deny_official,save,sha
from calibration.time_offsets import HISTORY_VALID_THROUGH,historical_offset,validate_offset
from calibration.trend import WhiteTrend,utc_noon_gps

SCHEMA='tidi-incremental-history-1'
RAW=('time','ut_date','ut_time','date','position','fw1_position','fw2_position','p_status')
ROOT=Path(__file__).resolve().parents[1]
CODE=('daily/history.py','calibration/generate_trend.py','calibration/trend.py','calibration/numerics.py','calibration/time_offsets.py')

def _digest(value):return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def _read(path):return json.loads(Path(path).read_text())
def _date(day):
    value=dt.date.fromisoformat(day)
    if value.isoformat()!=day:raise ValueError('Expected YYYY-MM-DD')
    return value

def _offset(day,value):
    if value is None:return historical_offset(day)
    value=validate_offset(value)
    if dt.date(1999,1,1)<=day<=HISTORY_VALID_THROUGH and value!=historical_offset(day):raise ValueError('Declared GPS–UTC offset disagrees with verified history')
    return value

def _native(directory):
    directory=Path(directory);receipt_path=directory/'completion.json';receipt=_read(receipt_path);report=_read(directory/'native_result.json')
    if receipt.get('schema')!='tidi-native-white-1' or not receipt.get('complete'):raise ValueError('Native white publication is incomplete/unready')
    if not report.get('complete') or report.get('reference_inputs_used') is not False or report.get('trend_history_read') is not False:raise ValueError('Expected independent completed native white production')
    ready=receipt.get('native_measurements_ready') is True and report.get('native_measurements_ready') is True
    empty=receipt.get('native_measurements_ready') is False and report.get('native_measurements_ready') is False and report.get('results')==[] and receipt.get('measurements')==0
    if not ready and not empty:raise ValueError('Native white has unresolved selected measurements')
    files=receipt.get('files_sha256',{})
    required={'cohort.json','native_result.json'}|({'measurements.json'} if ready else set())
    if not required<=files.keys():raise ValueError('Missing native publication hashes')
    checks={receipt_path:sha(receipt_path)}
    for name,digest in files.items():
        if Path(name).name!=name or not name or name.startswith('.'):raise ValueError('Unsafe native publication path')
        path=directory/name
        if sha(path)!=digest:raise ValueError('Native white publication hash mismatch')
        checks[path]=digest
    if report.get('cohort_sha256')!=files['cohort.json']:raise ValueError('Native cohort hash mismatch')
    records=_read(directory/'measurements.json') if ready else []
    if not isinstance(records,list) or len(records)!=receipt.get('measurements') or ready and not records:raise ValueError('Invalid native measurement record count')
    return records,dict(completion_sha256=checks[receipt_path],cohort_sha256=files['cohort.json'],measurements_sha256=files.get('measurements.json'),records=len(records),independent_native=True,state='ready_measurements' if ready else 'examined_no_FWC12_measurements'),checks

def _seed(path):
    WhiteTrend.read(path)
    with netcdf_file(path,mmap=False) as data:values={name:np.array(data.variables[name][:]) for name in RAW}
    rows={}
    for i,time in enumerate(values['time']):
        row={k:(float(v[i]) if k in ('date','position') else int(v[i])) for k,v in values.items()}
        year,doy=divmod(row['ut_date'],1000);day=dt.date(year,1,1)+dt.timedelta(days=doy-1)
        if day.year!=year or doy<1 or not 0<=row['ut_time']<86400:raise ValueError('Invalid seed UTC metadata')
        rows[int(time)]=row
    return rows

def seed_last_day(path):
    last = max(row['ut_date'] for row in _seed(path).values())
    return dt.datetime.strptime(str(last), '%Y%j').date().isoformat()


def _write_seed(path,rows):
    ordered=[rows[t] for t in sorted(rows)]
    with netcdf_file(path,'w',version=1) as data:
        data.createDimension('nrecs',None)
        for name in RAW+('fit_position',):
            values=[r['position' if name=='fit_position' else name] for r in ordered]
            variable=data.createVariable(name,KINDS[name],('nrecs',));variable[:]=values

def verify_history(directory):
    directory=Path(directory);report=_read(directory/'completion.json')
    if report.get('schema')!=SCHEMA or not report.get('complete'):raise ValueError('Incomplete history snapshot')
    if report.get('report_sha256')!=_digest({k:v for k,v in report.items() if k!='report_sha256'}):raise ValueError('History receipt hash mismatch')
    if directory.name!=report.get('snapshot_id') or _digest(report['identity'])!=directory.name:raise ValueError('History identity mismatch')
    if report['file']!='smooth_wft_FWC12.cdf':raise ValueError('Unexpected history product path')
    identity=report['identity'];day=_date(identity['cutoff_day']);cutoff=(day-dt.date(1980,1,6)).days*86400+86399+identity['cutoff_gps_utc_offset']
    if report['cutoff_day']!=identity['cutoff_day'] or report['cutoff_gps_seconds']!=cutoff:raise ValueError('History cutoff identity mismatch')
    if sha(directory/report['file'])!=report['sha256']:raise ValueError('History CDF hash mismatch')
    if sha(directory/'source_smoothing.json')!=report['source_smoothing_sha256']:raise ValueError('History source receipt hash mismatch')
    trend=WhiteTrend.read(directory/report['file'])
    if len(trend.time)!=report['records'] or np.any(trend.time>report['cutoff_gps_seconds']):raise ValueError('History exceeds causal cutoff')
    return report

def build_history(seed,native_outputs,cutoff_day,output,date_policy='gregorian',*,cutoff_gps_utc_offset=None,seed_before_day=None):
    """Publish output/<identity>/ with cutoff-filtered raw positions and source smoothing.

    Same-GPS scientific fields must match exactly. Only validated native UTC
    annotations can replace seed UTC annotations; existing fractional dates stay.
    """
    if date_policy not in ('gregorian','source_legacy'):raise ValueError('Explicit supported fractional-date policy required')
    day=_date(cutoff_day);offset=_offset(day,cutoff_gps_utc_offset);cutoff=(day-dt.date(1980,1,6)).days*86400+86399+offset;output=Path(output)
    code={name:sha(ROOT/name) for name in CODE};checks={};rows={};seed_info=None;seed_excluded=0
    if seed is not None:
        seed=Path(seed);deny_official('open',(seed,));checks[seed]=sha(seed);raw=_seed(seed);seed_excluded=sum(t>cutoff for t in raw);rows={t:r for t,r in raw.items() if t<=cutoff}
        seed_info=dict(sha256=checks[seed],records=len(raw),retained_records=len(rows),excluded_after_cutoff=seed_excluded,role='supplied_seed_not_native_production',fractional_dates_preserved=True)
        if seed_before_day is not None:
            before = int(_date(seed_before_day).strftime('%Y%j'))
            rows = {t: row for t, row in rows.items() if row['ut_date'] < before}
            seed_info.update(retained_records=len(rows), excluded_at_native_start=len(raw)-seed_excluded-len(rows),
                             native_start_day=seed_before_day)
    seed_times=set(rows);native={};native_info=[];native_excluded=0;other_filters=0
    for directory in native_outputs:
        records,info,source_checks=_native(directory);checks.update(source_checks);native_info.append(info)
        for record in records:
            row=_new_row(record,date_policy)
            if row['time']>cutoff:native_excluded+=1;continue
            if (row['fw1_position'],row['fw2_position'])!=(6,3):other_filters+=1;continue
            if row['time'] in native and native[row['time']]!=row:raise ValueError('Conflicting native white records at equal GPS')
            native[row['time']]=row
    corrections=[];duplicates=0
    for time,row in sorted(native.items()):
        old=rows.get(time)
        if old is None:continue
        if any(old[k]!=row[k] for k in ('time','position','fw1_position','fw2_position','p_status')):raise ValueError(f'Scientific seed/native conflict at GPS {time}')
        changed={k:dict(seed=old[k],native=row[k]) for k in ('ut_date','ut_time') if old[k]!=row[k]}
        if changed:
            corrections.append(dict(gps_seconds=time,fields=changed,reason='validated_native_UTC_replaces_seed_annotation',fractional_date_preserved=old['date']))
            for key in changed:old[key]=row[key]
        duplicates+=1
    if not rows and not native:raise ValueError('No white measurements on/before causal cutoff')
    normalized=[dict(gps_seconds=r['time'],utc_date=r['ut_date'],utc_seconds=r['ut_time'],fw1_position=r['fw1_position'],fw2_position=r['fw2_position'],position=r['position'],p_status=r['p_status']) for _,r in sorted(native.items())]
    identity=dict(schema=SCHEMA,cutoff_day=cutoff_day,cutoff_gps_utc_offset=offset,date_policy=date_policy,seed=seed_info,native=sorted(native_info,key=_digest),native_records_sha256=_digest(normalized),code_sha256=code)
    snapshot_id=_digest(identity);final=output/snapshot_id
    if final.exists():
        report=verify_history(final)
        if any(sha(path)!=digest for path,digest in checks.items()) or any(sha(ROOT/name)!=digest for name,digest in code.items()):raise ValueError('History input/code changed during lookup')
        return dict(report,snapshot_directory=str(final),trend_file=str(final/'smooth_wft_FWC12.cdf'),reused=True)
    output.mkdir(parents=True,exist_ok=True);temporary=Path(tempfile.mkdtemp(prefix='.history-',dir=output))
    try:
        input_seed=temporary/'seed_history.cdf'
        if rows:_write_seed(input_seed,rows)
        result_dir=temporary/'source';source_report=process_records(input_seed if rows else None,normalized,result_dir,date_policy=date_policy)
        path=temporary/'smooth_wft_FWC12.cdf';os.rename(result_dir/'smooth_wft_FWC12.cdf',path);os.rename(result_dir/'completion.json',temporary/'source_smoothing.json');result_dir.rmdir()
        if input_seed.exists():input_seed.unlink()
        if any(sha(path)!=digest for path,digest in checks.items()):raise ValueError('History input changed during snapshot generation')
        if any(sha(ROOT/name)!=digest for name,digest in code.items()):raise ValueError('History source code changed during generation')
        report=dict(schema=SCHEMA,complete=True,snapshot_id=snapshot_id,identity=identity,file=path.name,sha256=sha(path),source_smoothing_sha256=sha(temporary/'source_smoothing.json'),cutoff_day=cutoff_day,cutoff_gps_seconds=cutoff,cutoff_gps_utc_offset=offset,records=source_report['records'],seed_assisted=bool(seed_times),all_native=not bool(seed_times),seed_records=len(seed_times),seed_only_records=len(seed_times-set(native)),native_records=len(native),native_new_records=len(set(native)-seed_times),native_verified_seed_records=duplicates,native_gps_seconds=sorted(native),seed_excluded_after_cutoff=seed_excluded,native_excluded_after_cutoff=native_excluded,other_filter_records=other_filters,metadata_corrections=corrections,fractional_date_policy='seed_preserved_new_'+date_policy,source_smoothing_preserved=True,official_winds_read=False,nominal_smoothing_half_window_days=2.5)
        report['report_sha256']=_digest(report)
        save(temporary/'completion.json',report)
        try:os.rename(temporary,final)
        except OSError:
            if not final.exists():raise
            existing=verify_history(final)
            if existing!=report:raise ValueError('Concurrent history publication conflict')
        return dict(report,snapshot_directory=str(final),trend_file=str(final/path.name),reused=False)
    finally:
        if temporary.exists():shutil.rmtree(temporary)

def history_readiness(snapshot,target_day,gps_utc_offset,*,reference_offsets=None,max_age_s=None):
    """Report source lookup coverage/finality; raw-file inventory is a separate gate.

    reference_offsets maps YYYYDOY→GPS–UTC seconds. No measurements at arbitrary
    window endpoints or every intervening day are required by this helper.
    """
    directory=Path(snapshot);directory=directory.parent if directory.suffix.lower()=='.cdf' else directory;report=verify_history(directory);trend=WhiteTrend.read(directory/report['file']);day=_date(target_day);offset=_offset(day,gps_utc_offset)
    with netcdf_file(directory/report['file'],mmap=False) as data:raw={name:np.array(data.variables[name][:]) for name in RAW}
    queries=[dict(kind='target',day=target_day,gps_seconds=utc_noon_gps(day,offset))]
    for code,value in sorted((reference_offsets or {}).items(),key=lambda pair:str(pair[0])):
        text=str(code)
        if len(text)!=7 or not text.isdigit():raise ValueError('Reference date must be YYYYDOY')
        year,doy=divmod(int(text),1000);date=dt.date(year,1,1)+dt.timedelta(days=doy-1)
        if doy<1 or date.year!=year:raise ValueError('Invalid reference date')
        queries.append(dict(kind='reference',day=date.isoformat(),gps_seconds=utc_noon_gps(date,_offset(date,value))))
    results=[];radius=np.float32(np.float32(2.5)/np.float32(365.25));native=set(report['native_gps_seconds'])
    for query in queries:
        lookup=trend.lookup(query['gps_seconds'],max_age_s);row=lookup['row'];center=trend.date[row];selection=np.flatnonzero(np.abs(np.float32(trend.date-center))<=radius);times=trend.time[selection];needed=int(trend.time[row])+216000;closed=report['cutoff_gps_seconds']>=needed
        records=[{k:float(v[i]) if k in ('date','position') else int(v[i]) for k,v in raw.items()} for i in selection]
        dependency=dict(query_gps_seconds=query['gps_seconds'],lookup_state=lookup['state'],selected_time=int(trend.time[row]),selected_fit_position=float(trend.fit_position[row]),selected_status=int(trend.status[row]),raw_source_window_records=records)
        dependency_hash=_digest(dependency)
        support=dict(source_center_date=float(center),source_radius=float(radius),source_lower_date=float(np.float32(center-radius)),source_upper_date=float(np.float32(center+radius)),records=len(selection),first_gps_seconds=int(times[0]),last_gps_seconds=int(times[-1]),native_verified_records=sum(int(t) in native for t in times),seed_only_records=sum(int(t) not in native for t in times),invalid_positions=int(np.count_nonzero((trend.position[selection]<0)|(trend.position[selection]>160))),nominal_required_through_gps_seconds=needed,cutoff_closed=closed,raw_input_inventory_verified=False,finality='requires_raw_input_inventory' if closed else 'provisional_cutoff')
        results.append(dict(**query,lookup=lookup,smoothing_support=support,dependencies_sha256=dependency_hash))
    return dict(schema=SCHEMA,snapshot_id=report['snapshot_id'],cutoff_day=report['cutoff_day'],target_day=target_day,lookups=results,dependencies_sha256=_digest([dict(kind=r['kind'],day=r['day'],dependencies_sha256=r['dependencies_sha256']) for r in results]),ready_for_source_lookup=all(r['lookup']['usable'] for r in results),all_nominal_windows_cutoff_closed=all(r['smoothing_support']['cutoff_closed'] for r in results),ready_for_final_processing=None,raw_input_inventory_required=True,coverage_policy=dict(mode='source_nearest') if max_age_s is None else dict(mode='max_age',seconds=max_age_s),seed_assisted=report['seed_assisted'])
