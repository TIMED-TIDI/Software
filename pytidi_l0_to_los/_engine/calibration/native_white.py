"""Native FWC12 white-light measurements from authoritative L0/bin definitions.

Only measured bias-II→background→white windows are published.
A fresh-process bias-II group may start mid-sequence if both source integration
times are present. No correction vectors are initialized to zero.
Unrelated callbacks, unresolved state and cross-file conflicts stay explicit.
"""
import argparse,copy,csv,datetime as dt,hashlib,json,os,shutil,sys,tempfile
from pathlib import Path
import numpy as np
from tidi_tl0_reader import TL0Record
from .bin_definitions import load_definitions
from .generate_xtk import sha,save,deny_official
from .time_offsets import validate_offset,historical_offset,HISTORY_VALID_THROUGH
from .white_calibration import decode_record,fit_measurement,mean_correction,ALL_ON_POLICY
from .white_stream import native_metadata,initial_state,transition,TestAnalyzeBuffer
from .white_bias_diagnostics import apply_bias_II,source_gain

F=np.float32
SCHEMA='tidi-native-white-1'
SOURCE_BEHAVIOR_VERSION='2026.11.14.1'
BOOTSTRAP_POLICY='source_measured_bias_II_v1'
VALIDATED_TABLE_IDS=(11001,11002,11003)
RECORD_FIELDS=('gps_seconds','utc_date','utc_seconds','fw1_position','fw2_position','position','p_status')
ROOT=Path(__file__).resolve().parents[1]
CODE_NAMES=tuple('calibration/'+n for n in ('native_white.py','white_calibration.py','white_stream.py','white_bias_diagnostics.py','bin_definitions.py','time_offsets.py','generate_xtk.py','trend.py','xtk.py','numerics.py'))+('tidi_tl0_reader.py','tidi_calibration.py','tidi_los_inputs.py')
IMPORTED_CODE_SHA256={name:sha(ROOT/name) for name in CODE_NAMES}

def deny_references(event,args):
    deny_official(event,args)
    if event=='open' and isinstance(args[0],(str,bytes,os.PathLike)) and str(args[0]).upper().endswith(('.CDF','.XTK','.BGD','.NPZ')):raise PermissionError('Native white production excludes supplied trend/calibration products and references')

def source_position(value):
    """Active EPET format1213 F8.3 write followed by READ_WHITE_TREND REAL*4."""
    value=F(value)
    if not np.isfinite(value):raise ValueError('Nonfinite source white position')
    text=f'{float(value):8.3f}'
    if len(text)>8:raise ValueError('Source F8.3 position field would overflow')
    return float(F(text))

def read_record(row,paths):
    with paths[row['source_file']].open('rb') as stream:
        stream.seek(row['file_offset']);header=stream.read(10);payload=stream.read(row['record_length']-10)
    if len(header)!=10 or header[:3]!=b'\x8a\xd8\x00' or int.from_bytes(header[3:5],'big')!=row['record_length'] or len(payload)!=row['record_length']-10:raise ValueError('Native packet framing changed')
    if int.from_bytes(header[5:9],'big')!=row['gps_seconds'] or header[9]!=row['centisecond']:raise ValueError('Native packet time identity changed')
    return TL0Record(row['file_offset'],0,row['record_length'],header[5:10],payload)

def load_metadata(paths):
    paths=[Path(p).resolve() for p in paths];rows=[];seen={};duplicates=0;files=[]
    for source,path in enumerate(paths):
        deny_official('open',(str(path),));files.append(dict(file=path.name,sha256=sha(path)))
        for row in native_metadata(path):
            row['source_file']=source;clock=(row['gps_seconds'],row['centisecond'])
            if clock in seen:
                prior=seen[clock]
                if read_record(prior,paths).data!=read_record(row,paths).data:raise ValueError('Conflicting same-time packet0 across native files')
                duplicates+=1;continue
            seen[clock]=row;rows.append(row)
    rows.sort(key=lambda r:(r['gps_seconds'],r['centisecond']))
    for index,row in enumerate(rows):row['packet_id']=index
    return paths,rows,files,duplicates

def measured_bias_bootstrap(inputs,first_call):
    """Prove measured input availability, not successful numerical calibration.

    EPET_BIAS_II_FIT selects the first two positive integration times separated
    by >.005 s; it does not require exposure zero or 160 images. Preserve that
    metadata calculation exactly. Numerical decoding and vector updates remain
    mandatory before a white measurement can be published.

    A replay may start at a real reset or the explicitly empty fresh-process
    transfer buffer. This is control-state provenance, never zero corrections.
    Arbitrary midstream callbacks cannot become new initialization points.
    """
    if not inputs or not first_call.get('no_prior_nonmarker',False):return None
    if len({(r['binning_table_id'],r['gain_index']) for r in inputs})!=1:return None
    raw=np.asarray([r['integration_time_raw'] for r in inputs],'f4')
    times=F(F(.001)*F(F(raw*F(.01))*F(1000)))
    selected=[]
    for time in times:
        if not selected and time>0:selected.append(time)
        if selected and time>0 and abs(F(time-selected[0]))>F(.005) and len(selected)==1:selected.append(time)
    if len(selected)!=2:return None
    counts=[int(np.count_nonzero(np.abs(F(times-t))<F(.005))) for t in selected]
    if min(counts)==0:return None
    reset=first_call.get('reset_event',-1)
    return dict(policy=BOOTSTRAP_POLICY,entry='observed_source_reset' if reset>=0 else 'explicit_fresh_process_buffer',observed_reset=reset>=0,first_exposure_count=int(inputs[0]['exposure_count']),exposures=len(inputs),integration_seconds=list(map(float,selected)),integration_counts=counts,correction_defaults_used=False,numerical_vector_updates_required=True)


def metadata_plan(rows,day,offset,seed=0):
    """Source callbacks plus measured-bootstrap windows; native metadata only."""
    controls=initial_state(seed,'explicit source control initializer; empty transfer buffer, correction state unknown');buffer=TestAnalyzeBuffer();events=[];first_calls={};latest_reset=-1;reset_source=None;nonmarker_since_reset=[]
    def take(batch,source_file):
        nonlocal latest_reset,reset_source,nonmarker_since_reset
        for event in batch:
            event['source_file']=source_file
            if event['kind']=='reset_image_buffer':latest_reset=len(events);reset_source=source_file;nonmarker_since_reset=[]
            if event['kind']=='test_analyze' and event['pid']!=49:
                first_calls.setdefault(event['packet_id'],dict(event_index=len(events),reset_event=latest_reset,reset_source_file=reset_source,no_prior_nonmarker=not nonmarker_since_reset));nonmarker_since_reset.append(event['packet_id'])
            events.append(event)
        buffer.apply(batch)
    for row in rows:
        controls,batch=transition(controls,row,hk_ready=row['hk_ready']);take(batch,row['source_file'])
        if any(e['kind']=='halt_missing_housekeeping' for e in batch):raise ValueError('Source native calibration stream ends for missing housekeeping')
    controls,batch=transition(controls,eof=True);take(batch,rows[-1]['source_file'] if rows else None);by_id={r['packet_id']:r for r in rows};windows=[];other_dates=0
    for index,group in enumerate(buffer.groups):
        if group['routine']!='EPET_WHITE_FIT' or not group['member_ids']:continue
        members=[by_id[i] for i in group['member_ids']]
        if {(r['fw1_position'],r['fw2_position']) for r in members}!={(6,3)}:continue
        real_last=group.get('source_real_last_id');last=by_id.get(real_last,members[-1]);date=(dt.datetime(1980,1,6)+dt.timedelta(seconds=last['gps_seconds']-offset)).date().isoformat()
        if date!=day:other_dates+=1;continue
        if real_last!=members[-1]['packet_id']:
            windows.append(dict(white_group=index,state='source_real_last_slot_differs_from_white_member',white_member_ids=group['member_ids']));continue
        identity={(r['binning_table_id'],r['gain_index']) for r in members};anchors=[]
        for j,prior in enumerate(buffer.groups[:index]):
            if prior['routine']!='EPET_BIAS_II_FIT' or not prior['member_ids']:continue
            inputs=[by_id[i] for i in prior['member_ids']];info=first_calls.get(inputs[0]['packet_id'],{})
            proof=measured_bias_bootstrap(inputs,info)
            if {(r['binning_table_id'],r['gain_index']) for r in inputs}==identity and proof is not None:anchors.append((j,prior,info,proof))
        if not anchors:
            windows.append(dict(white_group=index,state='missing_measured_bias_bootstrap',white_member_ids=group['member_ids']));continue
        anchor_index,anchor,info,bootstrap=anchors[-1]
        selected_groups=buffer.groups[anchor_index:index+1];source_files={by_id[i]['source_file'] for g in selected_groups for i in g['member_ids']+[g['marker_id']] if i is not None}
        if len(source_files)!=1 or (info['reset_event']>=0 and info['reset_source_file'] not in source_files):
            windows.append(dict(white_group=index,state='unsupported_cross_file_calibration_window',white_member_ids=group['member_ids']));continue
        # Arrays are GLOBAL source state. Every intervening update is evaluated;
        # no prior same-gain/table calibration cache is resurrected.
        windows.append(dict(state='planned',white_group=index,anchor_group=anchor_index,anchor_member_ids=anchor['member_ids'],white_member_ids=group['member_ids'],white_source_real_last_id=real_last,start_event=info['event_index'],reset_event=info['reset_event'],bootstrap=bootstrap,source_files=sorted(source_files),groups=selected_groups))
    signature=[dict(state=w['state'],white_member_ids=w['white_member_ids'],white_source_real_last_id=w.get('white_source_real_last_id'),anchor_member_ids=w.get('anchor_member_ids',[]),source_files=w.get('source_files',[]),groups=[(g['routine'],g['member_ids']) for g in w.get('groups',[])]) for w in windows]
    return dict(events=events,windows=windows,signature=signature,other_date_FWC12_groups=other_dates)

class NumericalBuffer:
    """Actual numeric callback error timing around the immutable source buffer model."""
    def __init__(self,callback):self.buffer=TestAnalyzeBuffer();self.callback=callback;self.outcomes=[]
    def apply(self,event):
        if event['kind']=='reset_image_buffer':self.buffer.images=[];return
        if event['kind']!='test_analyze':return
        before=list(self.buffer.images);old=self.buffer.old_pid;n=len(self.buffer.groups);self.buffer.accept(event['packet_id'],event['pid'])
        if len(self.buffer.groups)==n:return
        group=self.buffer.groups[-1];outcome=self.callback(group);self.outcomes.append(outcome)
        if outcome.get('source_ier') not in (0,None):
            # TEST_ANALYZE returns BEFORE OLD_PID/NUM_IMAGES reset on a callback
            # error. The driver may subsequently reset; EOF may exit beforehand.
            self.buffer.images=before+[(event['packet_id'],event['pid'])];self.buffer.old_pid=old

def independent_counts(payload,n):
    """Integer MSB extraction, independent of NumPy's unpackbits decoder."""
    packed=int.from_bytes(payload,'big');size=len(payload)*8;counts=[];gains=[]
    for j in range(n):
        position=136+14*j;gains.append(((packed>>(size-position-2))&3)+1);counts.append(((packed>>(size-position-14))&4095)+1)
    return np.array(counts,'i4'),np.array(gains,'i4')

def _json_fit(fit):
    return {k:(None if isinstance(v,float) and not np.isfinite(v) else v) for k,v in fit.items()}

def process_native(paths,definitions,day,gps_utc_offset,output,*,bin_provenance,supported_table_ids=VALIDATED_TABLE_IDS):
    """Produce only the requested day's source-delayed FWC12 measurement cohort."""
    target=dt.date.fromisoformat(day);offset=validate_offset(gps_utc_offset);output=Path(output)
    supported_table_ids=tuple(supported_table_ids)
    if not supported_table_ids or any(type(t) is not int or t not in VALIDATED_TABLE_IDS for t in supported_table_ids):raise ValueError('Supported tables must be an explicit subset of validated11001/11002/11003 layouts')
    table_policy=dict(supported_table_ids=list(supported_table_ids),validated_envelope='authoritative159read_bins_width1_uniform_matching_engineering_gain',other_layouts='unsupported_until_independently_validated')
    if target.isoformat()!=day:raise ValueError('Use YYYY-MM-DD')
    if target<=HISTORY_VALID_THROUGH and target.year>=1999 and historical_offset(target)!=offset:raise ValueError('Declared target GPS–UTC offset disagrees with known historical value')
    if output.exists():raise FileExistsError(output)
    code_hashes={name:sha(ROOT/name) for name in CODE_NAMES}
    if code_hashes!=IMPORTED_CODE_SHA256:raise ValueError('Native white code changed since import; use a fresh process')
    paths,rows,files,duplicates=load_metadata(paths);plan=metadata_plan(rows,day,offset);counterfactuals=[metadata_plan(rows,day,offset,s) for s in (49,490)];stable=all(p['signature']==plan['signature'] for p in counterfactuals);by_id={r['packet_id']:r for r in rows}
    cohort=dict(schema=SCHEMA,source_behavior_version=SOURCE_BEHAVIOR_VERSION,bootstrap_policy=BOOTSTRAP_POLICY,bootstrap_proofs=[w.get('bootstrap') for w in plan['windows']],day=day,selection='all_source_delayed_FWC12_groups_on_requested_UTC_day',native_only=True,frozen_before_numerical_fitting=True,code_sha256=code_hashes,files=files,bin_provenance=bin_provenance,supported_table_policy=table_policy,duplicate_packets=duplicates,windows=plan['signature'],startup_seed_sensitivity=dict(seeds=[0,49,490],selected_dependency_IDs_identical=stable),other_date_FWC12_groups=plan['other_date_FWC12_groups'])
    output.parent.mkdir(parents=True,exist_ok=True);temporary=Path(tempfile.mkdtemp(prefix='.native-white-',dir=output.parent));save(temporary/'cohort.json',cohort);cohort_hash=sha(temporary/'cohort.json');cache={};decode_checks={};results=[];measurements=[]
    def decoded(index):
        if index in cache:return cache[index]
        row=by_id[index];code=row['binning_table_id']
        if code not in definitions:raise ValueError(f'Missing authoritative calibration table{code}')
        definition=definitions[code]
        if len(definition.widths)!=159 or set(definition.widths)!={1}:raise ValueError('Native EPET validation envelope requires authoritative159 single-pixel read bins')
        record=read_record(row,paths);packet=decode_record(record,definition);counts,gains=independent_counts(record.data,len(definition.widths))
        if not np.array_equal(packet['engineering_gain'],definition.gain_indices):raise ValueError('Packet engineering gains disagree with authoritative table')
        if not np.array_equal(counts,packet['engineering_counts']) or not np.array_equal(gains,packet['engineering_gain']) or not np.array_equal(packet['image_counts'],counts[::-1]):raise ValueError('Independent native decoding differs')
        packet.update(packet_id=index,source_file=row['source_file']);cache[index]=packet;decode_checks[index]=dict(packet_id=index,payload_sha256=hashlib.sha256(record.data).hexdigest(),table_id=code,gain_indices=sorted(set(map(int,gains))),read_bins=len(counts),integer_decoder_exact=True,source_image_reversal_exact=True,padding_bits=packet['padding_bits'],checksum_verified=False);return packet
    try:
        for window in plan['windows']:
            if window['state']!='planned' or not stable:results.append(dict(state=window['state'] if stable else 'startup_dependent_cohort',measurements_ready=False));continue
            required_ids=sorted({by_id[i]['binning_table_id'] for g in window['groups'] for i in g['member_ids']})
            unsupported_ids=sorted(set(required_ids)-set(supported_table_ids));missing_ids=sorted(set(required_ids)-set(definitions))
            if unsupported_ids or missing_ids:
                results.append(dict(state='unsupported_required_calibration_tables' if unsupported_ids else 'missing_authoritative_calibration_tables',measurements_ready=False,required_table_ids=required_ids,unsupported_table_ids=unsupported_ids,missing_table_ids=missing_ids,white_member_ids=window['white_member_ids']));continue
            state={};updates={};unsupported=[];candidate=[]
            def callback(group):
                nonlocal state
                routine=group['routine'];members=[decoded(i) for i in group['member_ids']];identity={(p['binning_table_id'],tuple(map(int,p['engineering_gain']))) for p in members};out=dict(routine=routine,member_ids=group['member_ids'],source_ier=None,state='unresolved',numeric_status_scope='numerical_phase_only')
                if not members or len(identity)!=1:out['state']='empty_or_mixed_callback_layout';unsupported.append(out);return out
                if group.get('source_real_last_id')!=members[-1]['packet_id']:out['state']='source_real_last_slot_mismatch';unsupported.append(out);return out
                table,gains=next(iter(identity));gain_index=gains[0]
                if len(set(gains))!=1:out['state']='unsupported_nonuniform_gain';unsupported.append(out);return out
                stamp=dict(routine=routine,member_ids=group['member_ids'],table_id=table,gain_index=gain_index)
                images=[m['image_counts'] for m in members];times=[m['integration_time_raw'] for m in members]
                if routine=='EPET_BIAS_II_FIT':
                    adapter=apply_bias_II(state,images,times,gain=source_gain(gain_index));state=adapter['state'];numeric=adapter['result'];out.update(source_ier=numeric['source_ier'],state=numeric['state'],scalar_committed=numeric['bias_scalar_committed'],unknown_diagnostics=numeric['unknown_diagnostics'])
                    for field in ('bias','dark'):
                        if numeric['core'][field+'_update'] is not None:updates[field]=stamp
                elif routine in ('EPET_BIAS_FIT','EPET_DARK_FIT','EPET_BACK_FIT'):
                    kind={'EPET_BIAS_FIT':'bias','EPET_DARK_FIT':'dark','EPET_BACK_FIT':'background'}[routine];required={'bias':(), 'dark':('bias_scalar',), 'background':('bias','dark')}[kind]
                    if any(k not in state for k in required):out['state']='missing_measured_preprocessing';unsupported.append(out);return out
                    if kind=='background' and any(updates[k]['table_id']!=table or updates[k]['gain_index']!=gain_index for k in ('bias','dark')):out['state']='latest_global_preprocessing_incompatible';unsupported.append(out);return out
                    kwargs={} if kind=='bias' else (dict(bias_scalar=state['bias_scalar']) if kind=='dark' else dict(bias=state['bias'],dark=state['dark']))
                    state[kind]=mean_correction(images,times,kind,**kwargs);updates[kind]=stamp
                    if kind=='bias':state['bias_scalar']=F(sum(map(float,np.asarray(images,'f4').ravel()))/F(np.asarray(images).size))
                    out.update(source_ier=0,state=kind+'_updated')
                elif routine=='EPET_WHITE_FIT':
                    if any(k not in state for k in ('bias','dark','background')) or any(updates[k]['table_id']!=table or updates[k]['gain_index']!=gain_index for k in ('bias','dark','background')):out['state']='latest_global_white_preprocessing_missing_or_incompatible';unsupported.append(out);return out
                    fit=fit_measurement(members,bias=state['bias'],dark=state['dark'],background=state['background'],gps_utc_offset=offset,complete=True);out.update(source_ier=fit.get('fit',{}).get('source_ier',8),state=fit['state'],fit=_json_fit(fit.get('fit',{})))
                    if group['member_ids']==window['white_member_ids'] and fit['measurements_ready']:
                        row=dict(fit['measurements'][0]);raw_position=row['position'];row['position']=source_position(raw_position);candidate.append(dict(measurement=row,full_float32_peak=raw_position,source_serialization='F8.3_write_then_REAL4_read',fit=out['fit'],latest_global_preprocessing=copy.deepcopy(updates)))
                else:out['state']='unsupported_numeric_callback';unsupported.append(out)
                return out
            numerical=NumericalBuffer(callback);done=False
            for event in plan['events'][window['start_event']:]:
                numerical.apply(event)
                if numerical.outcomes and numerical.outcomes[-1].get('routine')=='EPET_WHITE_FIT' and numerical.outcomes[-1].get('member_ids')==window['white_member_ids']:done=True;break
            ready=bool(candidate) and done and not unsupported
            results.append(dict(state='native_measured' if ready else 'unresolved_native_callback',measurements_ready=ready,bootstrap=window['bootstrap'],anchor_member_ids=window['anchor_member_ids'],white_member_ids=window['white_member_ids'],callbacks=numerical.outcomes,unsupported_callbacks=unsupported,measured_candidate=candidate[0] if candidate else None))
            if ready:measurements.extend(item['measurement'] for item in candidate)
        ready=bool(results) and all(r['measurements_ready'] for r in results)
        if any(sha(path)!=record['sha256'] for path,record in zip(paths,files)):raise ValueError('Native L0 changed during calibration processing')
        if sha(temporary/'cohort.json')!=cohort_hash:raise ValueError('Frozen native cohort changed')
        if any(sha(ROOT/name)!=digest for name,digest in code_hashes.items()):raise ValueError('Native white code changed during generation')
        report=dict(schema=SCHEMA,source_behavior_version=SOURCE_BEHAVIOR_VERSION,bootstrap_policy=BOOTSTRAP_POLICY,complete=True,day=day,measurements_ready=ready,native_measurements_ready=ready,independent_native_complete=True,reference_inputs_used=False,trend_history_read=False,compiled_native_comparison_performed=False,cohort_sha256=cohort_hash,source_policy=ALL_ON_POLICY,supported_table_policy=table_policy,position_policy='source_active_EPET_F8.3_text_roundtrip',gps_utc_offset_seconds=offset,results=results,decoded_packets=len(cache),decoded_checks=list(decode_checks.values()),manually_inspected_spectra=0,CRC_certified=False,legacy_diagnostic_IO_performed=False,other_date_FWC12_groups=plan['other_date_FWC12_groups'],files=files,bin_provenance=bin_provenance,code_sha256=code_hashes,code_snapshots_verified_unchanged=True,source_file_model='measured_updates_inside_one_physical_file_with_explicit_control_initialization')
        save(temporary/'native_result.json',report)
        if ready:
            save(temporary/'measurements.json',measurements)
            with (temporary/'measurements.csv').open('w',newline='') as stream:
                writer=csv.DictWriter(stream,fieldnames=RECORD_FIELDS);writer.writeheader();writer.writerows(measurements)
        completion=dict(schema=SCHEMA,complete=True,native_measurements_ready=ready,measurements=len(measurements) if ready else 0,files_sha256={p.name:sha(p) for p in temporary.iterdir() if p.is_file()})
        save(temporary/'completion.json',completion)
        if output.exists():raise FileExistsError(output)
        os.rename(temporary,output)
    finally:
        if temporary.exists():shutil.rmtree(temporary)
    return report

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--tl0',type=Path,nargs='+',required=True);p.add_argument('--bin-index',type=Path,required=True);p.add_argument('--day',required=True);p.add_argument('--gps-utc-offset',type=int,required=True);p.add_argument('--supported-table-ids',type=int,nargs='+',choices=VALIDATED_TABLE_IDS,default=VALIDATED_TABLE_IDS,help='Explicit supported-layout policy; other required IDs remain unsupported');p.add_argument('--output',type=Path,required=True);a=p.parse_args();sys.addaudithook(deny_references)
    definitions,provenance=load_definitions(a.bin_index,a.supported_table_ids);result=process_native(a.tl0,definitions,a.day,a.gps_utc_offset,a.output,bin_provenance=provenance,supported_table_ids=a.supported_table_ids)
    print(json.dumps(dict(output=str(a.output),day=result['day'],native_measurements_ready=result['native_measurements_ready'],decoded_packets=result['decoded_packets'],results=[dict(state=r['state'],callbacks=[(c['routine'],c['source_ier'],c['state']) for c in r.get('callbacks',[])],measurement=(r.get('measured_candidate') or {}).get('measurement')) for r in result['results']]),indent=2))

if __name__=='__main__':main()
