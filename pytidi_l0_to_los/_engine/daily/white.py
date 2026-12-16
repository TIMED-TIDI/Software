"""Preserve committed calibration windows before a documented post-day HK halt."""
import datetime as dt,hashlib,json
from pathlib import Path
from calibration import native_white as frozen
from calibration.white_stream import initial_state,transition,TestAnalyzeBuffer
from calibration.generate_xtk import sha

SCHEMA='tidi-incremental-white-halt-adapter-1'
_FROZEN_PLAN=frozen.metadata_plan

def _clock(row,offset):return dt.datetime(1980,1,6)+dt.timedelta(seconds=row['gps_seconds']-offset,milliseconds=10*row['centisecond'])
def _group(group):return (group['routine'],tuple(group['member_ids']),group.get('marker_id'),group.get('source_real_last_id'))

def plan_before_halt(rows,day,offset,seed=0,*,original=_FROZEN_PLAN):
    """No EOF is injected when analyze.F leaves directly on a housekeeping error.

    This narrow adapter certifies completed requested-day windows only. A halt
    during that UTC day, or a window needing synthetic EOF, remains unsupported.
    """
    if all(row['hk_ready'] for row in rows):return original(rows,day,offset,seed),dict(seed=seed,state='original_no_housekeeping_halt')
    controls=initial_state(seed,'explicit source control initializer; measured correction updates required');buffer=TestAnalyzeBuffer();events=[];halt=None
    for index,row in enumerate(rows):
        controls,batch=transition(controls,row,hk_ready=row['hk_ready'])
        for event in batch:event['source_file']=row['source_file']
        if any(e['kind']=='halt_missing_housekeeping' for e in batch):halt=(index,row,batch);break
        events.extend(batch);buffer.apply(batch)
    if halt is None:return original(rows,day,offset,seed),dict(seed=seed,state='original_no_source_housekeeping_halt')
    index,row,batch=halt;target=dt.date.fromisoformat(day);unreached=rows[index:]
    if any(_clock(r,offset).date()<=target for r in unreached):raise ValueError('Housekeeping halt intersects requested/past UTC day; native white coverage unresolved')
    if batch!=[dict(kind='halt_missing_housekeeping',packet_id=row['packet_id'],source_file=row['source_file'])]:raise ValueError('Unexpected source housekeeping halt transition')
    # Reuse the frozen planner's reset/anchor selection, but never its invented
    # valid-prefix EOF events. Every selected callback must exist in real trace.
    plan=original(rows[:index],day,offset,seed)
    if plan['events'][:len(events)]!=events:raise ValueError('Frozen prefix planner disagrees with actual source event trace')
    eof_events=plan['events'][len(events):]
    actual={_group(group) for group in buffer.groups};verified=[]
    for window in plan['windows']:
        if window['state']!='planned':raise ValueError('Unresolved native white window before housekeeping halt')
        if any(_group(group) not in actual for group in window['groups']):raise ValueError('Selected white window requires synthetic EOF callback after housekeeping halt')
        if window['start_event']>=len(events):raise ValueError('Selected white window starts beyond source halt')
        verified.append(dict(white_member_ids=window['white_member_ids'],anchor_first_id=window['anchor_member_ids'][0],anchor_packets=len(window['anchor_member_ids']),actual_committed_routines=[g['routine'] for g in window['groups']],source_real_last_id=window['white_source_real_last_id']))
    trace_hash=hashlib.sha256((json.dumps(events,sort_keys=True,separators=(',',':'))+'\n').encode()).hexdigest()
    plan['events']=events+batch
    proof=dict(seed=seed,state='preserved_committed_windows_before_post_day_housekeeping_halt',requested_day=day,target_UTC_day_precedes_halt=True,source_halt=dict(packet_id=row['packet_id'],source_file=row['source_file'],gps_seconds=row['gps_seconds'],centisecond=row['centisecond'],utc=_clock(row,offset).isoformat(timespec='milliseconds'),scan_table_id=row['scan_table_id'],exposure_count=row['exposure_count'],binning_table_id=row['binning_table_id']),source_rows_total=len(rows),source_rows_before_halt=index,source_rows_unreached=len(unreached),all_unreached_rows_after_requested_UTC_day=True,pending_real_packet_not_tested=controls['pending_id'],pending_PID=controls['status_pid'],source_EOF_finish_performed=False,synthetic_EOF_events_removed=len(eof_events),real_prefix_events_sha256=trace_hash,verified_windows=verified,numerical_success_certified_by_metadata=False,source_semantics='analyze.F housekeeping read error GOTO350 before TEST_ANALYZE/EOF finish',future_tail_calibration_coverage='halted_missing_housekeeping_not_processed')
    return plan,proof

def process_native(paths,definitions,day,offset,output,*,bin_provenance):
    """Scoped planner hook; native products are published solely by frozen code.

    The returned adapter_receipt belongs outside that product directory, in the
    caller's atomic stage. Nothing here edits a completed native publication.
    """
    if frozen.metadata_plan is not _FROZEN_PLAN:raise RuntimeError('Another native metadata-planner adapter is active')
    code_path=Path(__file__);digest=sha(code_path);proofs=[]
    def adapted(rows,requested,utc_offset,seed=0):
        plan,proof=plan_before_halt(rows,requested,utc_offset,seed);proofs.append(proof);return plan
    frozen.metadata_plan=adapted
    try:report=frozen.process_native(paths,definitions,day,offset,output,bin_provenance=bin_provenance)
    finally:frozen.metadata_plan=_FROZEN_PLAN
    if sha(code_path)!=digest:raise ValueError('White halt adapter changed during generation')
    receipt=dict(schema=SCHEMA,complete=True,adapter_sha256=digest,frozen_native_products_modified=False,neighbor_housekeeping_assumed=False,proofs=proofs,post_day_halt_recovery_used=any(p['state']=='preserved_committed_windows_before_post_day_housekeeping_halt' for p in proofs))
    return dict(report,adapter_receipt=receipt)
