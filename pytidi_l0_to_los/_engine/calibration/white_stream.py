"""Source-delayed EPET metadata transitions and two-time bias/dark bootstrap.

This module models control flow without decoding unknown short spectra. Native
physical bin definitions and numerical callback success remain separate checks.
"""
import argparse,copy,hashlib,json,os,shutil,sys,tempfile
from collections import Counter
from pathlib import Path
import numpy as np
from tidi_tl0_reader import iter_records
from .white_calibration import metadata
from .generate_xtk import deny_official,sha,save

F=np.float32
STATE_NAMES=('lastBid','binTableID','lastPid','pid','firstData','status_pid','lastLamp','lastLamp2','lastLamp3','lastFW1','lastFW2','lastExposureCount','lastGain190','currentDataOutOfRange','lastDataOutOfRange','insert49','filterWheelsCrossed','numimages','pending_id')
DEFAULTS=(0,0,0,0,1,None,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,-1)
ACCUMULATE={16,17,27,28,29,38,39,41,42,43,44,46,110,120,130,140,150,160,190,490,*range(61,101),510,520,530,540}
ROUTINES={16:'BIAS_SERIES',17:'GAIN_FE_55',27:'SCAN_FIT',28:'PHOTON_TRANSFER',38:'PHOTON_TRANSFER',29:'CTE_FIND',39:'CTE_FIND',41:'EPET_DARK_FIT',42:'EPET_PHOTON_TRANSFER',43:'EPET_BIAS_II_FIT',44:'EPET_BACK_FIT',46:'EPET_BIAS_FIT',110:'EPET_BIAS_FIT',120:'EPET_DARK_FIT',130:'EPET_BACK_FIT',140:'EPET_WHITE_FIT',150:'EPET_SPECTRAL_FIT',160:'EPET_PHOTON_TRANSFER',190:'EPET_BIAS_II_FIT',490:'EPET_BIAS_FIT'}
ROUTINE_PIDS={'EPET_BIAS_FIT':{46,110,490},'EPET_DARK_FIT':{41,120},'EPET_BACK_FIT':{44,130},'EPET_WHITE_FIT':{140},'EPET_BIAS_II_FIT':{43,190}}

def remap_pid(scan):
    original=int(scan)//10
    return 160 if original==100 else 170 if original in (40,50,4090,4100,4110,4120,4130) else original

def resolve_lamp(pid,lamp):
    if pid!=170: return pid
    return {0:130,1:150,2:150,3:140}.get(lamp,170)

def initial_state(status_pid=None,provenance=None):
    """DATA-initialized source controls; STATUS.PID requires explicit provenance."""
    state=dict(zip(STATE_NAMES,DEFAULTS)); state['status_pid']=status_pid
    if status_pid is not None and (not isinstance(status_pid,int) or not provenance): raise ValueError('Initial STATUS.PID requires an integer and provenance')
    state['initializer_provenance']=provenance or 'STATUS.PID not explicitly initialized by supplied source'
    return state

def begin_file(state):
    """analyze.F per-file reset only; retain DATA variables and held STATUS state.

    Numerical correction arrays and TEST_ANALYZE OLD_PID/buffer are separate
    persistent state. This function never silently initializes or clears them.
    """
    result=copy.deepcopy(state);result['firstData']=1;result['insert49']=0;return result

def transition(state,packet=None,*,eof=False,read_error=False,hk_ready=True):
    """Literal analyze.F delayed callback/move ordering, with explicit seed state.

    Returns a new control state and ordered events; it does not run spectral
    callbacks. Out-of-range jump902 is preserved, including its bypass of the
    apparently intended range-exit finish block. EOF overwrites held STATUS.PID
    with49 before callback, rather than first processing the held real exposure.
    """
    s=copy.deepcopy(state); events=[]
    def test(reason): events.append(dict(kind='test_analyze',packet_id=s['pending_id'],pid=s['status_pid'],reason=reason))
    if eof or read_error:
        if read_error or s['currentDataOutOfRange']!=0: return s,[dict(kind='end_without_finish',reason='read_error' if read_error else 'last_packet_out_of_range')]
        s['status_pid']=49
        if s['firstData']!=1: test('normal_EOF_finish')
        if s['insert49']==1: s['insert49']=0; s['status_pid']=49; test('pending_insert49_at_EOF')
        return s,events+[dict(kind='end_after_finish',pending_real_exposure_not_tested=True)]
    if packet is None: raise ValueError('A packet or EOF/error is required')
    pid2=remap_pid(packet['scan_table_id']); s['currentDataOutOfRange']=int(pid2<0 or pid2>600)
    if s['currentDataOutOfRange']:
        # Source jumps directly to902, then3399→299: binTableID/pid stay stale.
        events.append(dict(kind='skip_out_of_range',packet_id=packet['packet_id']))
    else:
        if not hk_ready: return s,[dict(kind='halt_missing_housekeeping',packet_id=packet['packet_id'])]
        s['binTableID']=int(packet['binning_table_id']); s['pid']=pid2
        if s['lastDataOutOfRange']==1: s['firstData']=1
        pid=s['pid']; last=s['lastPid']; trigger=None
        if pid==110 and last==27: trigger='bias_after27'
        elif pid==110 and last==160: trigger='bias_after160'
        elif pid==110 and s['binTableID']!=s['lastBid'] and s['lastBid']!=0: trigger='bias_table_change'
        elif s['status_pid'] is None: raise ValueError('Undefined initial STATUS.PID can affect the source490 branch; supply an explicit seed/provenance')
        elif s['status_pid']==490:
            s['numimages']+=1
            if s['numimages']>=10: s['numimages']=0; trigger='ten_pending490_images'
        elif pid!=110 and pid!=last and last!=0: trigger='control_pid_change'
        elif pid==170:
            lamp=int(packet['lamp_status'])
            if lamp!=s['lastLamp'] and s['lastLamp']!=-1: trigger='dynamic_lamp_change'
            s['lastLamp']=lamp
            if (packet['fw1_position'],packet['fw2_position'])==(7,7): s['filterWheelsCrossed']=1
        elif pid==190:
            gain=int(packet['gain_index']); exposure=int(packet['exposure_count'])
            if gain!=s['lastGain190'] and s['lastGain190']!=-1: trigger='inferred_bias_gain_change'; s['lastGain190']=-1
            else: s['lastGain190']=gain
            if exposure==0 and s['lastExposureCount']==159: trigger='inferred_bias_exposure_wrap'
            s['lastExposureCount']=exposure
        elif pid==160:
            for incoming,name in ((int(packet['lamp_status']),'lastLamp2'),(int(packet['fw2_position']),'lastFW1'),(int(packet['fw1_position']),'lastFW2')):
                # Supplied source names FW1_current=scienceDataArray9 (physicalFW2).
                if incoming!=s[name] and s[name]!=-1: trigger='photon_transfer_lamp_or_wheel_change'; s[name]=-1
                else: s[name]=incoming
            exposure=int(packet['exposure_count'])
            if exposure==0 and s['lastExposureCount']==37: trigger='photon_transfer_exposure_wrap'
            s['lastExposureCount']=exposure
        elif pid==42:
            lamp=int(packet['lamp_status'])
            if lamp!=s['lastLamp3'] and s['lastLamp3']!=-1: trigger='cal_photon_transfer_lamp_change'; s['lastLamp3']=-1
            else: s['lastLamp3']=lamp
        if trigger: s['insert49']=1; events.append(dict(kind='finish_trigger',reason=trigger,packet_id=packet['packet_id']))
        if s['firstData']!=1: test('held_previous_packet')
        if s['insert49']==1:
            s['insert49']=0; s['status_pid']=49; test('insert49')
        if s['status_pid']==49:
            events.append(dict(kind='reset_image_buffer'))
            if last==190: s['lastGain190']=-1
            if last==160: s['lastLamp2']=s['lastFW1']=s['lastFW2']=-1
            if last==170 or pid in (40,50): s['lastLamp']=s['lastExposureCount']=-1
            if last==42: s['lastLamp3']=-1
        if not s['filterWheelsCrossed']:
            s['status_pid']=resolve_lamp(pid2,int(packet['lamp_status'])); s['pending_id']=int(packet['packet_id']); events.append(dict(kind='move_current_packet',packet_id=s['pending_id'],pid=s['status_pid']))
        else: events.append(dict(kind='skip_crossed_wheels',packet_id=packet['packet_id']))
    s['lastDataOutOfRange']=s['currentDataOutOfRange']; s['firstData']=1 if s['filterWheelsCrossed'] else 0; s['filterWheelsCrossed']=0; s['lastBid']=s['binTableID']; s['lastPid']=s['pid']
    return s,events

class TestAnalyzeBuffer:
    """Metadata dispatch through TEST_ANALYZE with successful-callback assumption.

    No missing numerical callback success is certified. Ordered member identities,
    explicit marker slots, OLD_PID and exceptional490 buffer semantics are kept.
    """
    def __init__(self): self.images=[]; self.old_pid=-1; self.groups=[]; self.unsupported=[]
    def accept(self,packet_id,pid):
        if len(self.images)>=4100: self.unsupported.append(dict(reason='source_transfer_image_overflow',pid=pid)); return
        self.images.append((packet_id,pid))
        if pid in (26,36,20,30,21,31):
            routine={26:'BIAS_FIT',36:'BIAS_FIT',20:'DARK_FIT',30:'DARK_FIT',21:'BACK_FIT',31:'BACK_FIT'}[pid]
            self.groups.append(dict(routine=routine,old_pid=self.old_pid,member_ids=[packet_id],member_pids=[pid],marker_id=None,success_unverified=True)); self.images.pop(); return
        if pid==15 or pid==49 and self.old_pid==15:
            self.groups.append(dict(routine='QE_CALC',old_pid=self.old_pid,member_ids=[i for i,p in self.images],member_pids=[p for i,p in self.images],marker_id=packet_id if pid==49 else None,success_unverified=True)); self.old_pid=pid
            if pid==49: self.images=[]
            return
        if pid in ACCUMULATE: self.old_pid=pid; return
        if pid==49:
            routine=ROUTINES.get(self.old_pid,'CAL_SENS' if 61<=self.old_pid<=100 or self.old_pid in (510,520,530,540) else None)
            if routine:
                selected=ROUTINE_PIDS.get(routine,{self.old_pid}); members=[(i,p) for i,p in self.images if p in selected]
                self.groups.append(dict(routine=routine,old_pid=self.old_pid,member_ids=[i for i,p in members],member_pids=[p for i,p in members],marker_id=packet_id,source_real_last_id=self.images[-2][0] if len(self.images)>1 else None,success_unverified=True))
            else: self.unsupported.append(dict(reason='finish_without_supported_old_pid',old_pid=self.old_pid))
            if self.old_pid==490: self.images.pop(); return
            self.old_pid=49; self.images=[]; return
        if len(self.images)>1: self.images.pop()
        self.unsupported.append(dict(reason='unhandled_PID_source_retains_first_slot_only',pid=pid))
    def apply(self,events):
        for event in events:
            if event['kind']=='test_analyze': self.accept(event['packet_id'],event['pid'])
            elif event['kind']=='reset_image_buffer': self.images=[]

def replay(packets,*,initial_status_pid,initializer_provenance,eof=True):
    state=initial_state(initial_status_pid,initializer_provenance); buffer=TestAnalyzeBuffer(); trace=hashlib.sha256(); counts=Counter(); pending=None; halted=False
    for packet in packets:
        if pending is not None and packet['gps_seconds']*100+packet['centisecond']<=pending: raise ValueError('Metadata stream must be unique and ordered')
        pending=packet['gps_seconds']*100+packet['centisecond']; state,events=transition(state,packet,hk_ready=packet.get('hk_ready',True)); buffer.apply(events)
        for event in events: trace.update((json.dumps(event,sort_keys=True)+'\n').encode()); counts[event['kind']]+=1
        if any(e['kind']=='halt_missing_housekeeping' for e in events): halted=True;break
    if eof and not halted:
        state,events=transition(state,eof=True); buffer.apply(events)
        for event in events: trace.update((json.dumps(event,sort_keys=True)+'\n').encode()); counts[event['kind']]+=1
    return dict(state=state,event_counts=dict(counts),event_sha256=trace.hexdigest(),groups=buffer.groups,unsupported=buffer.unsupported,images_remaining=len(buffer.images),metadata_only=True,native_measurements_ready=False,numerical_callback_success_assumed=True)

def inferred_bias(images,integration_raw,*,update_bias=True,update_dark=True):
    """EPET_BIAS_II_FIT through per-bin updates and robust scalar candidates.

    Per-bin updates happen BEFORE source FIT_3/noise diagnostics, so vectors can
    be reported independently of that tail. Scalar BIAS(1) commits only after the
    later diagnostics succeed; this kernel exposes its candidate without claiming
    complete EPET_BIAS_II_FIT success. Preserve source first-two-time/.005 rules.
    """
    data=np.asarray(images,'f4'); raw=np.asarray(integration_raw)
    if data.ndim!=2 or not len(data) or not 1<=data.shape[1]<=160 or raw.shape!=(len(data),) or np.any(raw<0) or np.any(raw>65535) or np.any(raw!=np.floor(raw)) or not np.all(np.isfinite(data)) or np.any(data!=np.floor(data)): raise ValueError('Invalid source inferred-bias group')
    times=F(F(.001)*F(F(F(raw.astype('f4'))*F(.01))*F(1000))); selected=[]
    for time in times:
        if not selected and time>0: selected.append(time)
        if selected and time>0 and abs(F(time-selected[0]))>F(.005) and len(selected)==1: selected.append(time)
    if len(selected)!=2: return dict(state='source_error8_two_times_missing',ier=8,bias_update=None,dark_update=None,native_measurements_ready=False)
    t1,t2=selected; sums=[np.zeros(data.shape[1],'f4') for _ in range(2)]; counts=[0,0]
    for image,time in zip(data,times):
        for j,t in enumerate(selected):
            if abs(F(time-t))<F(.005): sums[j]=F(sums[j]+image); counts[j]+=1
    if min(counts)==0: return dict(state='source_error9_empty_time_group',ier=9,bias_update=None,dark_update=None,native_measurements_ready=False)
    first=F(sums[0]/F(counts[0])); second=F(sums[1]/F(counts[1])); mean1=sum(map(float,first))/len(first); mean2=sum(map(float,second))/len(second); var1=sum((float(v)-mean1)**2 for v in first); var2=sum((float(v)-mean2)**2 for v in second)
    if len(first)>1: var1=np.sqrt(var1/(len(first)-1)); var2=np.sqrt(var2/(len(first)-1))
    bias=F(F(F(t2*first)-F(t1*second))/F(t2-t1)); dark=F(F(first-second)/F(t1-t2)); keep=(np.abs(first.astype('f8')-mean1)<=4.*var1)&(np.abs(second.astype('f8')-mean2)<=4.*var2)
    scalar=F(sum(map(float,bias[keep]))/F(np.count_nonzero(keep))) if np.any(keep) else F(0)
    return dict(state='per_bin_updates_before_diagnostic_tail',ier=0,bias_update=bias if update_bias else None,dark_update=dark if update_dark else None,bias_scalar_candidate=scalar,bias_scalar_committed=False,diagnostic_tail_implemented=False,integration_seconds=[float(t1),float(t2)],integration_counts=counts,scalar_selection=keep,first_mean=first,second_mean=second,native_measurements_ready=False)

def native_metadata(path):
    """Only fixed metadata and the first two gain bits; no short counts decoded."""
    path=Path(path); deny_official('open',(str(path),)); hk=[]; rows=[]
    for record in iter_records(path):
        if record.record_type==4: hk.append(int.from_bytes(record.time_code[:4],'big')*100+record.time_code[4])
        elif record.record_type==0:
            row=metadata(record); row['packet_id']=len(rows); row['gain_index']=1+(record.data[17]>>6) if len(record.data)>17 else -1; rows.append(row)
    clocks=np.array(sorted(hk),'i8')
    for row in rows: row['hk_ready']=bool(len(clocks) and np.searchsorted(clocks,(row['gps_seconds']-1)*100)<len(clocks))
    return rows

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--tl0',type=Path,required=True);p.add_argument('--initial-status-pid',type=int,required=True);p.add_argument('--initializer-provenance',required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();sys.addaudithook(deny_official)
    if a.output.exists(): raise FileExistsError(a.output)
    digest=sha(a.tl0); packets=native_metadata(a.tl0); report=replay(packets,initial_status_pid=a.initial_status_pid,initializer_provenance=a.initializer_provenance)
    by_id={r['packet_id']:r for r in packets}; potential=[]
    for group in report['groups']:
        if group['routine']!='EPET_BIAS_II_FIT': continue
        members=[by_id[i] for i in group['member_ids']]; counts=Counter(r['integration_time_raw'] for r in members); potential.append(dict(packets=len(members),gain_indices=sorted({r['gain_index'] for r in members}),tables=sorted({r['binning_table_id'] for r in members}),integration_raw_counts=dict(counts)))
    report.update(input=dict(file=a.tl0.name,sha256=digest),packet_count=len(packets),inferred_bias_metadata_groups=potential,short_spectra_decoded=0,calibration_bin_layout_verified=False,operational_publication_allowed=False,code_sha256=sha(Path(__file__)))
    if sha(a.tl0)!=digest: raise ValueError('L0 changed during metadata processing')
    a.output.parent.mkdir(parents=True,exist_ok=True); temporary=Path(tempfile.mkdtemp(prefix='.white-stream-',dir=a.output.parent))
    try:
        save(temporary/'metadata_replay.json',report);save(temporary/'completion.json',dict(complete=True,native_measurements_ready=False,metadata_replay_sha256=sha(temporary/'metadata_replay.json'),code_sha256=report['code_sha256']))
        if a.output.exists(): raise FileExistsError(a.output)
        os.rename(temporary,a.output)
    finally:
        if temporary.exists(): shutil.rmtree(temporary)
    print(json.dumps(dict(output=str(a.output),packets=len(packets),event_counts=report['event_counts'],inferred_bias_groups=len(potential),native_measurements_ready=False),indent=2))

if __name__=='__main__': main()
