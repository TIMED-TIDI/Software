"""Explicit-bin calibration decoding and preserved EPET white-light fit kernels.

The native command inventories readiness. It never invents a short bin layout or
emits trend measurements while automatic EPET grouping/bootstrap is unresolved.
"""
import argparse,datetime as dt,hashlib,json,os,shutil,sys,tempfile
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from tidi_tl0_reader import iter_records,TL0FormatError,_decode_science_state
from .generate_xtk import sha,save,deny_official
from .time_offsets import validate_offset

F=np.float32
ALL_ON_POLICY='source_STARTUP1_all_updates_and_removals_on'
CENTERS={(3,1):106,(4,1):108,(5,1):108,(7,1):107,(8,1):108,(6,2):108,(6,3):82,(6,4):108,(6,5):107,(6,6):107,(6,7):107,(6,8):108,(1,1):108,(2,1):75}

@dataclass(frozen=True)
class BinDefinition:
    table_id: int
    widths: tuple
    gain_indices: tuple
    filename: str
    sha256: str

def read_bin_index(path,required_table_ids=None):
    """Read the source bins/index and width,gain,read/discard text format.

    Files are explicit authoritative inputs, never estimated from packet length.
    File traversal outside the supplied index directory is refused.
    """
    path=Path(path).resolve(); result={}; requested=None if required_table_ids is None else set(map(int,required_table_ids)); seen=set()
    for number,line in enumerate(path.read_text().splitlines(),1):
        line=line.strip()
        if not line or line.startswith('#'): continue
        values=line.split()
        if len(values)!=2: raise ValueError(f'Invalid bin index row{number}')
        table_id=int(values[0]); filename=(path.parent/values[1]).resolve()
        if table_id in seen or not filename.is_relative_to(path.parent): raise ValueError('Duplicate or unsafe bin index entry')
        seen.add(table_id)
        if requested is not None and table_id not in requested: continue
        widths=[]; gains=[]
        for row,line in enumerate(filename.read_text().splitlines(),1):
            line=line.strip()
            if not line or line[0] in '.;': continue
            values=line.split()
            if len(values)!=3: raise ValueError(f'Invalid bin definition row{row}')
            width,gain=int(values[0]),int(values[1]); action=values[2].lower()
            if width<1 or gain<0 or gain>4 or action not in ('read','discard'): raise ValueError('Unsupported bin command')
            if action=='read': widths.append(width); gains.append(gain)
        if not 1<=len(widths)<=255: raise ValueError('Unsupported number of read bins')
        result[table_id]=BinDefinition(table_id,tuple(widths),tuple(gains),filename.name,sha(filename))
    if requested is not None and requested-result.keys(): raise KeyError(f'Missing required bin definitions: {sorted(requested-result.keys())}')
    if not result and requested!=set(): raise ValueError('Empty bin index')
    return result

def metadata(record):
    if record.record_type!=0 or len(record.data)<17: raise TL0FormatError('Expected complete packet0 metadata')
    data=record.data; row=_decode_science_state(int.from_bytes(data[:3],'big'))
    row.update(gps_seconds=int.from_bytes(record.time_code[:4],'big'),centisecond=record.time_code[4],scan_table_id=int.from_bytes(data[3:5],'big'),exposure_count=int.from_bytes(data[5:7],'big'),binning_table_id=int.from_bytes(data[13:15],'big'),integration_time_raw=int.from_bytes(data[15:17],'big'),file_offset=record.offset,record_length=record.length)
    row['original_pid']=row['scan_table_id']//10; row['control_pid']=170 if row['original_pid'] in (40,50,4090,4100,4110,4120,4130) else (160 if row['original_pid']==100 else row['original_pid']); row['pid']=source_pid(row); return row

def source_pid(packet):
    """analyze.F original scan PID remapping; crossed dynamic lamps are skipped."""
    original=int(packet['scan_table_id'])//10
    if original==100: return 160
    if original in (40,50,170,4090,4100,4110,4120,4130):
        if (packet['fw1_position'],packet['fw2_position'])==(7,7): return None
        lamp=packet['lamp_status']
        if lamp in (1,2): return 150
        if lamp==3: return 140
        if lamp==0: return 130
        return 170  # IC2-only/unknown is not relabeled white light by source.
    return original

def decode_record(record,definition,*,epet_image=True):
    """Decode raw gain/count pairs using a supplied read-bin count; reverse as EPET.

    The count and gain engineering conversions are both raw+1 in the supplied
    ScienceData0Packet.txt. Checksum is retained, not certified (external CRC).
    """
    row=metadata(record); n=len(definition.widths)
    if not 1<=n<=255 or len(definition.gain_indices)!=n or any(x<1 for x in definition.widths): raise ValueError('Invalid supplied bin definition')
    if epet_image and n>160: raise ValueError('Unsupported EPET image layout: active source NX_MAX=160')
    if row['binning_table_id']!=definition.table_id: raise ValueError('Binning identity mismatch')
    used=136+14*n; expected=(used+7)//8+1
    if len(record.data)!=expected: raise TL0FormatError('Packet length disagrees with authoritative read-bin count')
    bits=np.unpackbits(np.frombuffer(record.data,dtype='u1')); pairs=bits[136:used].reshape(n,14)
    gains=pairs[:,:2].dot(np.array([2,1],dtype='i4')); counts=pairs[:,2:].dot(1<<np.arange(11,-1,-1))
    row.update(raw_counts=counts.astype('u2'),raw_gain=gains.astype('u1'),engineering_counts=(counts+1).astype('i4'),engineering_gain=(gains+1).astype('i1'),definition_gain_indices=np.array(definition.gain_indices,dtype='i4'),definition_gain_index_convention='as_supplied_no_inferred_conversion',bin_definition=dict(file=definition.filename,sha256=definition.sha256,table_id=definition.table_id,read_bins=n),padding_bits=bits[used:8*(expected-1)].tolist(),checksum=record.data[-1],checksum_verified=False,epet_image_ready=epet_image)
    if epet_image: row.update(image_counts=row['engineering_counts'][::-1].copy(),image_gain=row['engineering_gain'][::-1].copy())
    return row

def five_pt_fit(values):
    """FIVE_PT_FIT.F REAL*4 arithmetic, including its inherited error conventions."""
    y=np.asarray(values,'f4')
    if y.shape!=(5,) or not np.all(np.isfinite(y)): raise ValueError('Expected five finite points')
    a0=F(F(F(F(-3)*F(y[0]+y[4]))+F(F(12)*F(y[1]+y[3])))+F(F(17)*y[2]))/F(35)
    a1=F(F(.1)*F(F(F(F(2)*F(y[4]-y[0]))+y[3])-y[1]))
    denominator=F(F(F(F(2)*F(y[4]+y[0]))-F(y[3]+y[1]))-F(F(2)*y[2])); a2=F(denominator/F(14)); xmax=F(-999.9)
    if abs(a2)>F(1e-20): xmax=F(F(F(-.7)*F(F(F(F(2)*F(y[4]-y[0]))+y[3])-y[1]))/denominator)
    model=np.array([F(a0+F(F(i)*F(a1+F(F(i)*a2)))) for i in range(-2,3)],'f4'); total=0.
    for actual,predicted in zip(y,model): total+=float(F(F(actual-predicted)*F(actual-predicted)))
    sigma=F(np.sqrt(F(F(total)/F(2)))); denominator=F(F(F(F(F(2)*F(y[0]+y[4]))-y[1])-y[3])-F(F(2)*y[2])); sigma_peak=F(-999.9)
    if abs(denominator)>F(1e-20):
        term=F(F(F(2)*F(y[4]-y[0]))+F(y[3]-y[1])); ratio=F(term/denominator)
        derivatives=[F(F(F(1.4)*F(F(1)+ratio))/denominator),F(F(F(.7)*F(F(1)-ratio))/denominator),F(F(F(-1.4)*term)/F(denominator*denominator)),F(F(F(-.7)*F(F(1)+ratio))/denominator),F(F(F(-1.4)*F(F(1)-ratio))/denominator)]
        variance=F(derivatives[0]*derivatives[0])
        for value in derivatives[1:]: variance=F(variance+F(value*value))
        sigma_peak=F(F(np.sqrt(variance))*sigma)
    return dict(a0=a0,a1=a1,a2=a2,xmax=xmax,model=model,sigma=sigma,sigma_peak=sigma_peak,ier=0)

def mean_signal(images,integration_raw,*,bias,dark,background):
    """EPET_WHITE_FIT first exposure time and ordered REAL*4 accumulation.

    Explicit correction vectors are required: absent bootstrap state never means0.
    The first integration time applies to all group members, as in the source.
    """
    images=np.asarray(images,'f4'); times=np.asarray(integration_raw)
    if images.ndim!=2 or not len(images) or not 1<=images.shape[1]<=160 or times.shape!=(len(images),) or not np.all(np.isfinite(images)): raise ValueError('Invalid or unsupported EPET white exposure group')
    corrections=[np.asarray(x,'f4') for x in (bias,dark,background)]
    if any(x.shape!=(images.shape[1],) or not np.all(np.isfinite(x)) for x in corrections): raise ValueError('Missing or invalid preprocessing state')
    exposure_ms=F(F(F(times[0])*F(.01))*F(1000)); seconds=F(F(.001)*exposure_ms) if exposure_ms>0 else F(1)
    result=np.zeros(images.shape[1],'f4')
    for image in images:
        value=F(F(F(image-corrections[0])-F(corrections[1]*seconds))-F(corrections[2]*seconds)); result=F(result+F(value/seconds))
    return F(result/F(len(images)))

def mean_correction(images,integration_raw,kind,*,bias=None,dark=None,bias_scalar=None):
    """Source EPET bias/dark/background update kernels for explicit complete groups."""
    images=np.asarray(images,'f4'); times=np.asarray(integration_raw)
    if images.ndim!=2 or not len(images) or not 1<=images.shape[1]<=160 or times.shape!=(len(images),) or not np.all(np.isfinite(images)): raise ValueError('Invalid or unsupported EPET correction exposure group')
    if kind not in ('bias','dark','background'): raise ValueError('Unknown EPET correction kind')
    zero=np.zeros(images.shape[1],'f4'); bias=zero if kind=='bias' else np.asarray(bias,'f4'); dark=zero if kind!='background' else np.asarray(dark,'f4')
    if kind=='dark':
        if bias_scalar is None or not np.isfinite(bias_scalar): raise ValueError('Source dark uses explicit scalar BIAS(1)')
        bias=np.full(images.shape[1],bias_scalar,'f4')
    if bias.shape!=zero.shape or dark.shape!=zero.shape or not np.all(np.isfinite(bias)) or not np.all(np.isfinite(dark)): raise ValueError('Missing EPET preprocessing state')
    exposure_ms=F(F(F(times[0])*F(.01))*F(1000)); seconds=F(F(.001)*exposure_ms) if exposure_ms>0 else F(1); result=zero.copy()
    for image in images:
        value=image if kind=='bias' else F(F(image-bias)-F(dark*seconds)); value=value if kind=='bias' else F(value/seconds); result=F(result+value)
    return F(result/F(len(images)))

def peak_position(signal,wheels):
    signal=np.asarray(signal,'f4'); center=CENTERS.get(tuple(wheels))
    if signal.ndim!=1 or not np.all(np.isfinite(signal)): raise ValueError('Invalid white-light mean signal')
    if len(signal)>160: return dict(state='unsupported_epet_layout',position=None)
    if center is None: return dict(state='unsupported_wheels',position=None)
    if center-5<1 or center+5>len(signal): return dict(state='unsupported_peak_window',position=None)
    # Preserve source search order and strict comparisons, including tie behavior.
    selected=center; maximum=signal[center-1]
    for change in (-1,1,2,-2,3,-3):
        if signal[center+change-1]>maximum: selected=center+change; maximum=signal[selected-1]
    fit=five_pt_fit(signal[selected-3:selected+2]); offset=fit['xmax']; position=F(F(selected)+offset) if abs(offset)<F(3) else F(-99.9)
    total=F(0)
    for value in signal: total=F(total+value)
    if total<=0: return dict(state='nonpositive_signal',position=None,source_ier=8)
    return dict(state='fitted' if position!=F(-99.9) else 'source_missing_peak',position=float(position),center=center,selected_center=selected,offset=float(offset),sigma=float(fit['sigma']),sigma_peak=float(fit['sigma_peak']),source_ier=fit['ier'])

def fit_measurement(group,*,bias,dark,background,gps_utc_offset,complete):
    """Fit an explicitly identified complete EPET white group; caller owns grouping.

    This API accepts source-reviewed grouping/state, not arbitrary native packets.
    Automatic native grouping/bootstrap has not yet been validated; see inventory.
    """
    if not complete: return dict(measurements_ready=False,state='incomplete_group',measurements=[])
    if not group: raise ValueError('Empty white-light group')
    identity={(r['fw1_position'],r['fw2_position'],r['binning_table_id']) for r in group}
    if len(identity)!=1 or any(r['pid']!=140 for r in group): raise ValueError('Mixed or nonwhite group')
    clocks=[r['gps_seconds']*100+r['centisecond'] for r in group]
    if any(b<=a for a,b in zip(clocks,clocks[1:])): raise ValueError('Duplicate or unordered group packets')
    signal=mean_signal([r['image_counts'] for r in group],[r['integration_time_raw'] for r in group],bias=bias,dark=dark,background=background); last=group[-1]; fit=peak_position(signal,(last['fw1_position'],last['fw2_position']))
    if fit['position'] is None: return dict(measurements_ready=False,state=fit['state'],fit=fit,measurements=[])
    offset=validate_offset(gps_utc_offset); utc=dt.datetime(1980,1,6)+dt.timedelta(seconds=int(last['gps_seconds'])-offset)
    row=dict(gps_seconds=int(last['gps_seconds']),utc_date=utc.year*1000+utc.timetuple().tm_yday,utc_seconds=utc.hour*3600+utc.minute*60+utc.second,fw1_position=int(last['fw1_position']),fw2_position=int(last['fw2_position']),position=fit['position'],p_status=0)
    return dict(measurements_ready=True,native_measurements_ready=False,diagnostic_only=True,operational_publication_allowed=False,state=fit['state'],fit=fit,measurements=[row],source_missing_position_preserved=fit['state']=='source_missing_peak',source_clock='last_group_exposure_integer_GPS_second',preprocessing_policy=ALL_ON_POLICY,automatic_native_grouping_verified=False)

def group_exposures(packets,*,start_complete=False,end_complete=False):
    """Conservative EPET110/120/130/140/170 series boundary state machine.

    Implements documented analyze.F transitions for supported EPET runs. Other
    modes are explicit unsupported events, not silently treated as EPET. The
    caller must establish that its initial/final series boundaries are complete.
    Source special490/190/160/42 grouping and the delayed TEST_ANALYZE stream's
    native initialization still require independent validation before publication.
    """
    events=[]; current=[]; first=True; previous=None; previous_clock=None
    def flush(reason,complete):
        nonlocal current,first
        if current:
            identity={(p['pid'],p['binning_table_id'],p['fw1_position'],p['fw2_position']) for p in current}
            events.append(dict(kind='group' if len(identity)==1 else 'unsupported_mixed_group',packets=current,complete=bool(complete and (start_complete or not first)),boundary=reason))
            first=False; current=[]
    for packet in packets:
        clock=(int(packet['gps_seconds']),int(packet['centisecond']))
        if previous_clock is not None and clock<=previous_clock: raise ValueError('Group input must be unique and ordered across files')
        previous_clock=clock; control=packet['control_pid']; pid=packet['pid']
        if control==49:
            flush('explicit_finish49',True); previous=packet; continue
        if control not in (110,120,130,140,170):
            flush('unsupported_mode_transition',False); events.append(dict(kind='unsupported_mode',packets=[packet],complete=False,boundary=f'control_pid{control}')); previous=None; continue
        boundary=None
        if previous is not None:
            last=previous['control_pid']
            if control==110 and (last in (27,160) or packet['binning_table_id']!=previous['binning_table_id']): boundary='bias_restart'
            elif control!=110 and control!=last: boundary='control_pid_change'
            elif control==170 and packet['lamp_status']!=previous['lamp_status']: boundary='lamp_change'
        if boundary: flush(boundary,True)
        if pid is None:
            events.append(dict(kind='crossed_wheels_skipped',packets=[packet],complete=False,boundary='source_dynamic_crossed_wheels')); previous=packet; continue
        current.append(packet); previous=packet
    flush('end_of_supplied_stream',end_complete)
    return events

def process_groups(events,*,gps_utc_offset,initial_state=None,policy=ALL_ON_POLICY):
    """Apply source bias/dark/background/white kernels to explicit supported groups.

    Seed vectors/scalar must be independently provided. No absent state is
    initialized to zero. Layout changes require a matching explicit seed or a
    complete observed sequence; unsupported cases remain in the returned report.
    Native publication stays gated on source/native grouping verification.
    """
    if policy!=ALL_ON_POLICY: raise ValueError('Only the explicit supplied STARTUP1 all-on preprocessing policy is ported')
    state={} if initial_state is None else dict(initial_state); outcomes=[]; measurements=[]; unresolved=False
    for event in events:
        packets=event['packets']; last=packets[-1]; table=last['binning_table_id']; identity=(table,len(last.get('image_counts',[])))
        if event['kind']!='group' or not event['complete']:
            state['lineage_unverified']=True; unresolved=True; outcomes.append(dict(state=event['kind'] if event['kind']!='group' else 'incomplete_group',measurements_ready=False,packets=len(packets),preprocessing_state_tainted=True)); continue
        if state.get('identity')!=identity: state=dict(identity=identity)
        images=[p['image_counts'] for p in packets]; times=[p['integration_time_raw'] for p in packets]; pid=last['pid']; outcome=dict(pid=pid,table_id=table,packets=len(packets),measurements_ready=False,native_measurements_ready=False,diagnostic_only=True,operational_publication_allowed=False)
        if pid==110:
            state['bias']=mean_correction(images,times,'bias'); total=0.
            for image in np.asarray(images,'f4'):
                for value in image: total+=float(value)
            state['bias_scalar']=F(total/F(np.asarray(images).size)); outcome['state']='bias_updated'
        elif pid==120:
            if 'bias_scalar' not in state: outcome['state']='missing_scalar_bias'
            else: state['dark']=mean_correction(images,times,'dark',bias_scalar=state['bias_scalar']); outcome['state']='dark_updated'
        elif pid==130:
            if any(k not in state for k in ('bias','dark')): outcome['state']='missing_bias_or_dark'
            else: state['background']=mean_correction(images,times,'background',bias=state['bias'],dark=state['dark']); outcome['state']='background_updated'
        elif pid==140:
            if state.get('lineage_unverified'): outcome['state']='unverified_preprocessing_lineage'
            elif any(k not in state for k in ('bias','dark','background')): outcome['state']='missing_white_preprocessing'
            else:
                fit=fit_measurement(packets,bias=state['bias'],dark=state['dark'],background=state['background'],gps_utc_offset=gps_utc_offset,complete=True)
                outcome.update(state=fit['state'],measurements_ready=fit['measurements_ready']); measurements.extend(fit['measurements'])
        else: outcome['state']='unsupported_resolved_pid'
        outcomes.append(outcome)
    return dict(measurements_ready=bool(measurements) and not unresolved and all(o['state'] not in ('missing_scalar_bias','missing_bias_or_dark','missing_white_preprocessing','unsupported_resolved_pid','unverified_preprocessing_lineage') for o in outcomes),native_measurements_ready=False,diagnostic_only=True,operational_publication_allowed=False,measurements=measurements,outcomes=outcomes,state=state,preprocessing_policy=policy,automatic_native_grouping_verified=False)

def inventory_files(paths,bin_index=None):
    """Read native packet metadata only; no unvalidated short spectrum is decoded."""
    seen={}; groups={}; duplicates=0; files=[]
    for path in map(Path,paths):
        deny_official('open',(str(path),))
        before=sha(path); files.append(dict(file=path.name,sha256=before))
        for record in iter_records(path):
            if record.record_type!=0: continue
            row=metadata(record)
            if row['record_length']==475: continue
            identity=(row['gps_seconds'],row['centisecond']); digest=hashlib.sha256(record.data).hexdigest()
            if identity in seen:
                if digest!=seen[identity]: raise ValueError('Conflicting same-time short calibration packets')
                duplicates+=1; continue
            seen[identity]=digest; key=(row['binning_table_id'],row['pid'],row['lamp_status'],row['fw1_position'],row['fw2_position']); groups[key]=groups.get(key,0)+1
        if sha(path)!=before: raise ValueError('L0 changed during inventory')
    tables=sorted({k[0] for k in groups}); definitions={} if bin_index is None else read_bin_index(bin_index,tables); missing=sorted(set(tables)-definitions.keys()); reasons=[]
    if missing: reasons.append('missing_authoritative_bin_definitions')
    reasons.append('automatic_EPET_grouping_and_bootstrap_not_yet_validated')
    return dict(schema='tidi-white-calibration-readiness-1',files=files,short_packets=len(seen),duplicate_packets=duplicates,bin_tables=tables,missing_bin_tables=missing,bin_index=None if bin_index is None else dict(file=Path(bin_index).name,sha256=sha(bin_index)),bin_definitions=[dict(table_id=k,file=v.filename,sha256=v.sha256,read_bins=len(v.widths)) for k,v in definitions.items()],groups=[dict(table_id=k[0],pid=k[1],lamp=k[2],fw1=k[3],fw2=k[4],packets=n) for k,n in sorted(groups.items(),key=lambda item:tuple(-1 if x is None else x for x in item[0]))],measurements_ready=False,blocking_reasons=reasons,measurements_emitted=0,short_spectra_decoded=0,official_observations_used=False)

def main():
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--tl0',type=Path,nargs='+',required=True); parser.add_argument('--bin-index',type=Path); parser.add_argument('--output',type=Path,required=True); args=parser.parse_args(); sys.addaudithook(deny_official)
    if args.output.exists(): raise FileExistsError(args.output)
    report=inventory_files(args.tl0,args.bin_index); args.output.parent.mkdir(parents=True,exist_ok=True); temporary=Path(tempfile.mkdtemp(prefix='.white-calibration-',dir=args.output.parent))
    try:
        save(temporary/'readiness.json',report); save(temporary/'completion.json',dict(complete=True,inventory_complete=True,measurements_ready=False,files_sha256={'readiness.json':sha(temporary/'readiness.json')},code_sha256=sha(Path(__file__))))
        if args.output.exists(): raise FileExistsError(args.output)
        os.rename(temporary,args.output)
    finally:
        if temporary.exists(): shutil.rmtree(temporary)
    print(json.dumps(dict(output=str(args.output),short_packets=report['short_packets'],measurements_ready=False,blocking_reasons=report['blocking_reasons']),indent=2))

if __name__=='__main__': main()
