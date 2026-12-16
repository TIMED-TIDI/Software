"""Generated-ancillary LOS export: enrich nominal sources, then own rows by UTC."""
import datetime as dt,json,os,tempfile
from contextlib import contextmanager
from pathlib import Path
import numpy as np
from nominal.inputs import merge_science,merge_housekeeping,merge_pos,sha
from delivery import export as legacy
from delivery.background_context import BackgroundContext,POLICY as BACKGROUND_POLICY
from delivery.selection import source_rows,POLICY as ROW_POLICY
from delivery.inventory import packet_key_hash
from retrieval.pipeline import Ancillary
from los_format import native,geometry
from los_format.writer import SCHEMA,write_compatible
from geometry.astronomy import enrich_astronomy
from geometry.background import enrich_background
from geometry.magnetic import geographic_to_magnetic
from .storage import save


def _subset(fields,indices): return {name:np.asarray(value)[indices] for name,value in fields.items()}


def tangent_latitude(raw,extras):
    """Recover the omitted scalar with the unchanged native tangent calculation."""
    position=np.asarray(extras['sc_eci_pos']); view=np.asarray(extras['view_vector']); values=np.full(len(position),np.nan)
    good=np.isfinite(position).all(axis=1)&np.isfinite(view).all(axis=1)&np.isfinite(raw['tp_alt'])
    altitude=[]; indices=np.flatnonzero(good)
    for i in indices:
        lat,alt,_=geometry.geo.tangent_terms(position[i],view[i]); values[i]=lat; altitude.append(alt)
    np.testing.assert_array_equal(altitude,np.asarray(raw['tp_alt'])[indices],err_msg='Reconstructed tangent geometry differs from saved retrieval')
    return values


def select_sources(sources,target):
    """One complete four-telescope exposure per clock; payload conflicts refuse."""
    code=int(dt.date.fromisoformat(target).strftime('%Y%j')); selected=[]; seen={}; duplicates=0; omitted=0
    sources=sorted(sources,key=lambda s:(s['owner']!=target,s['owner']))
    for source in sources:
        raw,final=source['raw'],source['final']
        for name in ('packet_index','time','ms_time','tel_id','packet_uid','ut_date'):
            np.testing.assert_array_equal(raw[name],final[name],err_msg='Raw/final identity: '+name)
        keep,report=source_rows(raw['packet_index'],raw['tel_id'],raw['table_id'],raw['shut_position'])
        if np.any(~keep&np.asarray(final['independent_final_good'],bool)): raise ValueError('Background omission would remove an accepted native wind')
        utc=np.asarray(raw['ut_date'])==code; omitted+=int(np.sum(~keep&utc)); indices=[]
        groups=np.argsort(raw['packet_index'],kind='stable').reshape(-1,4)
        for rows in groups:
            if not np.all(utc[rows]==utc[rows[0]]) or not np.all(keep[rows]==keep[rows[0]]): raise ValueError('Exposure ownership differs across telescope rows')
            if not utc[rows[0]]: continue
            key=(int(raw['time'][rows[0]]),int(raw['ms_time'][rows[0]])); identities=set(map(str,np.asarray(raw['packet_uid'])[rows]))
            if len(identities)!=1: raise ValueError('Exposure has conflicting native packet identities')
            identity=identities.pop(); parts=identity.split(':')
            if len(parts)!=4 or parts[:3]!=['0',str(key[0]),str(key[1]//10)] or len(parts[3])!=64: raise ValueError('Packet identity lacks matching native payload hash')
            value=(identity,bool(keep[rows[0]]))
            if key in seen:
                if seen[key]!=value: raise ValueError('Conflicting same-clock native payload or source selection')
                duplicates+=1; continue
            seen[key]=value
            if keep[rows[0]]: indices.extend(rows)
        if indices: selected.append(dict(source,raw=_subset(raw,indices),final=_subset(final,indices)))
    return selected,dict(target=target,utc_date=code,duplicate_packets_removed=duplicates,source_background_rows_seen=omitted,unique_target_packets=len(seen),exported_packets=sum(v[1] for v in seen.values()),omitted_background_packets=sum(not v[1] for v in seen.values()),ownership='target nominal source first, then lexical nominal date; byte-identical packets only')


@contextmanager
def _background(days):
    import tidi_calibration
    original=tidi_calibration.fit_background_model; context=BackgroundContext(dict(days=days,context='neighbors'),collect=False)
    tidi_calibration.fit_background_model=lambda path,calibration,**kw:context.build(original,path,calibration,**kw)
    try: yield context
    finally: tidi_calibration.fit_background_model=original


def enrich_source(source):
    """No fits: reconstruct diagnostics with the exact nominal ancillary context."""
    raw,final,days,target=source['raw'],source['final'],source['days'],source['owner']; offset=source['offset']
    owner=next(d for d in days if d['date']==target); science,owners,_,_=merge_science(days,[target]); hk,_=merge_housekeeping(days); pos,offsets=merge_pos(days)
    if offsets!=[offset]: raise ValueError('Export context clock offset differs from native first pass')
    for i,p in enumerate(raw['packet_index']):
        row=owners[int(p)]; identity=f'0:{row[0]}:{row[1]}:{row[4]}'
        if str(raw['packet_uid'][i])!=identity or int(raw['source_packet_index'][i])!=row[3] or str(raw['source_nominal_date'][i])!=days[row[2]]['date']: raise ValueError('Export context differs from frozen native packet mapping')
    ancillary=Ancillary(owner['cpf'],owner['bgd'],owner['shp'],owner['pos'],owner['xtk'])
    with legacy.native_context(science,hk,pos),_background(days) as background:
        extras,sources=native.enrich(raw,owner['tl0']); geo,provenance,geo_report=geometry.enrich_geometry(raw,owner['pos'],owner['cpf'],science=science); extras.update(geo); sources.update(provenance)
        if 'tp_lat' not in raw:
            extras['tp_lat']=tangent_latitude(raw,extras); sources['tp_lat']='Unchanged native tangent_terms from reconstructed POS/view; altitude cross-check exact; captured first pass omitted latitude scalar'
        encoded=legacy.encoded_geometry(raw,extras,offset); additions,provenance,astronomy=enrich_astronomy(encoded); sources.update(provenance)
        daily,date_report=legacy.date_geometry(encoded,raw,days); additions.update(daily)
        mlat,mlon,_=geographic_to_magnetic(np.where(encoded['tp_lat']==-99,np.nan,encoded['tp_lat']),additions['tp_lon'],np.where(encoded['tp_alt']==-99,np.nan,encoded['tp_alt'])); additions.update(tp_mlat=mlat,tp_mlon=mlon)
        lon=np.where(np.isfinite(additions['sc_lon']),additions['sc_lon'],-99).astype('f4'); mlat,mlon,_=geographic_to_magnetic(additions['sc_lat'],lon,additions['sc_alt']); additions.update(sc_mlat=mlat,sc_mlon=mlon)
        spectra,provenance=native.enrich_spectra(raw,owner['tl0'],ancillary); extras.update(spectra); sources.update(provenance); extras.update(additions)
        dark,provenance,dark_report=enrich_background(raw,owner['tl0'],ancillary,science_day=int(dt.date.fromisoformat(target).strftime('%Y%j'))); extras.update(dark); sources.update(provenance)
        context=background.provenance()
    return dict(final=final,extras=extras,sources=sources,owner=target,offset=offset,coverage=dict(geometry=geo_report,astronomy=astronomy,by_utc_date=date_report,background=dark_report,background_context=context))


def join_parts(parts):
    """Join row/spectrum dimensions and reconcile table slots without science edits."""
    if not parts: raise ValueError('No nonempty UTC source parts')
    if len({p['offset'] for p in parts})!=1: raise ValueError('Mixed GPS-UTC offsets unsupported by the preserved LOS writer')
    schema=json.loads(SCHEMA.read_text()); table_names=('initial_pixel','final_pixel','gain_values','field_size'); tables={}; table_order=[]; extras=[]; finals=[]; base=0
    keys=set(parts[0]['final'])
    for part in parts:
        if set(part['final'])!=keys: raise ValueError('Nominal final field sets differ')
        final={k:np.asarray(v).copy() for k,v in part['final'].items()}; extra={k:np.asarray(v).copy() for k,v in part['extras'].items()}; ids=extra['bin_table_id']; remap={}
        for slot,identity in enumerate(ids):
            identity=int(identity)
            if identity<0: continue
            layout={name:extra[name][slot].copy() for name in table_names}
            if identity in tables:
                for name in table_names: np.testing.assert_array_equal(tables[identity][name],layout[name],err_msg=f'Conflicting bin table {identity}: {name}')
            else: tables[identity]=layout; table_order.append(identity)
            remap[slot+1]=table_order.index(identity)+1
        if len(table_order)>schema['dimensions']['nb']: raise ValueError('LOS ten-table capacity exceeded')
        extra['binning_id']=np.asarray([remap[int(v)] for v in extra['binning_id']],dtype='i4')
        packets=native.packet_order(final); slots={int(p):base+i for i,p in enumerate(packets)}; final['packet_index']=np.asarray([slots[int(p)] for p in final['packet_index']],dtype='i8'); base+=len(packets)
        finals.append(final); extras.append(extra)
    final={name:np.concatenate([f[name] for f in finals]) for name in keys}; order=np.lexsort((final['tel_id'],final['ms_time'],final['time'])); final={name:a[order] for name,a in final.items()}; packet_order=native.packet_order(final)
    slots={int(p):i for i,p in enumerate(packet_order)}; final['packet_index']=np.asarray([slots[int(p)] for p in final['packet_index']],dtype='i8')
    joined={}; names=set(extras[0])
    if any(set(e)!=names for e in extras): raise ValueError('Nominal enrichment field sets differ')
    for name in names:
        dimensions=schema['variables'][name]['dimensions']
        if 'nlos' in dimensions: joined[name]=np.take(np.concatenate([e[name] for e in extras],axis=dimensions.index('nlos')),order,axis=dimensions.index('nlos'))
        elif 'nrecs_size' in dimensions: joined[name]=np.take(np.concatenate([e[name] for e in extras],axis=dimensions.index('nrecs_size')),packet_order,axis=dimensions.index('nrecs_size'))
        elif name=='bin_table_id': joined[name]=np.asarray(table_order+[-99]*(10-len(table_order)),dtype='i4')
        elif name in table_names:
            a=np.full_like(extras[0][name],-1 if name=='field_size' else -99)
            for i,identity in enumerate(table_order): a[i]=tables[identity][name]
            joined[name]=a
        else: raise ValueError('Unhandled LOS dimension: '+name)
    return final,joined


def export_sources(sources,target,output):
    """Publish one verified UTC LOS atomically; callers certify native completeness."""
    output=Path(output).resolve()
    if output.exists(): raise FileExistsError(output)
    selected,selection=select_sources(sources,target); output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.utc-export-',dir=output.parent) as temporary:
        stage=Path(temporary)/'result'; stage.mkdir(); parts=[enrich_source(s) for s in selected]
        report=dict(complete=True,target=target,selection=selection,source_row_policy=ROW_POLICY,background_context_policy=BACKGROUND_POLICY,official_observations_used=False,native_completeness_certified_by_exporter=False,completeness_gate='Caller must verify source completion receipts and independent UTC packet inventory')
        if parts:
            final,extras=join_parts(parts); tag=dt.date.fromisoformat(target).strftime('%Y%j'); name=f'TIDI_PY_{tag}_P0500_S0704_D011_R01.LOS'; path=stage/name
            provenance={name:'Native generated-ancillary enrichment in owning nominal context; see source coverage sidecar' for name in extras}
            availability=write_compatible(path,final,extras=extras,provenance=provenance,metadata=dict(input_file='Multiple nominal sources; see source_coverage.json',background_file='Generated neighbor context',python_background_context_policy=BACKGROUND_POLICY),stage='final',gps_utc_offset=parts[0]['offset'])
            # The preserved writer ignores non-schema metadata; policy is added explicitly.
            from scipy.io import netcdf_file
            with netcdf_file(path,'a',mmap=False) as ds: ds.python_background_context_policy=BACKGROUND_POLICY; ds.python_row_selection_policy=ROW_POLICY; ds.python_utc_ownership='UTC date; target nominal priority then lexical; exact native payload identities'
            verification=legacy.verify_file(path,final,extras,parts[0]['offset'])
            keys={int(t)*1000+int(ms) for t,ms in zip(final['time'],final['ms_time'])}
            report.update(filename=name,sha256=sha(path),rows=len(final['time']),packets=len(keys),accepted_winds=int(np.count_nonzero(final['independent_final_good'])),packet_keys_sha256=packet_key_hash(keys),verification=verification)
            save(stage/'availability.json',availability)
        else: report.update(filename=None,rows=0,packets=0,accepted_winds=0,empty_utc_day=True)
        save(stage/'source_coverage.json',dict(sources=[dict(owner=p['owner'],coverage=p['coverage'],field_provenance=p['sources']) for p in parts]))
        save(stage/'completion.json',report); save(stage/'ready.json',dict(completion_sha256=sha(stage/'completion.json'),files_sha256={p.name:sha(p) for p in sorted(stage.iterdir()) if p.is_file()}))
        if output.exists(): raise FileExistsError(output)
        os.rename(stage,output)
    return report
