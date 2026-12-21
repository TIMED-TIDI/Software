"""Advance ready L1 days through one resumable path, including historical catch-up."""
import argparse,contextlib,datetime as dt,json,os,shutil,sys
from pathlib import Path
import numpy as np
# Select the preserved runtime before ancillary imports can cache older root
# modules with the same names. No scientific source files are changed.
from nominal import inputs as native_inputs
from calibration import plan_native,generate_xtk,generate_background,native_white
from . import white as white_adapter
from calibration.bin_definitions import load_definitions
from calibration.time_offsets import offset_from_pos,historical_offset
from calibration.trend import WhiteTrend
from calibration.xtk import select_profiles
from nominal.inputs import packet_rows,utc
from wind_reference.reference import POLICIES
from .storage import read,save,sha,fingerprint,stage,lock,code_identity,verify
from spectral_fit.state_v1 import DEFAULT_POLICY, POLICIES as RESTART_POLICIES
from . import science

SCHEMA='tidi-incremental-site-1'
class Waiting(Exception): pass
class Unsupported(Exception): pass

def iso(value):
    day=dt.date.fromisoformat(value)
    if day.isoformat()!=value: raise ValueError('Use YYYY-MM-DD dates')
    return day

def load_site(path):
    path=Path(path).resolve(); cfg=read(path)
    if not {'schema','native_site','bin_index','seed_history'}<=set(cfg) or set(cfg)-{'schema','native_site','bin_index','seed_history','iers_b','leap_seconds','wind_fit_config','restart_policy','native_white_manifest'} or cfg['schema']!=SCHEMA: raise ValueError('Expected declared incremental site roles')
    for role in ('native_site','bin_index','seed_history','iers_b','leap_seconds','wind_fit_config','native_white_manifest'):
        if role not in cfg: continue
        cfg[role]=(path.parent/cfg[role]).resolve()
        if not cfg[role].is_file(): raise FileNotFoundError(cfg[role])
    from calibration.wind_fit import load_config as load_wind_fit
    cfg.setdefault('restart_policy',DEFAULT_POLICY)
    if cfg['restart_policy'] not in RESTART_POLICIES: raise ValueError('Unknown site restart policy')
    cfg['_wind_fit']=load_wind_fit(cfg.get('wind_fit_config'))
    cfg['native']=plan_native.load_site(cfg['native_site']); cfg['xtk']=generate_xtk.load_config(cfg['native']['xtk_config']); cfg['_path']=path
    if cfg['xtk']['trend_file']!=cfg['seed_history']: raise ValueError('Native-site XTK bootstrap must name the declared seed history')
    return cfg

@contextlib.contextmanager
def astronomy_resources(cfg):
    from astropy.utils import iers
    import erfa
    old=iers.IERS_B_FILE; old_download=iers.conf.auto_download
    old_leaps=erfa.leap_seconds.get()
    if 'iers_b' in cfg: iers.IERS_B_FILE=str(cfg['iers_b'])
    iers.conf.auto_download=False
    try:
        if 'leap_seconds' in cfg:
            # The versioned resource updates ERFA's built-in table; no network.
            # A fresh process owns each CLI invocation, and old science code
            # already uses Astropy's GPS/UTC conversion.
            table=iers.LeapSeconds.open(str(cfg['leap_seconds'])); table.update_erfa_leap_seconds(initialize_erfa='empty')
        yield
    finally: iers.IERS_B_FILE=old; iers.conf.auto_download=old_download; erfa.leap_seconds.set(old_leaps)

def collect(cfg,target,available):
    site=cfg['native']; indices={role:plan_native.index_files(site[role+'_directory'],role) for role in ('tl0','pos')}; dates=[iso(target)+dt.timedelta(days=d) for d in range(-3,4)]; rows=[]; missing=[]
    for date in dates:
        day=date.isoformat(); row=dict(date=day,cpf=site['cpf'],shp=site['shp']); choice=site['input_overrides'].get(day,{})
        if date>iso(available): missing.append(dict(day=day,role='availability_cutoff')); continue
        for role in ('tl0','pos'):
            path,receipt=plan_native.select(indices[role].get(day,[]),choice.get(role),role,day)
            if path is None: missing.append(dict(day=day,role=role))
            else: row[role]=path
        if all(k in row for k in ('tl0','pos')):
            row['gps_utc_offset_seconds']=offset_from_pos(row['pos'],day); rows.append(row)
    if missing: raise Waiting(json.dumps(dict(missing_inputs=missing),sort_keys=True))
    return rows

def clocks(rows): return {r['date']:{k:sha(r[k]) for k in ('tl0','pos')} for r in rows}

def white_inputs(cfg,rows,state,code,available=None):
    if 'native_white_manifest' in cfg:
        manifest=read(cfg['native_white_manifest'])
        applicable=[day for day in sorted(manifest) if day<=available]
        if not applicable or applicable!=sorted((iso(applicable[0])+dt.timedelta(days=i)).isoformat() for i in range((iso(available)-iso(applicable[0])).days+1)):
            raise Waiting('Missing native white product before cutoff')
        publications=[]; examined=[]
        for day in applicable:
            entry=manifest[day]; product=Path(entry['product'])
            if sha(product/'completion.json')!=entry['receipt_sha256']:
                raise ValueError('Independent white receipt changed')
            receipt=read(product/'completion.json')
            if not receipt['complete'] or not receipt['native_measurements_ready']:
                raise Waiting('Unready native white measurements')
            for name,digest in receipt['files_sha256'].items():
                if sha(product/name)!=digest: raise ValueError('Independent white product changed')
            cohort=read(product/'cohort.json')
            if cohort['day']!=day or cohort['files']!=entry['inputs']:
                raise ValueError('White product source mismatch')
            publications.append(product); examined.append(dict(day=day,product=str(product),receipt_sha256=entry['receipt_sha256']))
        cfg['_examined_calibration_days']=applicable
        return publications,examined
    definitions, provenance = load_definitions(cfg['bin_index'], native_white.VALIDATED_TABLE_IDS)
    index = plan_native.index_files(cfg['native']['tl0_directory'], 'tl0')
    overrides = cfg['native']['input_overrides']
    catalog_key = fingerprint(dict(code=code, site=sha(cfg['_path']), native_site=sha(cfg['native_site']),
                                   seed=sha(cfg['seed_history']), definitions=provenance))
    catalog = Path(state) / 'white_catalog' / catalog_key
    target = rows[3]['date']
    first_raw = rows[0]['date']
    from .history import seed_last_day
    last_seed = seed_last_day(cfg['seed_history'])
    if first_raw <= last_seed < target:
        first_raw = (iso(last_seed) + dt.timedelta(days=1)).isoformat()
    # Incoming UTC observations can use the previous nominal day's white
    # calibration. Its smoothing window can reach one day beyond the core
    # window. Prefer the supplied history there when it covers that date.
    support_day = (iso(rows[0]['date']) - dt.timedelta(days=1)).isoformat()
    if last_seed < support_day:
        selection = overrides.get(support_day, {})
        tl0, _ = plan_native.select(index.get(support_day, []), selection.get('tl0'), 'tl0', support_day)
        pos_index = plan_native.index_files(cfg['native']['pos_directory'], 'pos')
        pos, _ = plan_native.select(pos_index.get(support_day, []), selection.get('pos'), 'pos', support_day)
        if tl0 is not None and pos is not None:
            rows = [dict(date=support_day, tl0=tl0, gps_utc_offset_seconds=offset_from_pos(pos, support_day)), *rows]
            cfg['_extra_white_inputs'] = {tl0: sha(tl0), pos: sha(pos)}
            first_raw = support_day
    existing = [path.stem for path in catalog.glob('*.json') if path.stem <= available]
    first_raw = min([first_raw, *existing])
    examined = []
    for row in rows:
        if row['date'] < first_raw:
            continue
        day = row['date']
        previous = (iso(day) - dt.timedelta(days=1)).isoformat()
        prior, _ = plan_native.select(index.get(previous, []), overrides.get(previous, {}).get('tl0'), 'tl0', previous)
        owner_hash = sha(row['tl0'])
        prior_hash = sha(prior) if prior is not None else None
        identity = dict(day=day, tl0_sha256=owner_hash, preceding_tl0_sha256=prior_hash,
                        gps_utc_offset=row['gps_utc_offset_seconds'], definitions=provenance, code=code)

        def produce(work):
            product = work / 'product'
            def fit(paths):
                return white_adapter.process_native(paths, definitions, day, row['gps_utc_offset_seconds'],
                                                    product, bin_provenance=provenance)
            result = fit([row['tl0']])
            states = [item['state'] for item in result['results']]
            if 'missing_measured_bias_bootstrap' in states and prior is not None:
                product.rename(work / 'single_file_attempt')
                result = fit([prior, row['tl0']])
                states = [item['state'] for item in result['results']]
            save(work / 'adapter_receipt.json', result['adapter_receipt'])
            if states and not result['native_measurements_ready']:
                raise Unsupported(json.dumps(dict(day=day, white_states=states, preceding_raw_available=prior is not None)))
            return dict(day=day, state='native_measurements_ready' if states else 'examined_no_FWC12_group',
                        measurements=result['native_measurements_ready'] and len(read(product/'measurements.json')) or 0)

        folder, report, reused = stage(state, 'white', identity, produce)
        save(catalog / f'{day}.json', dict(day=day, stage=folder.name))
        examined.append(dict(day=day, state=report['result']['state'], stage=folder.name, reused=reused))
    publications = []
    examined_days = []
    for path in sorted(catalog.glob('*.json')):
        if not first_raw <= path.stem <= available:
            continue
        entry = read(path)
        folder = Path(state) / 'cache/white' / entry['stage']
        report = verify(folder)
        if report['result']['day'] != path.stem or entry['day'] != path.stem:
            raise ValueError('Native calibration catalog identity differs')
        cohort = read(folder / 'product/cohort.json')
        for item in cohort['files']:
            candidates = cfg['native']['tl0_directory'].rglob(item['file'])
            if not any(sha(candidate) == item['sha256'] for candidate in candidates):
                raise ValueError(f"Previously examined white input changed or is missing: {item['file']}")
        publications.append(folder / 'product')
        examined_days.append(path.stem)
    # Keep only an uninterrupted native stretch. Older disjoint runs cannot fill a gap.
    while examined_days and (iso(examined_days[-1]) - iso(examined_days[0])).days + 1 != len(examined_days):
        examined_days.pop(0)
        publications.pop(0)
    cfg['_examined_calibration_days'] = examined_days
    cfg['_seed_before_day'] = examined_days[0] if examined_days else None
    return publications, examined


def references(cfg,target):
    result={}
    for filt in (3,4,5,6):
        for _,profile in select_profiles(cfg['xtk']['profile_directory'],target,filt):
            code=int(profile.measurement_date); year,doy=divmod(code,1000); date=dt.date(year,1,1)+dt.timedelta(days=doy-1); result[code]=cfg['xtk']['reference_offsets'][code] if code in cfg['xtk']['reference_offsets'] else historical_offset(date)
    return result

def lookup_history(history,target,offset,cfg):
    from .history import history_readiness
    return history_readiness(history['snapshot_directory'],target,offset,reference_offsets=references(cfg,target),max_age_s=cfg['xtk']['max_age_s'])

def history_gate(history,target,offset,cfg,rows):
    report=lookup_history(history,target,offset,cfg)
    if not report['ready_for_source_lookup']: raise Waiting(json.dumps(dict(history_coverage=report),sort_keys=True))
    if not report['all_nominal_windows_cutoff_closed']: raise Waiting('White calibration smoothing still needs later measurements/input inventory')
    trend=WhiteTrend.read(history['trend_file']); selected=report['lookups'][0]['lookup']['row']; center=int(trend.time[selected]); center_day=utc(center,0,offset).date(); supplied={r['date'] for r in rows}|set(cfg.get('_examined_calibration_days',[])); required=set(); F=np.float32; radius=F(F(2.5)/F(365.25)); source_date=trend.date[selected]
    # Examine whole UTC-day overlaps in the actual source REAL4 fractional-date
    # coordinate. GPS±60h alone misses hour-scale rounding at window edges.
    for delta in range(-4,5):
        date=center_day+dt.timedelta(days=delta); gregorian=(dt.date(date.year+1,1,1)-dt.date(date.year,1,1)).days; legacy=366 if date.year in (2004,2008,2012) else 365; doy=date.timetuple().tm_yday
        for days in {gregorian,legacy}:
            first=F(F(date.year)+F(F(doy)/F(days))); last=F(F(date.year)+F(F(doy)+F(F(86399)/F(86400)))/F(days))
            if abs(F(first-source_date))<=radius or abs(F(last-source_date))<=radius or first<=source_date<=last: required.add(date.isoformat())
    missing=required-supplied; bootstrap=[]
    if missing:
        # The explicit seed is the startup calibration input. Its already-derived
        # historical records need not be re-extracted from unavailable older L0.
        # Only historical days spanned by that causal seed qualify. This is an
        # explicit upstream calibration input, not evidence that raw days exist.
        from scipy.io import netcdf_file
        with netcdf_file(cfg['seed_history'],mmap=False) as data:
            times=np.array(data.variables['time'][:]); dates=np.array(data.variables['ut_date'][:])[times<=history['cutoff_gps_seconds']]
        seed_before = cfg.get('_seed_before_day')
        if seed_before:
            dates = dates[dates < int(iso(seed_before).strftime('%Y%j'))]
        for day in sorted(missing):
            code=int(iso(day).strftime('%Y%j'))
            if len(dates) and int(dates.min())<=code<=int(dates.max()): bootstrap.append(day)
        if missing-set(bootstrap): raise Waiting(json.dumps(dict(missing_calibration_window_days=sorted(missing-set(bootstrap)),target=target),sort_keys=True))
    report['raw_input_inventory_verified']=not bool(bootstrap); report['native_segment_inventory_verified']=True; report['examined_target_window_days']=sorted(required&supplied); report['bootstrap_seed_window_days']=bootstrap; report['reference_window_provenance']='explicit supplied historical seed plus verified native replacements'
    return report

def history_dependencies(report):
    lookups=report['lookups']
    if isinstance(lookups,dict): return {k:v['dependencies_sha256'] for k,v in lookups.items()}
    return [r['dependencies_sha256'] for r in lookups]

def native_plan(cfg,rows,history,work):
    xtk=dict(schema='tidi-xtk-generator-1',profile_directory=str(cfg['xtk']['profile_directory']),trend_file=history['trend_file'],date_policy=cfg['xtk']['date_policy'],coverage_policy=cfg['xtk']['coverage_policy'],reference_offsets={str(k):v for k,v in cfg['xtk']['reference_offsets'].items()}); save(work/'xtk.json',xtk)
    native=dict(schema='tidi-native-generated-day-1',restart_policy=cfg['restart_policy'],cpf=str(cfg['native']['cpf']),shp=str(cfg['native']['shp']),xtk_config='xtk.json',binning_table_ids=cfg['native']['binning_table_ids'],days=[dict(date=r['date'],tl0=str(r['tl0']),pos=str(r['pos'])) for r in rows]); native.update({'wind_fit_config':str(cfg['wind_fit_config'])} if 'wind_fit_config' in cfg else {}); save(work/'inputs.json',native)
    return work/'inputs.json'

def support_context(cfg,rows,primary,target,state,history,code):
    """Reuse primary ancillaries, add only a missing outer neighbor if necessary."""
    cached={r['date']:r for r in science.load_context(primary)}; result=[]
    for row in rows:
        if abs((iso(row['date'])-iso(target)).days)>1: continue
        dependency=history_dependencies(lookup_history(history,row['date'],row['gps_utc_offset_seconds'],cfg))
        if row['date'] in cached and cached[row['date']].get('xtk_dependencies')==dependency: result.append(cached[row['date']]); continue
        identity=dict(day=row['date'],inputs={k:sha(row[k]) for k in ('tl0','shp','pos')},gps_utc_offset=row['gps_utc_offset_seconds'],profile_files={p.name:sha(p) for p in cfg['xtk']['profile_directory'].glob('TIDI_shift_*.dat')},history_dependency=dependency,date_policy=cfg['xtk']['date_policy'],coverage_policy=cfg['xtk']['coverage_policy'],code=code)
        def produce(work,row=row):
            bg=generate_background.process_file(row['tl0'],row['shp'],work/'background',day=row['date'],gps_utc_offset=row['gps_utc_offset_seconds']); generate_background.verify_output(work/'background')
            plan=native_plan(cfg,[row],history,work); x=generate_xtk.process_day(work/'xtk.json',row['date'],work/'crosstalk',pos=row['pos']); generate_xtk.verify_output(work/'crosstalk')
            return dict(bgd='background/'+bg['file'],xtk={str(p['filter']):'crosstalk/'+p['file'] for p in x['products']})
        folder,report,_=stage(state,'support_ancillary',identity,produce); result.append(dict(row,bgd=folder/report['result']['bgd'],xtk={int(f):folder/p for f,p in report['result']['xtk'].items()}))
    if len(result)!=3: raise Waiting(f'Missing previous/current/next context for nominal source {target}')
    return result

def boundary_selection(row,target,known):
    directory,_,packets=packet_rows(row['tl0']); selection=[]; local=0
    for i,p in enumerate(packets):
        if p[0]!=0 or int(directory['packet_length'][i])!=475: continue
        if utc(p[1],p[2],row['gps_utc_offset_seconds']).date().isoformat()==target and (p[1],p[2]*10) not in known: selection.append(local)
        local+=1
    return selection

def utc_inventory(rows,target):
    """Expected UTC packet set from native packet bytes and shutter/scan metadata."""
    from nominal.inputs import merge_science
    from delivery.inventory import packet_key_hash
    science,owners,duplicates,_=merge_science(rows,[target]); keys=set(); omitted=set(); total=set(); source_dates={}
    for i,row in enumerate(owners):
        day=rows[row[2]]
        if utc(row[0],row[1],day['gps_utc_offset_seconds']).date().isoformat()!=target: continue
        key=int(row[0])*1000+int(row[1])*10; total.add(key); source_dates[day['date']]=source_dates.get(day['date'],0)+1
        closed=all(not science[f'shutter{t}_open'][i] for t in (1,2,3,4)); special=34910<=int(science['scan_table_id'][i])<=34940
        (omitted if closed and not special else keys).add(key)
    if not total: raise ValueError('No native packets for requested UTC day')
    return dict(target=target,unique_utc_packets=len(total),exported_packets=len(keys),exported_rows=4*len(keys),omitted_background_packets=len(omitted),packet_keys_sha256=packet_key_hash(keys),source_dates=source_dates,exact_duplicates_removed=len(duplicates),reference_independent=True)

def completed_reuse(state,target,identity,rows,history,cfg,delivery_code):
    path=Path(state)/'completed'/f'{target}.json'
    if not path.exists(): path=Path(state)/'ledger'/f'{target}.json'
    if not path.exists(): return None
    old=read(path)
    if old['state']!='complete' or old['preliminary_stage']!=fingerprint(identity): return None
    delivery=Path(state)/old['delivery']; receipt=verify(delivery)
    if receipt['identity']['primary']!=old['preliminary_stage']: raise ValueError('Completed delivery primary identity differs')
    if receipt['identity'].get('code')!=delivery_code: return None
    for boundary in old['boundaries']:
        folder=Path(state)/'cache/boundary'/boundary['stage']; saved=verify(folder)['identity']; support=[r for r in rows if abs((iso(r['date'])-iso(boundary['source'])).days)<=1]
        if clocks(support)!=saved['inputs']: return None
        source=next(r for r in support if r['date']==boundary['source'])
        if history_dependencies(history_gate(history,source['date'],source['gps_utc_offset_seconds'],cfg,rows))!=saved['trend']: return None
    return old

def record_attempt(state,result):
    """Keep last success independently of any number of later waiting/errors."""
    state=Path(state); day=result['day']; completed=state/'completed'/f'{day}.json'; ledger=state/'ledger'/f'{day}.json'
    if not completed.exists() and ledger.exists():
        old=read(ledger)
        if old['state']=='complete': save(completed,old)
    if completed.exists():
        old=read(completed)
        if result['state']!='complete': result['previous_verified_delivery']=old['delivery']
        elif result['delivery_stage']!=old['delivery_stage']: result['previous_delivery_stage']=old['delivery_stage']
    if result['state']=='complete': save(completed,result)
    save(ledger,result)

def compact_completed(state,result):
    """Remove only reproducible large preliminary scratch after verified delivery."""
    state=Path(state); delivery=verify(state/result['delivery'])
    if delivery['identity']['primary']!=result['preliminary_stage']: raise ValueError('Cannot compact another primary revision')
    folder=state/'cache/preliminary'/result['preliminary_stage']
    if not folder.exists(): return
    verify(folder)
    # Complete source receipt/coefficients have already been copied into delivery.
    if not (state/result['delivery']/'native_receipt.json').is_file() or not (state/result['delivery']/'coefficients/completion.json').is_file(): raise ValueError('Missing compact native evidence')
    shutil.rmtree(folder)

COORDINATOR_MODULES={'daily/'+name for name in ('run.py','storage.py','history.py','white.py','export.py','transfer.py')}
def scientific_code_identity(code): return {name:digest for name,digest in code.items() if name not in COORDINATOR_MODULES}

def reuse_native_stage(state,identity,current_code):
    """Reuse verified numerical work across coordinator-only revisions.

    Science inputs/policies/runtime must be identical, every actual scientific
    module/resource is checked, and the old receipt is retained without rewriting
    its code provenance. This also upgrades pre-component-identity trial caches.
    """
    base=Path(state)/'cache/preliminary'; expected={k:v for k,v in identity.items() if k!='code'}
    for folder in sorted(base.iterdir()) if base.exists() else []:
        if not folder.is_dir() or folder.name.startswith('.'): continue
        record=verify(folder)
        if {k:v for k,v in record['identity'].items() if k!='code'}!=expected: continue
        modules=record['result'].get('code_files_sha256',{})
        if not modules: continue
        if any(current_code.get(name)!=digest for name,digest in modules.items() if name not in COORDINATOR_MODULES): continue
        receipt=read(folder/'native/completion.json')
        if receipt.get('schema')!='tidi-native-generated-day-1' or not receipt.get('complete') or receipt.get('selection')!='all' or not receipt.get('operational_daily_coefficients'): continue
        constants={p.name:sha(p) for p in (Path(__file__).resolve().parents[1]/'calibration').glob('*.json')}; constants['3519AC_InstParam.txt']=sha(Path(__file__).resolve().parents[1]/'3519AC_InstParam.txt')
        if not {'scattering_s0270.json','wind_coefficients_source.json','3519AC_InstParam.txt'}<={r['file'] for r in receipt['input_hashes']}: continue
        if any(row['file'] in constants and constants[row['file']]!=row['sha256'] for row in receipt['input_hashes']): continue
        return folder,record
    return None

def _advance(site,target,state,available,reference_policy):
    from .history import build_history
    from .export import export_sources
    cfg=load_site(site); target_date=iso(target); cutoff=iso(available)
    if target_date+dt.timedelta(days=3)>cutoff: raise Waiting('Target D needs complete D+3 inputs for the accepted processing lag')
    if reference_policy not in POLICIES: raise Unsupported('Explicit supported wind reference policy required')
    # Check astronomy/F03 policy before spending time on a complete retrieval.
    from wind_reference.reference import provenance as policy_info
    years=policy_info('require_supported_year')['supported_explicit_years']
    if reference_policy=='require_supported_year' and not years[0]<=target_date.year<=years[1]: raise Unsupported('This year needs an explicit reviewed F03 reference policy')
    from astropy.time import Time
    from astropy.utils import iers
    table=iers.IERS_B.open(iers.IERS_B_FILE); mjd=Time(target+'T12:00:00',scale='utc').mjd
    if not table['MJD'][0].value<=mjd<=table['MJD'][-1].value: raise Unsupported('Target is outside the installed, recorded IERS-B coverage')
    rows=collect(cfg,target,available); initial_code=code_identity(); code=fingerprint(initial_code)
    inputs={cfg['_path'],cfg['native_site'],cfg['native']['xtk_config'],cfg['bin_index'],cfg['seed_history'],cfg['native']['cpf'],cfg['native']['shp']}
    inputs.update(cfg[k] for k in ('iers_b','leap_seconds','wind_fit_config') if k in cfg)
    inputs.update(r[k] for r in rows for k in ('tl0','pos')); inputs.update(cfg['xtk']['profile_directory'].glob('TIDI_shift_*.dat')); inputs.update(cfg['bin_index'].parent.glob('*.btab'))
    initial_inputs={path:sha(path) for path in inputs}
    publications,examined=white_inputs(cfg,rows,state,code,available)
    initial_inputs.update(cfg.get('_extra_white_inputs', {}))
    cutoff_row=next((r for r in rows if r['date']==available),None)
    if cutoff_row is not None: cutoff_offset=cutoff_row['gps_utc_offset_seconds']
    else:
        paths=plan_native.index_files(cfg['native']['pos_directory'],'pos'); choice=cfg['native']['input_overrides'].get(available,{}).get('pos'); cutoff_pos,_=plan_native.select(paths.get(available,[]),choice,'pos',available)
        if cutoff_pos is None: raise Waiting('Declared availability cutoff needs its own POS clock offset')
        initial_inputs[cutoff_pos]=sha(cutoff_pos)
        cutoff_offset=offset_from_pos(cutoff_pos,available)
    cutoff_pos=cutoff_row['pos'] if cutoff_row is not None else cutoff_pos
    cutoff_clock=dict(day=available,file=cutoff_pos.name,sha256=initial_inputs[cutoff_pos],gps_utc_offset_seconds=cutoff_offset)
    history=build_history(cfg['seed_history'],publications,available,Path(state)/'history',cutoff_gps_utc_offset=cutoff_offset, seed_before_day=cfg.get('_seed_before_day'))
    owner=next(r for r in rows if r['date']==target); readiness=history_gate(history,target,owner['gps_utc_offset_seconds'],cfg,rows)
    profiles={p.name:sha(p) for p in cfg['xtk']['profile_directory'].glob('TIDI_shift_*.dat')}; context=[r for r in rows if abs((iso(r['date'])-target_date).days)<=1]
    context_dependencies={r['date']:history_dependencies(lookup_history(history,r['date'],r['gps_utc_offset_seconds'],cfg)) for r in context}
    import platform,scipy,astropy,erfa
    runtime=dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,astropy=astropy.__version__,erfa=erfa.__version__,system=platform.system(),machine=platform.machine(),threads={k:os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS')})
    identity=dict(restart_policy=cfg['restart_policy'],wind_fit=cfg['_wind_fit'],day=target,science=clocks(context),cpf=sha(owner['cpf']),shp=sha(owner['shp']),profiles=profiles,trend_dependencies=history_dependencies(readiness),reference_policy=reference_policy,xtk_date_policy=cfg['xtk']['date_policy'],coverage_policy=cfg['xtk']['coverage_policy'],binning_table_ids=cfg['native']['binning_table_ids'],code=fingerprint(scientific_code_identity(initial_code)),iers_b=sha(iers.IERS_B_FILE),leap_seconds=sha(cfg['leap_seconds']) if 'leap_seconds' in cfg else 'Astropy_ERFA_packaged',runtime=runtime)
    completed=completed_reuse(state,target,identity,rows,history,cfg,code)
    if completed is not None:
        from .storage import ROOT
        if any(sha(path)!=digest for path,digest in initial_inputs.items()) or any(sha(ROOT/name)!=digest for name,digest in initial_code.items()): raise ValueError('Input/code changed during completed-day verification')
        completed.update(available_through=available,cutoff_clock=cutoff_clock,history_snapshot=history['snapshot_id'],history_readiness=readiness,white_inputs=examined,preliminary_reused=True,delivery_reused=True)
        return completed
    def produce(work):
        candidate=reuse_native_stage(state,identity,initial_code)
        if candidate is not None:
            source,record=candidate
            for item in source.iterdir():
                if item.name=='stage.json': continue
                if item.is_dir(): shutil.copytree(item,work/item.name)
                else: shutil.copy2(item,work/item.name)
            return dict(record['result'],reuse=dict(original_stage=source.name,scientific_modules_verified=True,science_inputs_policies_and_runtime_identical=True,original_code_provenance_retained=True))
        plan=native_plan(cfg,rows,history,work); return science.capture_day(plan,target,work,reference_policy,context_dependencies)
    primary,primary_report,reused=stage(state,'preliminary',identity,produce); raw=science.load_arrays(primary/'preliminary.npz'); days=science.load_context(primary)
    coefficients=nd_coefficients(primary); final=science.nd.preserved.stage.final_product(raw,coefficients)
    sources=[dict(raw=raw,final=final,days=days,owner=target,offset=owner['gps_utc_offset_seconds'])]; boundaries=[]; known=set(zip(map(int,raw['time']),map(int,raw['ms_time'])))
    for row in context:
        if row['date']==target: continue
        selected=boundary_selection(row,target,known)
        if not selected: continue
        gate=history_gate(history,row['date'],row['gps_utc_offset_seconds'],cfg,rows); support=support_context(cfg,rows,primary,row['date'],state,history,code)
        sid=dict(restart_policy=cfg['restart_policy'],source=row['date'],target=target,local_packets=selected,inputs=clocks(support),trend=history_dependencies(gate),reference_policy=reference_policy,code=code,primary=primary.name)
        def supplement(work):
            fields=science.subset_preliminary(support,row['date'],selected,reference_policy,restart_policy=cfg['restart_policy'],bin_ids=cfg['native']['binning_table_ids']); science.save_arrays(work/'preliminary.npz',fields)
            return dict(source=row['date'],target=target,packets=len(selected),coefficient_fitting_performed=False)
        folder,report,again=stage(state,'boundary',sid,supplement); extra=science.load_arrays(folder/'preliminary.npz'); corrected=science.nd.preserved.stage.final_product(extra,coefficients)
        sources.append(dict(raw=extra,final=corrected,days=support,owner=row['date'],offset=row['gps_utc_offset_seconds'])); boundaries.append(dict(source=row['date'],packets=len(selected),stage=folder.name,reused=again,calibration_readiness=gate))
    inventory=utc_inventory(context,target)
    publication_id=dict(primary=primary.name,boundaries=[b['stage'] for b in boundaries],target=target,coefficient_sha256=sha(primary/'native/coefficients/completion.json'),utc_inventory=inventory,code=code)
    def publish(work):
        if any(sha(path)!=digest for path,digest in initial_inputs.items()): raise ValueError('Input changed before LOS publication')
        result=export_sources(sources,target,work/'los')
        if result['packets']!=inventory['exported_packets'] or result['rows']!=inventory['exported_rows'] or result.get('packet_keys_sha256')!=inventory['packet_keys_sha256']: raise ValueError('LOS packet set differs from independent native UTC inventory')
        if result['selection']['omitted_background_packets']!=inventory['omitted_background_packets']: raise ValueError('UTC background omission count differs')
        from scipy.io import netcdf_file
        if result['filename']:
            with netcdf_file(work/'los'/result['filename'],mmap=False) as data:
                accepted=data.variables['p_status'][:]==0; wind=data.variables['s'][:]; variance=data.variables['var_s'][:]
                if np.any(accepted&(~np.isfinite(wind)|(wind<=-9000)|~np.isfinite(variance)|(variance<=0))): raise ValueError('Accepted LOS has invalid wind/variance')
        from .storage import ROOT
        if any(sha(path)!=digest for path,digest in initial_inputs.items()) or any(sha(ROOT/name)!=digest for name,digest in initial_code.items()): raise ValueError('Input/code changed before atomic LOS publication')
        shutil.copy2(primary/'native/completion.json',work/'native_receipt.json'); shutil.copytree(primary/'native/coefficients',work/'coefficients')
        save(work/'utc_inventory.json',inventory); result['independent_native_utc_inventory_verified']=True; return result
    delivery,report,again=stage(state,'delivery',publication_id,publish)
    from .storage import ROOT
    if any(sha(path)!=digest for path,digest in initial_inputs.items()) or any(sha(ROOT/name)!=digest for name,digest in initial_code.items()): raise ValueError('Input/code changed during incremental processing')
    all_readiness=[readiness]+[b['calibration_readiness'] for b in boundaries]
    return dict(day=target,state='complete',available_through=available,cutoff_clock=cutoff_clock,delivery=str(delivery.relative_to(state)),delivery_stage=delivery.name,preliminary_stage=primary.name,preliminary_reused=reused,delivery_reused=again,boundaries=boundaries,white_inputs=examined,history_snapshot=history['snapshot_id'],seed_assisted=history['seed_assisted'],history_readiness=readiness,raw_calibration_input_inventory_verified=all(r['raw_input_inventory_verified'] for r in all_readiness),native_segment_inventory_verified=True,bootstrap_seed_window_days_by_source={r['target_day']:r['bootstrap_seed_window_days'] for r in all_readiness if r['bootstrap_seed_window_days']},iers_b_sha256=sha(iers.IERS_B_FILE),result=report['result'])

def nd_coefficients(primary): return science.nd.wind.load_for_production(primary/'native/coefficients')

def advance_day(site,day,state_directory,availability_cutoff,reference_policy='require_supported_year',*,keep_preliminary=False):
    state=Path(state_directory).resolve(); iso(day); iso(availability_cutoff)
    with lock(state):
        try:
            cfg=load_site(site)
            with astronomy_resources(cfg): result=_advance(site,day,state,availability_cutoff,reference_policy)
        except Waiting as error: result=dict(day=day,state='waiting_for_inputs',reason=str(error),available_through=availability_cutoff)
        except Unsupported as error: result=dict(day=day,state='unsupported',reason=str(error),available_through=availability_cutoff)
        except Exception as error:
            result=dict(day=day,state='failed',reason=f'{type(error).__name__}: {error}',available_through=availability_cutoff); record_attempt(state,result); raise
        record_attempt(state,result)
        if result['state']=='complete' and not keep_preliminary: compact_completed(state,result)
        return result

def advance_range(site,start,end,state_directory,availability_cutoff,reference_policy='require_supported_year',*,keep_preliminary=False):
    first,last=iso(start),iso(end)
    if last<first: raise ValueError('Range end precedes start')
    results=[]
    for index in range((last-first).days+1):
        day=(first+dt.timedelta(days=index)).isoformat(); result=advance_day(site,day,state_directory,availability_cutoff,reference_policy,keep_preliminary=keep_preliminary); results.append(result); print(json.dumps({k:result[k] for k in ('day','state')}),flush=True)
    return results

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--site',type=Path,required=True); p.add_argument('--state',type=Path,required=True); p.add_argument('--available-through',required=True); p.add_argument('--reference-policy',choices=POLICIES,default='require_supported_year'); p.add_argument('--keep-preliminary',action='store_true',help='Keep reproducible large cache for bounded diagnostics'); group=p.add_mutually_exclusive_group(required=True); group.add_argument('--day'); group.add_argument('--start'); p.add_argument('--end'); a=p.parse_args()
    if a.day and a.end: p.error('--end belongs with --start')
    end=a.day or a.end or (iso(a.available_through)-dt.timedelta(days=3)).isoformat(); start=a.day or a.start
    results=advance_range(a.site,start,end,a.state,a.available_through,a.reference_policy,keep_preliminary=a.keep_preliminary); print(json.dumps(dict(days=[{k:r[k] for k in ('day','state')} for r in results]),indent=2))
    if any(r['state']!='complete' for r in results): raise SystemExit(2)

if __name__=='__main__': main()
