"""Source-documented neighboring BGD context; all scientific calculations preserved."""
from collections import Counter
from datetime import date,timedelta
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from nominal.inputs import sha

POLICY='s0704_neighbor_bgd_v1'
ARRAYS={'time':'time','gain_number':'gain','integration':'int_period','wheels':'fw_positions','coefficients':'coefs'}

def source_window(days,target):
    """Earlier files own overlaps; source reads last51 previous/all current/first50 next."""
    tables=[];metadata=[];last=None
    for delta in (-1,0,1):
        label=(date.fromisoformat(target)+timedelta(days=delta)).isoformat();day=next((d for d in days if d['date']==label),None)
        if day is None:metadata.append(dict(date=label,state='missing'));continue
        with netcdf_file(day['bgd'],mmap=False) as ds:
            n=len(ds.variables['time'][:]);indices=np.arange(max(0,n-51),n) if delta<0 else np.arange(min(n,50)) if delta>0 else np.arange(n)
            data={a:np.array(ds.variables[b][:])[indices] for a,b in ARRAYS.items()};order=int(np.asarray(ds.variables['norder'].data));shape=ds.shapes_file.decode().strip()
            data['coefficients']=data['coefficients'][:,:order];status=np.array(ds.variables['p_status'][:])[indices];spectra=np.array(ds.variables['spectra'][:])[indices]
            valid=(status==0)&np.all(spectra<=4090,axis=1);take=[];overlap=0
            for i in np.flatnonzero(valid):
                t=int(data['time'][i])
                if last is not None and t<=last:overlap+=1;continue
                if not np.isfinite(data['coefficients'][i]).all():raise ValueError('Nonfinite valid BGD coefficients')
                take.append(int(i));last=t
            metadata.append(dict(date=label,state='supplied',path=str(day['bgd']),sha256=sha(day['bgd']),file_rows=n,requested_rows=len(indices),valid_rows=int(valid.sum()),overlap_rows_skipped=overlap,retained_rows=len(take),order=order,shapes=shape))
            tables.append({a:v[take] for a,v in data.items()})
    if not any(m['date']==target and m['state']=='supplied' for m in metadata):raise ValueError('Missing owning BGD')
    if len({m['shapes'] for m in metadata if m['state']=='supplied'})!=1 or len({m['order'] for m in metadata if m['state']=='supplied'})!=1:raise ValueError('Incompatible neighboring BGD shape/order')
    data={a:np.concatenate([t[a] for t in tables]) for a in ARRAYS}
    if np.any(np.diff(data['time'])<=0):raise ValueError('Background time overlap remains')
    return data,metadata

def state_coverage(model,time,gain,integration,fw1,fw2,scan):
    """Coverage diagnostics only; source500s support does not add a new flag rule."""
    branch,wheel=model.state(int(scan),int(fw1),int(fw2));keep=model.good&(model.gain_number==int(gain)+1)&(model.integration.astype('f4')==np.float32(integration))
    keep&=np.isin(model.wheels[:,0],(7,8)) if branch==3 else model.wheels[:,1]==wheel
    times=model.time[keep];dt=times-int(time);local=dt[abs(dt)<500]
    state='missing_state' if not len(times) else 'stale_state' if not len(local) else 'bracketed' if local.min()<=0<=local.max() else 'one_sided'
    return dict(state=state,local_count=len(local),nearest_age=float(np.min(abs(dt))) if len(dt) else np.nan,past=bool(np.any(local<=0)),future=bool(np.any(local>=0)))

class BackgroundContext:
    def __init__(self,config,dates=None,collect=True):
        self.config=config;self.days=[d for d in config['days'] if dates is None or d['date'] in dates];self.collect=collect;self.models={};self.coverage={};self.emitted=[]

    def build(self,original,path,calibration,**kwargs):
        model=original(path,calibration,**kwargs);owners=[d for d in self.days if d['bgd']==Path(path).resolve()]
        if len(owners)!=1:raise ValueError('BGD path must identify one configured owning day')
        owner=owners[0];days=self.days
        if self.config.get('context')=='fixture_only':days=[owner]
        elif 'context_dates' in owner:days=[d for d in days if d['date'] in set(owner['context_dates'])|{owner['date']}]
        values,metadata=source_window(days,owner['date'])
        for name,value in values.items():setattr(model,name,value)
        model.good=np.ones(len(model.time),bool)
        with netcdf_file(kwargs['shape_path'],mmap=False) as ds:
            for number in np.unique(model.gain_number):
                if int(number) not in model.mean:
                    model.mean[int(number)]=np.array(ds.variables[f'bg0_G{number}'][:],float);model.kernel[int(number)]=np.array(ds.variables[f'bgKernal_G{number}'][:],float)
        self.models[owner['date']]=dict(files=metadata,retained_records=len(model.time),source='retrieveS0704/remove_background.F:265,354-635; existing state and500s local model unchanged')
        if self.collect:
            evaluate=model.evaluate;cache={}
            def observed(time,gain,integration,fw1,fw2,scan,raw):
                result=evaluate(time,gain,integration,fw1,fw2,scan,raw)
                for i,values in enumerate(zip(time,gain,integration,fw1,fw2,scan)):
                    t,g,period,w1,w2,table=values;key=(int(t),int(g),float(np.float32(period)),int(w1),int(w2),int(table))
                    if key not in cache:cache[key]=state_coverage(model,*values)
                    row=dict(cache[key],model_status=int(result.status[i]));self.coverage[int(round(float(t)*100))]=row
                return result
            model.evaluate=observed
        return model

    def enrich(self,original,records,pos):
        records=tuple(records);raw=original(records,pos)
        missing=dict(state='not_evaluated',local_count=-1,nearest_age=np.nan,past=False,future=False,model_status=-1)
        values=[self.coverage.get(r.gps_seconds*100+r.centisecond,missing) for r in records];self.emitted.extend(v['state'] for v in values)
        for name,key,dtype in [('background_context_state','state','U24'),('background_local_count','local_count',np.int32),('background_nearest_age_seconds','nearest_age',float),('background_has_past','past',bool),('background_has_future','future',bool),('background_model_status','model_status',np.int32)]:raw[name]=np.array([v[key] for v in values],dtype=dtype)
        return raw

    def provenance(self):return dict(policy=POLICY,source_context=self.models,coverage_rows=dict(Counter(self.emitted)),diagnostics_do_not_change_flags=True)
