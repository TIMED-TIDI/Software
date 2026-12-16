"""Explicit daily harmonic coefficient estimators; source OLS remains the default."""
import json,hashlib
from pathlib import Path
import numpy as np

SCHEMA='tidi-wind-fit-config-1'
METHOD_VERSION='huber_mad_v1'
HUBER_DEFAULTS=dict(huber_c=1.345,max_iterations=200,tolerance=1e-8,minimum_samples=4,rank_rtol=float(np.sqrt(np.finfo(float).eps)))
class FitFailure(ValueError):
    def __init__(self,state,**detail):
        self.state=state;self.detail=dict(state=state,**detail);super().__init__(json.dumps(self.detail,sort_keys=True))

def load_config(value=None):
    if value is None: return dict(schema=SCHEMA,method='source_ols')
    d=json.loads(Path(value).read_text()) if isinstance(value,(str,Path)) else dict(value)
    if d.get('schema')!=SCHEMA or d.get('method') not in ('source_ols','huber_mad'):raise ValueError('Explicit supported wind-fit schema/method required')
    if d['method']=='source_ols':
        if set(d)!={'schema','method'}:raise ValueError('source_ols has no robust parameters')
        return d
    if set(d)-{'schema','method',*HUBER_DEFAULTS}:raise ValueError('Unknown robust fit parameter')
    d={**HUBER_DEFAULTS,**d}
    if not isinstance(d['max_iterations'],int) or isinstance(d['max_iterations'],bool) or d['max_iterations']<1:raise ValueError('Invalid iteration limit')
    if not isinstance(d['minimum_samples'],int) or isinstance(d['minimum_samples'],bool) or d['minimum_samples']<4:raise ValueError('At least four samples required')
    for k in ('huber_c','tolerance','rank_rtol'):
        if isinstance(d[k],bool)or not np.isfinite(d[k])or d[k]<=0:raise ValueError('Invalid '+k)
    if d['rank_rtol']>=1:raise ValueError('Invalid rank tolerance')
    return d

def design(track):
    a=np.asarray(track,dtype=float)*np.pi/180.
    return np.column_stack((np.ones(len(a)),np.cos(a),np.sin(a)))

def mad(residual):
    r=np.asarray(residual,dtype=float)
    return float(np.median(np.abs(r-np.median(r)))/0.6744897501960817)

def weights(residual,scale,c):
    a=np.abs(residual);return np.minimum(1.,np.divide(c*scale,a,out=np.ones_like(a),where=a>0))

def _solve(X,y,w,rtol):
    A=X*np.sqrt(w)[:,None];b=y*np.sqrt(w);coef,_,rank,s=np.linalg.lstsq(A,b,rcond=rtol)
    if rank!=3:raise FitFailure('rank_deficient',rank=int(rank),singular_values=s.tolist())
    return coef,float(s[0]/s[-1])

def fit(track,wind,config=None):
    """Huber IRLS with iterated centered MAD; raises explicitly on undefined fits."""
    cfg=load_config(config)
    if cfg['method']!='huber_mad':raise ValueError('Robust fit requires huber_mad configuration')
    t=np.asarray(track,dtype=float);y=np.asarray(wind,dtype=float)
    if t.ndim!=1 or t.shape!=y.shape:raise FitFailure('misaligned_inputs')
    if len(y)<cfg['minimum_samples']:raise FitFailure('insufficient_samples',samples=len(y),required=cfg['minimum_samples'])
    if not np.isfinite(t).all()or not np.isfinite(y).all():raise FitFailure('nonfinite_inputs')
    X=design(t);beta,condition=_solve(X,y,np.ones(len(y)),cfg['rank_rtol']);r=y-X@beta;scale=mad(r);zero=100*np.finfo(float).eps*(1+float(np.median(np.abs(y))));converged=False;state='fitted'
    for iteration in range(1,cfg['max_iterations']+1):
        if scale<=zero:
            if np.max(np.abs(r))<=zero:converged=True;state='exact_fit';scale=0.;w=np.ones(len(y));break
            raise FitFailure('degenerate_residual_scale',samples=len(y),scale=scale,numerical_zero=zero)
        w=weights(r,scale,cfg['huber_c']);next_beta,condition=_solve(X,y,w,cfg['rank_rtol']);next_r=y-X@next_beta;next_scale=mad(next_r)
        change=float(np.max(np.abs(next_beta-beta))/(1+np.max(np.abs(beta))));scale_change=abs(next_scale-scale)/(1+scale)
        beta,r,scale=next_beta,next_r,next_scale
        if change<=cfg['tolerance']and scale_change<=cfg['tolerance']:
            if scale<=zero:continue
            w=weights(r,scale,cfg['huber_c']);converged=True;break
    if not converged:raise FitFailure('nonconverged',iterations=cfg['max_iterations'],last_coefficients=beta.tolist(),scale=scale)
    z=r/scale if scale else np.zeros(len(y));a=np.abs(z);loss=np.where(a<=cfg['huber_c'],.5*z*z,cfg['huber_c']*(a-.5*cfg['huber_c']))
    detail=dict(state=state,method=METHOD_VERSION,samples=len(y),iterations=iteration,converged=True,scale=scale,scale_definition='centered residual MAD / 0.6744897501960817, updated each IRLS step',huber_c=cfg['huber_c'],condition=condition,weighted_objective=float(loss.sum()),downweighted=int((w<1).sum()),substantially_downweighted=int((w<.5).sum()),minimum_weight=float(w.min()),weight_quantiles=np.percentile(w,[0,1,5,50,95,100]).tolist(),effective_samples=float(w.sum()**2/(w@w)),weights_sha256=hashlib.sha256(w.astype('<f8').tobytes()).hexdigest())
    return beta,detail,w
