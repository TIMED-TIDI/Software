"""Source white-light smoothing and coverage-aware supplied-trend lookup."""
import datetime as dt
from dataclasses import dataclass
import numpy as np
from scipy.io import netcdf_file
from .numerics import source_inverse

F = np.float32

def _regression(x,y,terms):
    """REGR20 mode 0 coefficient path, retaining its REAL*4 accumulators."""
    basis=np.column_stack((x,F(x*x)))[:,:terms]; n=len(y)
    means=np.sum(basis.astype('f8'),axis=0)/n; mean_y=sum(map(float,y))/n
    delta=basis.astype('f8')-means; dy=y.astype('f8')-mean_y
    sigma=np.sqrt(sum(dy*dy)/(n-1)); deviations=np.sqrt(np.sum(delta*delta,axis=0)/(n-1))
    if sigma==0: return F(mean_y),np.zeros(terms,'f4'),0
    if np.any(deviations==0): return F(0),np.zeros(terms,'f4'),6
    correlation=np.zeros(terms,'f4')
    for row,residual in zip(delta,dy): correlation=F(correlation+row*residual)
    correlation=F(correlation/((n-1)*deviations*sigma))
    matrix=delta.T@delta/((n-1)*deviations[:,None]*deviations[None,:])
    try: inverse=source_inverse(matrix)
    except np.linalg.LinAlgError: return F(0),np.zeros(terms,'f4'),11
    coefficients=np.zeros(terms,'f4'); intercept=F(mean_y)
    for j in range(terms):
        for k in range(terms): coefficients[j]=F(float(coefficients[j])+float(correlation[k])*inverse[j,k])
        coefficients[j]=F(float(coefficients[j])*sigma/deviations[j])
        intercept=F(float(intercept)-float(coefficients[j])*means[j])
    return intercept,coefficients,0

def smooth_positions(date,position):
    """FIT_SHIFT: ±2.5 days, linear for 3 samples, quadratic for 4+, no clipping.

    This explicitly reproduces the source's inclusion of bad position sentinels.
    It is not a quality-screened calibration policy.
    """
    date=np.asarray(date,'f4'); position=np.asarray(position,'f4')
    if date.ndim!=1 or position.shape!=date.shape or not len(date): raise ValueError('Expected matching nonempty 1D inputs')
    if not np.all(np.isfinite(date)) or not np.all(np.isfinite(position)): raise ValueError('Nonfinite smoothing input')
    out=np.empty_like(position); status=np.zeros(len(date),'i4'); counts=np.empty(len(date),'i4'); radius=F(F(2.5)/F(365.25))
    for i,value in enumerate(date):
        selection=np.flatnonzero(np.abs(F(date-value))<=radius); n=len(selection); counts[i]=n
        if n>100: raise ValueError('Source FIT_SHIFT capacity exceeded (100 samples per window)')
        if n==1: out[i]=position[i]
        elif n==2: out[i]=F(F(.5)*F(position[selection[0]]+position[selection[1]]))
        else:
            anchor=date[selection[0]]; x=F(date[selection]-anchor); terms=1 if n==3 else 2
            a0,a,error=_regression(x,position[selection],terms); status[i]=error; dx=F(value-anchor)
            out[i]=F(a0+F(a[0]*dx))
            if terms==2: out[i]=F(out[i]+F(F(a[1]*dx)*dx))
    return out,dict(window_samples=counts,regression_status=status)

def utc_noon_gps(day,gps_utc_offset):
    """Caller explicitly supplies the date's GPS-UTC offset; no example-year default."""
    date=dt.date.fromisoformat(day) if isinstance(day,str) else day
    if not isinstance(date,dt.date) or not 0<=gps_utc_offset<100: raise ValueError('Invalid date/offset')
    return (date-dt.date(1980,1,6)).days*86400+43200+gps_utc_offset

@dataclass
class WhiteTrend:
    time: np.ndarray
    position: np.ndarray
    fit_position: np.ndarray
    status: np.ndarray
    date: np.ndarray

    @classmethod
    def read(cls,path):
        with netcdf_file(path,mmap=False) as data:
            arrays=[np.array(data.variables[n][:]) for n in ('time','position','fit_position','p_status','date')]
            if not np.all(data.variables['fw1_position'][:]==6) or not np.all(data.variables['fw2_position'][:]==3): raise ValueError('Expected FWC12 / wheel6,3 trend')
        obj=cls(*arrays)
        if obj.time.ndim!=1 or not len(obj.time) or any(x.shape!=obj.time.shape for x in arrays): raise ValueError('Invalid trend dimensions')
        if np.any(np.diff(obj.time.astype('i8'))<=0) or any(not np.all(np.isfinite(x)) for x in arrays): raise ValueError('Invalid trend values/order')
        return obj

    def lookup(self,time,max_age_s=None):
        """Earlier wins a nearest-time tie, as GET_SHIFT. Always expose coverage/age.

        Outside coverage or invalid values return their state and an unusable
        value, rather than silently clamping or accepting a zero status bit.
        max_age_s is an optional caller policy, not a new calibration threshold.
        """
        if not np.isfinite(time) or max_age_s is not None and (not np.isfinite(max_age_s) or max_age_s<0): raise ValueError('Invalid lookup time/age limit')
        query=float(time); upper=int(np.searchsorted(self.time,query)); lower=max(0,upper-1); upper=min(upper,len(self.time)-1)
        row=lower if query-float(self.time[lower])<=float(self.time[upper])-query else upper
        age=abs(query-float(self.time[row])); value=float(self.fit_position[row]); state='covered'
        if query<self.time[0]: state='before_coverage'
        elif query>self.time[-1]: state='after_coverage'
        elif self.status[row]!=0 or not 0<=value<=160: state='invalid'
        elif max_age_s is not None and age>max_age_s: state='stale'
        affected=(np.abs(F(self.date-self.date[row]))<=F(F(2.5)/F(365.25))) & ((self.position<0)|(self.position>160))
        freshness='not_evaluated' if max_age_s is None else ('fresh' if age<=max_age_s else 'stale')
        return dict(state=state,usable=state=='covered',freshness_state=freshness,row=row,age_seconds=age,source_fit_position=value,value=value if state=='covered' else None,lower_row=lower,upper_row=upper,bracket_gap_seconds=float(self.time[upper])-float(self.time[lower]),smoothing_window_has_invalid_position=bool(np.any(affected)))
