"""Explicit-date XTK input selection; matrix generator remains unpromoted."""
import datetime as dt
import hashlib,json,math
from pathlib import Path
import numpy as np
from tidi_calibration import read_shift_calibration
from .trend import utc_noon_gps

def scattering_coefficients(day,configuration,date_policy):
    """Fixed S0270 laws, with an explicit choice about the broken year table."""
    day=dt.date.fromisoformat(day) if isinstance(day,str) else day
    if configuration not in (3,4,5,6) or date_policy not in ('strict_source','gregorian'): raise ValueError('Explicit supported filter/date policy required')
    if date_policy=='strict_source' and not 2001<=day.year<=2014: raise ValueError('S0270 scattering year table is undefined for this year')
    days=days_since_2001(day.year,day.timetuple().tm_yday); data=json.loads(Path(__file__).with_name('scattering_s0270.json').read_text()); result=[]
    for telescope in (1,2,3,4):
        value=np.zeros(3,'f8')
        for mode in (3,configuration) if configuration!=3 else (3,):
            for rule in data['rules']:
                if rule['filter']!=mode or rule['telescope']!=telescope: continue
                start,stop=rule['start_day_inclusive'],rule['end_day_exclusive']
                if (start is None or days>=start) and (stop is None or days<stop):
                    years=(days-rule['anchor_day'])/data['days_per_year']; value=np.array(rule['intercept'])+np.array(rule['slope'])*years
        a0,a1,e=value; result.append([a0,a0,a1,-a1,e,e])
    return np.array(result)

def shift_profile(profile,shift):
    """Source REAL*4 natural spline; out-of-range queries reset to original bin."""
    y=np.asarray(profile,'f4'); n=len(y); F=np.float32
    if y.ndim!=1 or not 2<=n<=100 or not np.all(np.isfinite(y)) or not np.isfinite(shift): raise ValueError('Invalid source spline input')
    y2=np.zeros(n,'f4'); u=np.zeros(n,'f4')
    for i in range(1,n-1):
        p=F(F(F(.5)*y2[i-1])+F(2)); y2[i]=F(F(-.5)/p)
        difference=F(F(y[i+1]-y[i])-F(y[i]-y[i-1])); u[i]=F(F(F(F(6)*difference)/F(2)-F(F(.5)*u[i-1]))/p)
    for i in range(n-2,-1,-1): y2[i]=F(F(y2[i]*y2[i+1])+u[i])
    original=np.arange(1,n+1,dtype='f4'); query=F(original-F(shift)); outside=(query<1)|(query>n); query[outside]=original[outside]
    lower=np.clip(np.ceil(query).astype(int)-2,0,n-2); upper=lower+1; a=F(original[upper]-query); b=F(query-original[lower])
    return F(F(a*y[lower])+F(b*y[upper])+F(F(F(F(a*a*a)-a)*y2[lower]+F(F(b*b*b)-b)*y2[upper])/F(6)))

def _area(a0,a1):
    if a0<=0 or a1==0: raise ValueError('Undefined source scattering area')
    total=0.; log_factor=0.; logarithm=math.log(a0)
    for i in range(1,176):
        log_factor+=math.log(float(i)); argument=-math.log(float(2*i-1))-log_factor-float(2*(i-1))*logarithm
        total+=math.exp(argument) if argument<math.log(1e300) else 1e300
    return total/(a0*abs(a1))

def _self_scatter(a0,a1,norm,left):
    p1=a0-.5*a1; p2=a0+.5*a1
    if min(p1,p2)<=0 or norm<=0: raise ValueError('Undefined source self-scattering')
    term1=math.log(p2/p1); total1=0.; total2=0.; log_factor=0.
    for i in range(1,176):
        log_factor+=math.log(float(i)); term2=math.log(float(2*i-1)); p=p1 if left else p2
        argument=-float(2*i-1)*math.log(p)-term2-log_factor
        total1+=math.exp(argument) if argument<math.log(1e300) else 1e300
        if i>=2:
            term3=term2+math.log(float(i-1)); argument2=-float(2*(i-1))*math.log(p2)-term3-log_factor; argument1=-float(2*(i-1))*math.log(p1)-term3-log_factor
            second=math.exp(argument2) if argument2<(1e300 if left else math.log(1e300)) else 1e300
            first=math.exp(argument1) if argument1<math.log(1e300) else 1e300; total2+=second-first
    return ((total1-(term1-.5*total2)/a1)/a1)/norm if left else ((-total1+(term1-.5*total2)/a1)/a1)/norm

def matrices(inputs,day,configuration,date_policy):
    """Python S0270 equations, returning matrices in the NetCDF/Python orientation.

    Preserve the source's row-weighted normal equation and gamma=.01 everywhere.
    LAPACK replaces source LU arithmetic only; numerical differences are audited.
    No archived product, LOS, PSTAT or wind comparison is an input.
    """
    provenance=inputs.get('provenance',{})
    if provenance.get('day')!=str(day) or provenance.get('filter')!=configuration: raise ValueError('XTK input day/filter mismatch')
    if np.any(inputs['first_channel'][1:]<=inputs['last_channel'][:-1]): raise ValueError('Overlapping telescope profile channels')
    coefficients=scattering_coefficients(day,configuration,date_policy); mean=np.zeros(6,'f8')
    for values in coefficients: mean+=.25*values
    a0r,a0l,a1r,a1l,er,el=mean
    if min(a0r,a0l,er,el)<=0 or a1r<=0 or a1l>=0: raise ValueError('Unsupported source coefficient interval')
    diag=np.zeros(255,'f8')
    for first,last,profile,shift in zip(inputs['first_channel'],inputs['last_channel'],inputs['profiles'],inputs['shifts']):
        if not 1<=first<=last<=255: raise ValueError('Invalid profile channel interval')
        diag[first-1:last]=shift_profile(profile[:last-first+1],shift)
    area_l=_area(a0l,a1l); area_r=_area(a0r,a1r); pr=math.exp((1/a0r)**2); pl=math.exp((1/a0l)**2); h=el*(pl-1)/(er*(pr-1)); norm=area_l+h*area_r
    total=(el*area_l+er*area_r*h)/norm; distance=np.arange(-254,255,dtype='f8'); kernel=np.empty(509,'f8')
    for j,x in enumerate(distance):
        if x<0: kernel[j]=el*(math.exp((1/(a0l+a1l*x))**2)-1)/norm
        elif x>0: kernel[j]=er*(math.exp((1/(a0r+a1r*x))**2)-1)/norm*h
        else: kernel[j]=(1-total)+(el*_self_scatter(a0l,a1l,norm,True)+h*er*_self_scatter(a0r,a1r,norm,False))
    offset=np.arange(255)[:,None]-np.arange(255)[None,:]+254; scatter=kernel[offset]
    atc=scatter.T*diag[None,:]; ata=scatter.T@((diag*diag)[:,None]*scatter); ata.flat[::256]+=.01
    inverse=np.linalg.solve(ata,atc); forward=scatter*diag[None,:]
    if not np.all(np.isfinite(forward)) or not np.all(np.isfinite(inverse)): raise ValueError('Nonfinite generated matrix')
    return forward.T.astype('f4'),inverse.T.astype('f4')

def days_since_2001(year,doy):
    if year<2001: raise ValueError('XTK source epoch starts in 2001')
    day=dt.date(year,1,1)+dt.timedelta(days=doy-1)
    if doy<1 or day.year!=year: raise ValueError('Invalid year/day-of-year')
    return (day-dt.date(2001,1,1)).days+1

def select_profiles(directory,day,configuration):
    """Select by declared validity and telescope/filter, never by wind agreement."""
    day=dt.date.fromisoformat(day) if isinstance(day,str) else day; code=day.year*1000+day.timetuple().tm_yday; result=[]
    for telescope in (45,135,225,315):
        matches=[]
        for path in sorted(Path(directory).glob(f'TIDI_shift_*_{telescope:03d}_FWC{configuration}_D006.dat')):
            profile=read_shift_calibration(path)
            if profile.initial_date<=code<=profile.final_date: matches.append((path,profile))
        if len(matches)!=1: raise ValueError(f'Expected one D006 profile: {day}, F{configuration}, T{telescope}; found {len(matches)}')
        result.append(matches[0])
    return result

def prepare_inputs(directory,trend,day,configuration,gps_utc_offset,reference_offsets,*,max_age_s=None):
    """Resolve profiles and source float32 shifts before any XTK comparison.

    reference_offsets maps calibration YYYYDOY to GPS-UTC seconds; it is explicit
    because those dates need not have the target day's leap-second offset.
    """
    target=trend.lookup(utc_noon_gps(day,gps_utc_offset),max_age_s)
    if not target['usable']: raise ValueError(f'Target white trend unavailable: {target}')
    profiles=select_profiles(directory,day,configuration); references=[]; shifts=[]; records=[]
    for path,profile in profiles:
        code=profile.measurement_date; year,doy=divmod(code,1000)
        if code not in reference_offsets: raise ValueError(f'Missing GPS-UTC offset for reference {code}')
        reference_day=dt.date(year,1,1)+dt.timedelta(days=doy-1)
        if reference_day.year!=year or doy<1: raise ValueError('Invalid profile reference date')
        lookup=trend.lookup(utc_noon_gps(reference_day,reference_offsets[code]),max_age_s)
        if not lookup['usable']: raise ValueError(f'Reference white trend unavailable: {lookup}')
        references.append(code); shifts.append(np.float32(np.float32(target['value'])-np.float32(lookup['value'])))
        records.append(dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),reference_date=code,reference_lookup=lookup))
    arrays=[np.pad(np.asarray(profile.profile,'f4'),(0,255-len(profile.profile))) for path,profile in profiles]
    return dict(profiles=arrays,first_channel=np.array([x.profile_channel[0] for p,x in profiles],'i4'),last_channel=np.array([x.profile_channel[-1] for p,x in profiles],'i4'),reference_dates=np.array(references,'i4'),shifts=np.array(shifts,'f4'),provenance=dict(day=str(day),filter=configuration,target_lookup=target,profiles=records,shifts=list(map(float,shifts))))
