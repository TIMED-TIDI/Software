"""Source FIT_3 and EPET bias-II diagnostic/scalar-commit adapter.

Native physical bin validation remains a separate gate. Unknown retained source
diagnostic state is explicit; no zero calibration or new science flag is invented.
"""
import copy
import numpy as np
from .white_stream import inferred_bias

F=np.float32
D=np.float64
SOURCE_GAINS=(160.,40.,10.,5.)

def source_gain(index):
    if isinstance(index,bool) or not isinstance(index,(int,np.integer)) or not 1<=index<=4:raise ValueError('Source engineering gain index must be1–4')
    return F(SOURCE_GAINS[index-1])

def fit_three(x1,x2,y,sigmay=None,mode=0):
    """FIT_3.F direct cofactor inverse, source double sums and REAL*4 outputs."""
    x1,x2,y=(np.asarray(v,'f4') for v in (x1,x2,y));sigma=np.ones(len(y),'f4') if sigmay is None else np.asarray(sigmay,'f4')
    if y.ndim!=1 or any(v.shape!=y.shape or not np.all(np.isfinite(v)) for v in (x1,x2,y,sigma)):raise ValueError('Invalid FIT_3 vectors')
    sums=np.zeros(9,'f8');weights=[]
    for a,b,value,error in zip(x1,x2,y,sigma):
        a,b,value,error=map(float,(a,b,value,error));weight=1. if mode==0 or mode<0 and value==0 else (1/abs(value) if mode<0 else (1/(error*error) if error>0 else 0.));weights.append(weight)
        terms=(value*weight,a*value*weight,b*value*weight,weight,a*a*weight,b*b*weight,a*weight,b*weight,a*b*weight)
        for i,term in enumerate(terms):sums[i]+=term
    s1,s2,s3,s11,s22,s33,s12,s13,s23=sums
    c11=s22*s33-s23*s23;c12=s13*s23-s12*s33;c13=s12*s23-s13*s22;c22=s13*s13-s11*s33;c23=s11*s23-s13*s12;c33=s11*s22-s12*s12
    det=s11*c11+s12*c12+s13*c13
    if abs(det)<float(F(1e-20)):return dict(ier=1,state='source_singular_matrix',coefficients=None,model=None,undefined_outputs=True)
    reciprocal=1./det;inverse=np.array([[c11*reciprocal,c12*reciprocal,c13*reciprocal],[c12*reciprocal,-c22*reciprocal,-c23*reciprocal],[c13*reciprocal,-c23*reciprocal,c33*reciprocal]],'f8')
    coefficients=np.array([F(row[0]*s1+row[1]*s2+row[2]*s3) for row in inverse],'f4');model=np.empty(len(y),'f4');total=D(0);variance=np.zeros(3,'f8');cross=np.zeros(3,'f8')
    for i,(a,b,value,weight) in enumerate(zip(x1,x2,y,weights)):
        model[i]=F(F(coefficients[0]+F(coefficients[1]*a))+F(coefficients[2]*b));residual=F(value-model[i]);total+=weight*float(residual)*float(residual)
        basis=[row[0]+row[1]*float(a)+row[2]*float(b) for row in inverse]
        for j,v in enumerate(basis):variance[j]+=weight*v*v
        for j,(first,second) in enumerate(((0,1),(0,2),(1,2))):cross[j]+=weight*basis[first]*basis[second]
    errors=np.array([F(np.sqrt(F(v))) if v>0 else F(-999.9) for v in variance],'f4');correlation=np.zeros(3,'f4')
    for j,(first,second) in enumerate(((0,1),(0,2),(1,2))):
        if variance[first]>0 and variance[second]>0:correlation[j]=F(cross[j]/(np.sqrt(variance[first])*np.sqrt(variance[second])))
    chi=F(F(total)/F(len(y)-3)) if len(y)>3 else F(0)
    return dict(ier=0,state='fitted',coefficients=coefficients,model=model,errors=errors,correlation=correlation,chi_square=chi)

def bias_II_diagnostics(images,integration_raw,*,gain,update_bias=True,update_dark=True,prior_read_rmsc2=None):
    """Finish source numerical bias-II tail under explicit IEEE nontrapping rules.

    READ_RMSC2 is not reset by the source; its non-update branch requires an
    explicit retained value. None keeps it unknown while preserving all other
    defined state/branch calculations. Scalar commit is separate from per-bin
    updates, which already occurred before FIT_3/error returns in the source.
    """
    data=np.asarray(images,'f4');raw=np.asarray(integration_raw);gain=F(gain)
    if not np.isfinite(gain) or gain<=0:raise ValueError('Explicit positive detector gain required')
    if np.any(data<np.iinfo('i2').min) or np.any(data>np.iinfo('i2').max):raise ValueError('EPET source images must be representable as INTEGER*2')
    if prior_read_rmsc2 is not None and not np.isfinite(prior_read_rmsc2):raise ValueError('Retained READ_RMSC2 must be finite or explicitly unknown')
    core=inferred_bias(data,raw,update_bias=update_bias,update_dark=update_dark);result=dict(core=core,state=core['state'],source_ier=core['ier'],source_ier_scope='numerical_phase_only',legacy_diagnostic_IO_performed=False,diagnostic_tail_implemented=True,bias_scalar_committed=False,read_in_updated=False,native_measurements_ready=False,diagnostic_only=True,floating_policy='IEEE_nontrapping_source_arithmetic',unknown_diagnostics=[])
    if core['ier']:return result
    t1,t2=map(F,core['integration_seconds']);first,second=core['first_mean'],core['second_mean'];keep=core['scalar_selection'];count=int(np.count_nonzero(keep));scalar=F(core['bias_scalar_candidate']);bias=F(F(F(t2*first)-F(t1*second))/F(t2-t1));dark=F(F(first-second)/F(t1-t2))
    sum_bias_square=D(0);sum_dark=D(0);sum_dark_square=D(0)
    for b,d in zip(bias[keep],dark[keep]):sum_bias_square+=float(F(b*b));sum_dark+=float(d);sum_dark_square+=float(F(d*d))
    bias_var=F((sum_bias_square-D(count)*D(scalar)*D(scalar))/D(count-1)) if count>1 else F(-999.9);dark_mean=F(sum_dark/F(count)) if count else F(0);dark_var=F((sum_dark_square-D(count)*D(dark_mean)*D(dark_mean))/D(count-1)) if count>1 else None
    result.update(bias_scalar_candidate=scalar,bias_variance=bias_var,dark_mean=dark_mean,dark_variance=dark_var,selected_channels=count)
    times=F(F(.001)*F(F(F(raw.astype('f4'))*F(.01))*F(1000)));means=(first,second);mean_vars=[]
    for time,mean,n in zip((t1,t2),means,core['integration_counts']):
        square=np.zeros(data.shape[1],'f4')
        for row,observed in zip(data,times):
            if abs(F(observed-time))<F(.005):square=F(square+F(row*row))
        if n>1:square=F(F(square-F(F(F(n)*mean)*mean))/F(n-1))
        mean_vars.append(D(sum(map(float,square))/D(len(square))))
    positions=np.arange(1,data.shape[1]+1,dtype='f4')[keep];squares=F(positions*positions);fits=[]
    for mean in means:
        fit=fit_three(positions,squares,mean[keep]) if count else None;fits.append(fit)
        if fit is not None and fit['ier']:
            result.update(source_ier=30+fit['ier'],state='source_FIT_3_error_before_scalar_commit',fits=fits);return result
    sum11=sum12=sum22=D(0);dark_rmsc=D(0)
    if count:
        for one,two,pred1,pred2 in zip(first[keep],second[keep],fits[0]['model'],fits[1]['model']):
            r1=F(one-pred1);r2=F(two-pred2);sq1=F(r1*r1);sq2=F(r2*r2);sum11+=D(sq1);sum12+=D(F(r1*r2));sum22+=D(sq2);dark_rmsc=dark_rmsc+D(sq1)-D(2)*D(r1)*D(r2)+D(sq2)
    dt=F(t2-t1);n1,n2=map(F,core['integration_counts']);mv1,mv2=mean_vars
    with np.errstate(all='ignore'):
        cross=F(sum12/np.sqrt(sum11*sum22));var_mea=(D(t2)*D(t2)*sum11-D(2)*D(t1)*D(t2)*sum12+D(t1)*D(t1)*sum22)/D(F(F(F(count-3)*abs(dt))*abs(dt)));var_mea2=(mv1*D(t2)*D(t2)+mv2*D(t1)*D(t1))/D(F(abs(dt)*abs(dt)))
        term12=D(F(dt*dt))*var_mea2/D(F(F(t2*t2)+F(t1*t1)));term22=D(F(F(F(F(dark_mean*t1)*t2)*F(t2+t1))/F(gain*F(F(t2*t2)+F(t1*t1)))))
        term1=D(F(dt*dt))*var_mea/D(F(F(F(t2*t2)/n1)+F(F(t1*t1)/n2)));term2=D(F(F(F(F(dark_mean*t1)*t2)*F(F(t2/n1)+F(t1/n2)))/F(gain*F(F(F(t2*t2)/n1)+F(F(t1*t1)/n2)))))
        read_rmsc=np.sqrt(term1-term2) if term1>term2 else D(0);read_rmsc2=np.sqrt(term12-term22) if term12>term22 else (None if prior_read_rmsc2 is None else D(prior_read_rmsc2));read_rms=D(gain)*read_rmsc;read_rms2=None if read_rmsc2 is None else D(gain)*read_rmsc2;dark_rmsc=np.sqrt(dark_rmsc)/D(F(F(np.sqrt(F(count-3)))*abs(dt)));read_counts=F(np.sqrt(bias_var)) if bias_var>=0 else F(-999.9);eread=F(gain*read_counts) if bias_var>=0 else F(-999.9);read_in=F(np.sqrt(bias_var))
    if read_rmsc2 is None:result['unknown_diagnostics']=['READ_RMSC2','READ_RMS2']
    diagnostics=dict(cross=cross,var_mea=var_mea,var_mea2=var_mea2,term1=term1,term2=term2,term12=term12,term22=term22,sum11=sum11,sum12=sum12,sum22=sum22,read_rmsc=read_rmsc,read_rmsc2=read_rmsc2,read_rms=read_rms,read_rms2=read_rms2,dark_rmsc=dark_rmsc,read_counts=read_counts,eread=eread)
    result.update(state='source_numerical_tail_complete',fits=fits,diagnostics=diagnostics,finite_defined_diagnostics=all(np.isfinite(v) for v in diagnostics.values() if v is not None),bias_scalar_committed=bool(update_bias),bias_scalar_value=scalar if update_bias else None,read_in_updated=True,read_in_value=read_in,read_rmsc2_retained_without_update=bool(not term12>term22))
    return result

def apply_bias_II(state,images,integration_raw,*,gain,update_bias=True,update_dark=True):
    """New adapter preserving partial source state commits across diagnostic errors."""
    result=bias_II_diagnostics(images,integration_raw,gain=gain,update_bias=update_bias,update_dark=update_dark,prior_read_rmsc2=state.get('read_rmsc2'));updated=copy.deepcopy(state);core=result['core']
    if core['bias_update'] is not None:updated['bias']=core['bias_update'].copy()
    if core['dark_update'] is not None:updated['dark']=core['dark_update'].copy()
    if result['bias_scalar_committed']:updated['bias_scalar']=result['bias_scalar_value']
    if result['read_in_updated']:updated['read_in']=result['read_in_value']
    if result.get('diagnostics',{}).get('read_rmsc2') is not None:updated['read_rmsc2']=result['diagnostics']['read_rmsc2']
    return dict(state=updated,result=result,native_measurements_ready=False,diagnostic_only=True)
