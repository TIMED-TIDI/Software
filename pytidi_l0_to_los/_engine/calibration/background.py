"""D005 background selection, numerical kernels and status bits; no product writer."""
import numpy as np
from tidi_tl0_reader import iter_records,_decode_science_state,_decode_science_data,TL0FormatError
from .numerics import source_solve,source_inverse

F=np.float32

def candidates(path):
    """Track wheel history through every packet0, then select source backgrounds."""
    old=(0,0); previous_error=False; rows=[]
    for record in iter_records(path):
        if record.record_type!=0: continue
        if len(record.data)<17: raise TL0FormatError('Truncated packet0 header')
        data=record.data; state=_decode_science_state(int.from_bytes(data[:3],'big')); wheels=(state['fw1_position'],state['fw2_position'])
        status=(4 if wheels!=old else 0)+(8 if previous_error else 0); old=wheels; previous_error=state['filter_wheel_error']
        scan=int.from_bytes(data[3:5],'big'); integration=int.from_bytes(data[15:17],'big')
        valid=10010<=scan<=29999 or 34001<=scan<=34909 or 34941<=scan<=39999
        if not valid or integration<=0 or any(state[f'shutter{i}_open'] for i in range(1,5)): continue
        if record.length!=475: raise TL0FormatError('Unsupported background spectral layout')
        packet=_decode_science_data(data); gain=packet['binning_table_id']%10
        count=packet['counts'].astype('i4')+1; mismatch=np.flatnonzero(packet['gain']+1!=gain)
        if len(mismatch): count[mismatch[0]:]=-1  # C fills unassigned int16 bytes with 0xff.
        saturated=int(np.count_nonzero(count[:6]>4090))>=3
        packet.update(file_offset=record.offset,gps_seconds=int.from_bytes(record.time_code[:4],'big'),centisecond=record.time_code[4],engineering_counts=count,source_status_without_shutter=status+(2 if saturated else 0),saturated_background=saturated)
        rows.append(packet)
    return rows

def cubic(x,y):
    """FIT_CUBIC mode0, REAL*4 iterative coefficients and double normal equations."""
    x=np.asarray(x,'f4'); y=np.asarray(y,'f4'); n=len(y); a=np.zeros(4,'f4')
    if x.shape!=y.shape or n<5 or not np.all(np.isfinite(y)): raise ValueError('Unsafe or invalid cubic input (source chi-square needs >4 points)')
    if n>300: return a,np.zeros(n,'f4'),1
    xd=x.astype('f8'); basis=np.column_stack((np.ones(n),xd,xd*xd,xd*xd*xd)); previous=None
    gram=np.cumsum(basis[:,:,None]*basis[:,None,:],axis=0)[-1]
    for iteration in range(25):
        residual=y.astype('f8')-a[0]-xd*(a[1]+xd*(a[2]+xd*a[3]))
        rhs=np.cumsum(basis*residual[:,None],axis=0)[-1]
        try: delta=source_solve(gram,rhs,refine=True)
        except np.linalg.LinAlgError: return np.zeros(4,'f4'),np.zeros(n,'f4'),301
        a=F(a.astype('f8')+delta); model=a[0]+a[1]*xd+a[2]*xd*xd+a[3]*xd*xd*xd
        square=(y.astype('f8')-model)**2; chi=F(F(np.cumsum(square)[-1])/F(n-4))
        if chi<F(1e-8) or previous is not None and abs(F(F(chi-previous)/chi))<F(1e-4): return a,F(model),0
        previous=chi
    return a,F(model),2

def evaluate(counts,kernel,mean,base_status=0,saturated=False):
    """Two source cubic passes, D005 shutter test and float32 SHP projection."""
    y=np.asarray(counts,'f4'); kernel=np.asarray(kernel,'f4'); mean=np.asarray(mean,'f4')
    if y.shape!=(255,) or kernel.ndim!=2 or kernel.shape[0]!=255 or mean.shape!=(255,): raise ValueError('Invalid background/SHP dimensions')
    x=np.arange(255,dtype='f4'); good=np.ones(255,bool); a,fit,error=cubic(x,y)
    selection=np.ones(255,bool) if error else F(y-fit)<F(F(.07)*fit)
    cr_count=256 if error else int(np.count_nonzero(~selection))
    if selection.any():
        a,fit_selected,error=cubic(x[selection],y[selection])
        if error: cr_count=256
        else:
            fit=F(a[0]+F(x*F(a[1]+F(x*F(a[2]+F(x*a[3]))))))
            good=~(F(y-fit)>F(F(.07)*fit)); cr_count=int(np.count_nonzero(~good))
    shutter=False
    if not saturated:
        # Keep the inherited 110..132 count > (131-110) asymmetry.
        shutter=any(np.count_nonzero(F(y[start:stop+1]-fit[start:stop+1])>10)>threshold for start,stop,threshold in [(23,47,24),(60,84,24),(110,132,21),(153,203,50)])
    status=int(base_status)+(16 if shutter else 0); coefficients=np.ones(kernel.shape[1],'f4')
    if error==0:
        weighted=F(kernel*good[:,None]); gram=np.cumsum(F(weighted[:,:,None]*kernel[:,None,:]),axis=0,dtype='f4')[-1]
        try:
            inverse=F(source_inverse(gram)); projection=np.cumsum(F(inverse[:,:,None]*weighted.T[None,:,:]),axis=1,dtype='f4')[:,-1,:]
            coefficients=np.cumsum(F(projection*F(y-mean)[None,:]),axis=1,dtype='f4')[:,-1]
        except np.linalg.LinAlgError: cr_count=255
    return dict(coefficients=coefficients,cr_count=cr_count,p_status=status,cubic_status=error,good_channels=good,shutter_test=shutter)
