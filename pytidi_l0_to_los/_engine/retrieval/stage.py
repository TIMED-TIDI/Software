"""Native-record adapter, supplied calibration stage and row-preserving writer."""
import json
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from tidi_geometry import read_pos, attitude_and_state, GeometryInputError
from postprocessing.track import ascending_node_deg, spacecraft_phase_deg
from postprocessing.stage import generate_pstatus, postprocess, TELESCOPES


def preliminary(records, pos_path):
    """Adapt native records without reconstructing metadata from quality reasons."""
    records=tuple(records); pos=read_pos(pos_path); node=ascending_node_deg(pos_path); phases={}
    for r in records:
        key=(r.gps_seconds,r.centisecond)
        if key in phases: continue
        try:
            _,position,velocity,*_=attitude_and_state(pos,*key)
            phases[key]=spacecraft_phase_deg(position,velocity,node)
        except (GeometryInputError,ValueError): phases[key]=np.nan
    value=lambda name,dtype=None: np.asarray([getattr(r,name) for r in records],dtype=dtype)
    wind=value('wind_ms',float); wind=np.where(np.isfinite(wind),wind,-9999.)
    source_data_ok=np.asarray([r.source_data_ok for r in records],dtype='S1')
    if not np.isin(source_data_ok,[b'T',b'F',b'U']).all(): raise ValueError('invalid source data_ok')
    if any(r.source_data_ok=='T' and not r.native_quality_known for r in records): raise ValueError('unknown native quality cannot be good')
    raw=dict(time=value('gps_seconds',np.int32),ms_time=value('centisecond',np.int32)*10,tel_id=value('telescope',np.int32),
             fw_config=np.asarray([r.fwc if r.fwc is not None else -1 for r in records],np.int32),
             ut_date=np.asarray([r.utc_date.year*1000+r.utc_date.timetuple().tm_yday for r in records],np.int32),
             b=value('brightness_r',float),tp_sza=value('tp_sza_deg',float),
             shut_position=np.asarray(['O' if r.shutter_open else 'C' for r in records],dtype='S1'),
             p_status=value('quality_bits',np.int32),s=wind,
             zero_wind=np.asarray([r.corrections['zero_wind'] if r.corrections is not None else np.nan for r in records]),
             sc_track=np.asarray([phases[r.gps_seconds,r.centisecond] for r in records]),
             packet_index=value('packet_index',np.int32),table_id=value('scan_table_id',np.int32),bin_table_id=value('bin_table_id',np.int32),
             int_period=value('integration_s',float),var_s=value('wind_variance',float),snr=value('snr',float),
             t_doppler=value('t_doppler_k',float),t_rot=value('t_rot_k',float),fit_error=value('fit_error',np.int32),
             tp_alt=np.asarray([r.geometry['tp_alt'] if r.geometry is not None else np.nan for r in records]),
             independent_valid=value('valid',bool),supported=value('supported',bool),science_data_ok=value('science_data_ok',bool),
             data_ok=source_data_ok,data_ok_known=source_data_ok!=b'U',native_quality_known=value('native_quality_known',bool),
             flight_dir=value('flight_direction','S1'),
             independent_reasons=np.asarray([json.dumps(r.quality_reasons) for r in records]),
             unavailable_checks=np.asarray([json.dumps(r.unavailable_checks) for r in records]))
    diagnostic=lambda name,default=np.nan: np.asarray([(getattr(r,'fit_diagnostics',None) or {}).get(name,default) for r in records])
    geometry=lambda name: np.asarray([r.geometry.get(name,np.nan) if r.geometry is not None else np.nan for r in records])
    raw.update(fw1_position=np.asarray([getattr(r,'fw1_position',-1) for r in records],np.int32),
               fw2_position=np.asarray([getattr(r,'fw2_position',-1) for r in records],np.int32),
               los_direction=geometry('los_direction'),sc_vlos=geometry('sc_vlos'),earth_rot=geometry('earth_rot'),
               temp_drift=np.asarray([r.corrections.get('temp_drift',np.nan) if r.corrections is not None else np.nan for r in records]),
               back=diagnostic('background'),chi_square=diagnostic('chi_square'),fit_niters=diagnostic('iterations',0).astype(np.int32),
               var_b=diagnostic('var_brightness'),var_t_doppler=diagnostic('var_t_doppler'),var_t_rot=diagnostic('var_t_rot'),var_back=diagnostic('var_background'),
               fit_usable_bins=diagnostic('usable_bins',-1).astype(np.int32),fit_exception=np.asarray([getattr(r,'fit_exception','') for r in records]))
    if len({(int(t),int(ms),int(tel)) for t,ms,tel in zip(raw['time'],raw['ms_time'],raw['tel_id'])})!=len(records): raise ValueError('duplicate record key')
    return raw


def final_product(raw, coefficients):
    """Preserve every row, with independent availability separate from source bits."""
    brightness=generate_pstatus(raw); n=len(raw['time'])
    keys={(int(d),int(t),int(f)) for d,t,f in zip(coefficients['date'],coefficients['tele'],coefficients['fwc'])}
    matched=np.array([(int(d),TELESCOPES.index(int(t))+1,int(f)) in keys if int(t) in TELESCOPES else False for d,t,f in zip(raw['ut_date'],raw['tel_id'],raw['fw_config'])])
    missing=np.asarray(raw['s'])==-9999.
    inputs_finite=np.isfinite(raw['sc_track']) & np.isfinite(raw['zero_wind']) & np.isfinite(raw['s'])
    eligible=~matched | missing | inputs_finite
    subset={name:np.asarray(values)[eligible] for name,values in raw.items()}
    result=postprocess(subset,coefficients,pstatus=brightness['p_status'][eligible])
    final={name:np.asarray(values).copy() for name,values in raw.items()}
    final['raw_s']=np.asarray(raw['s']).copy(); final['initial_p_status']=np.asarray(raw['p_status']).copy()
    final['brightness_p_status']=brightness['p_status']; final['brightness_branch']=brightness['brightness_branch']
    final.update(s=np.full(n,np.nan),p_status=brightness['p_status'].copy(),zero_wind=np.full(n,np.nan),zero_corr=np.full(n,-9999.),
                 branch=np.full(n,'correction_inputs_unavailable',dtype='<U32'),coefficient_index=np.full(n,-1,np.int32))
    for name in ('s','p_status','zero_wind','zero_corr','branch','coefficient_index'): final[name][eligible]=result[name]
    final['coefficient_matched']=matched; final['correction_inputs_finite']=inputs_finite
    final['final_status_available']=eligible
    final['final_wind_available']=eligible & np.isfinite(final['s']) & (final['s']>-9000)
    final['final_status_good']=eligible & (final['p_status']==0) & final['final_wind_available']
    final['independent_final_good']=final['final_status_good'] & raw['independent_valid']
    final['source_quality_available']=eligible & (raw['data_ok_known'] | ~final['final_status_good'])
    final['source_final_good']=final['final_status_good'] & (raw['data_ok']==b'T')
    final['brightness_inputs_finite']=np.isfinite(raw['b']) & np.isfinite(raw['tp_sza'])
    return final


def write_product(path, fields, stage):
    """Write a development NetCDF product; no official file or schema claim."""
    lengths={len(np.asarray(v)) for v in fields.values()}
    if len(lengths)!=1: raise ValueError('row lengths differ')
    path=Path(path)
    with netcdf_file(path,'w',version=2) as ds:
        ds.createDimension('record',lengths.pop()); ds.schema_version='tidi-python-v2-development-1'
        ds.processing_stage=stage; ds.reference_policy='No official LOS/TMP inputs; supplied calibration and POS phase'
        ds.data_ok_definition='T: known native science and telescope overcurrent checks pass; F: decoded science error or overcurrent; U: engineering unavailable or outside timing safeguards'
        ds.engineering_definition='3519AC InstParam; tmReader source collection timing and native ram direction'
        ds.sc_track_definition='Wrapped POS orbital phase in degrees; cumulative orbit metadata not supplied'
        for name,values in fields.items():
            a=np.asarray(values)
            if a.ndim!=1: raise ValueError(f'{name} is not a row vector')
            if a.dtype.kind in 'SU':
                if a.dtype.kind=='S' and a.dtype.itemsize==1: variable=ds.createVariable(name,'c',('record',)); variable[:]=a
                else:
                    encoded=[str(v).encode('utf-8') for v in a];width=max(1,max(map(len,encoded),default=1))
                    dim=name+'_strlen';ds.createDimension(dim,width);variable=ds.createVariable(name,'c',('record',dim))
                    chars=np.full((len(a),width),b' ',dtype='S1')
                    for i,s in enumerate(encoded): chars[i,:len(s)]=np.frombuffer(s,dtype='S1')
                    variable[:]=chars
            else:
                code='b' if a.dtype.kind=='b' else 'i' if a.dtype.kind in 'iu' else 'd'
                variable=ds.createVariable(name,code,('record',));variable[:]=a
            units={'time':'seconds since 1980-01-06 00:00:00 GPS','ms_time':'milliseconds','s':'m s-1','raw_s':'m s-1',
                   'zero_wind':'m s-1','zero_corr':'m s-1','var_s':'m2 s-2','b':'Rayleigh','tp_sza':'degrees',
                   'sc_track':'degrees','tp_alt':'km','int_period':'seconds','t_doppler':'K','t_rot':'K',
                   'fw1_position':'1-8','fw2_position':'1-8','los_direction':'degrees','sc_vlos':'m s-1','earth_rot':'m s-1','temp_drift':'m s-1',
                   'back':'Rayleigh cm','var_back':'Rayleigh2 cm2','var_b':'Rayleigh2','var_t_doppler':'K2','var_t_rot':'K2','chi_square':'unitless','fit_niters':'unitless'}
            if name in units: variable.units=units[name]
    return path


def read_product(path):
    with netcdf_file(path,mmap=False) as ds:
        result={}
        for name,v in ds.variables.items():
            a=v[:].copy()
            result[name]=np.asarray([r.tobytes().decode('utf-8').rstrip() for r in a]) if a.ndim==2 and a.dtype.kind=='S' else a
    return result
