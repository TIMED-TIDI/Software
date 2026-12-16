"""Spacecraft orbital phase from POS state and TLE ascending-node longitude.

Fortran GET_TRACK_ANGLE adds whole revolutions for its cumulative track angle.
Only this phase is needed in the correction's sine/cosine; no official LOS or
external orbit-number file is used here.
"""
import numpy as np
from scipy.io import netcdf_file


def ascending_node_deg(pos_path):
    with netcdf_file(pos_path, mmap=False) as ds:
        lines = np.asarray(ds.variables['ELEMENT_SET'][:]).reshape(-1, 2, 69)
        if len(lines) != 1: raise ValueError('multiple POS element sets require explicit time selection')
        return float(lines[0, 1].tobytes().decode('ascii')[17:25])


def spacecraft_phase_deg(position, velocity, ascending_node):
    position, velocity = np.asarray(position, float), np.asarray(velocity, float)
    if position.shape != (3,) or velocity.shape != (3,): raise ValueError('state vectors must have three components')
    momentum = np.cross(position, velocity)
    radius, h = np.linalg.norm(position), np.linalg.norm(momentum)
    if not np.all(np.isfinite(np.r_[position, velocity, ascending_node])) or radius == 0 or h == 0: raise ValueError('invalid spacecraft state')
    sineinc = np.sqrt(max(0., 1.-(momentum[2]/h)**2))
    if sineinc == 0: raise ValueError('equatorial orbit phase is undefined by legacy formula')
    ratio = position[2]/radius/sineinc
    angle = np.copysign(90., ratio) if abs(ratio) >= .9999999 else np.degrees(np.arcsin(ratio))
    delta = (np.degrees(np.arctan2(position[1], position[0]))-ascending_node+720.) % 360.
    if 90. < delta <= 270.: angle = 180.-angle
    elif 270. < delta <= 360.: angle = 360.+angle
    return float(angle % 360.)
