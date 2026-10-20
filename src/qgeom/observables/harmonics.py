"""Declared Fourier convention to real harmonics, without physical model imports."""
import numpy as np


def extract_harmonics(amplitude,time_convention='exp(-iwt)',omega=None):
    value=np.asarray(amplitude,dtype=complex)
    if not np.isfinite(value).all(): raise ValueError('Nonfinite complex amplitude')
    if time_convention not in ('exp(-iwt)','exp(+iwt)'): raise ValueError('Declare the time convention')
    result=dict(cosine=value.real,sine=value.imag if time_convention=='exp(-iwt)' else -value.imag)
    if omega is not None:
        frequency=np.asarray(omega,dtype=float)
        if not np.isfinite(frequency).all() or np.any(frequency==0): raise ValueError('Cannot normalize by zero/nonfinite frequency')
        result.update(cosine_div_omega=result['cosine']/frequency,sine_div_omega=result['sine']/frequency)
    return result


def reconstruct_harmonic(amplitude,phase,time_convention='exp(-iwt)'):
    parts=extract_harmonics(amplitude,time_convention)
    return parts['cosine']*np.cos(phase)+parts['sine']*np.sin(phase)
