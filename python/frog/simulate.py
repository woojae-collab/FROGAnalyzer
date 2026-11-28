"""Test pulses and simulated FROG traces."""
import numpy as np
from .core import ft, ift, time_axis, freq_axis, FrogModel, C_NM_FS
from .analysis import shift_field


def make_pulse(N, dt, fwhm_tl=30.0, shape="gauss", gdd=0.0, tod=0.0, fod=0.0,
               spm=0.0, double_amp=0.0, double_sep=0.0, double_phase=0.0):
    """Complex envelope E(t) on the centered grid.

    fwhm_tl : transform-limited intensity FWHM (fs)
    shape   : 'gauss' or 'sech2' (shape of the transform-limited pulse)
    gdd, tod, fod : spectral phase coefficients (fs^2, fs^3, fs^4);
                    positive GDD = up-chirp
    spm     : peak nonlinear phase (rad) of self-phase modulation, applied
              after the spectral phase
    double_amp, double_sep, double_phase : a replica  a E(t - sep) exp(i phase)
    """
    t = time_axis(N, dt)
    f = freq_axis(N, dt)
    if shape == "sech2":
        E = 1.0 / np.cosh(t * (2 * np.arccosh(np.sqrt(2.0)) / fwhm_tl)) + 0j
    else:
        E = np.exp(-2 * np.log(2) * (t / fwhm_tl) ** 2) + 0j
    w = 2 * np.pi * f
    phi = gdd / 2 * w ** 2 + tod / 6 * w ** 3 + fod / 24 * w ** 4
    E = ift(ft(E) * np.exp(-1j * phi))
    if spm != 0:
        I = np.abs(E) ** 2
        E = E * np.exp(-1j * spm * I / I.max())
    if double_amp != 0:
        E = E + double_amp * np.exp(1j * double_phase) * shift_field(E, dt, double_sep)
    return E / np.max(np.abs(E))


def simulate_trace(E, dt, geom, tau=None, Eref=None, noise_add=0.0,
                   noise_mult=0.0, rng=None):
    """Trace of E (peak 1) with additive Gaussian noise (rms noise_add, in
    units of the peak) and signal-dependent noise (rms noise_mult * sqrt(T))."""
    rng = np.random.default_rng() if rng is None else rng
    N = E.size
    if tau is None:
        tau = time_axis(N, dt)
    T = FrogModel(N, dt, tau, geom, Eref).trace(E)
    T = T / T.max()
    if noise_mult > 0:
        T = T + noise_mult * np.sqrt(np.maximum(T, 0)) * rng.standard_normal(T.shape)
    if noise_add > 0:
        T = T + noise_add * rng.standard_normal(T.shape)
    return T, np.asarray(tau, dtype=float)


def trace_to_wavelength(T, fg, n_wl=512, level=1e-4):
    """Turn a grid trace (per unit frequency) into what a spectrometer
    records: intensity per unit wavelength on an equidistant wavelength axis
    covering the part of the trace above level. Returns (wl_nm, I[m, k])."""
    marg = T.sum(axis=0)
    idx = np.nonzero(marg >= level * marg.max())[0]
    f_lo, f_hi = fg[max(idx[0] - 2, 0)], fg[min(idx[-1] + 2, fg.size - 1)]
    f_lo = max(f_lo, fg[fg > 0][0])
    wl = np.linspace(C_NM_FS / f_hi, C_NM_FS / f_lo, n_wl)
    fq = np.clip(C_NM_FS / wl, fg[0], fg[-1])
    out = np.empty((T.shape[0], n_wl))
    for m in range(T.shape[0]):
        out[m] = np.interp(fq, fg, T[m]) * C_NM_FS / wl ** 2
    return wl, out / out.max()
