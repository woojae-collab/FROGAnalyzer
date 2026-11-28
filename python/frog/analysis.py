"""Pulse parameters from a retrieved field, and comparison of two fields."""
import numpy as np
from .core import ft, ift, time_axis, freq_axis, C_NM_FS


def fwhm(x, y):
    """Full width at half maximum from the outermost half-maximum crossings
    (linear interpolation). Returns nan if the curve does not drop below
    half maximum on both sides."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if y.size < 3 or not np.all(np.isfinite(y)):
        return np.nan
    h = 0.5 * np.max(y)
    if h <= 0:
        return np.nan
    above = np.nonzero(y >= h)[0]
    i1, i2 = above[0], above[-1]
    if i1 == 0 or i2 == y.size - 1:
        return np.nan
    xl = x[i1 - 1] + (h - y[i1 - 1]) * (x[i1] - x[i1 - 1]) / (y[i1] - y[i1 - 1])
    xr = x[i2] + (h - y[i2]) * (x[i2 + 1] - x[i2]) / (y[i2 + 1] - y[i2])
    return abs(xr - xl)


def shift_field(E, dt, t0):
    """E(t - t0) by the Fourier shift theorem (circular)."""
    f = freq_axis(E.size, dt)
    return ift(ft(E) * np.exp(-2j * np.pi * f * t0))


def time_reverse(E):
    """The SHG-FROG twin E*(-t) on the centered grid."""
    N = E.size
    idx = (N - np.arange(N)) % N if N % 2 == 0 else np.arange(N)[::-1]
    # centered grid: t_n = (n - N/2) dt  ->  -t_n is sample (N - n) mod N
    return np.conj(E[idx])


def normalize_field(E, dt, center=True):
    """Remove the trivial ambiguities for display: intensity centroid at
    t = 0 (if center), zero phase at the intensity peak, peak |E| = 1."""
    E = np.asarray(E, dtype=complex)
    I = np.abs(E) ** 2
    t = time_axis(E.size, dt)
    if center and I.sum() > 0:
        # circular centroid, robust against wrap-around
        ang = 2 * np.pi * t / (E.size * dt)
        z = np.sum(I * np.exp(1j * ang))
        t0 = np.angle(z) * E.size * dt / (2 * np.pi)
        E = shift_field(E, dt, -t0)
        I = np.abs(E) ** 2
    k = int(np.argmax(I))
    if I[k] > 0:
        E = E * np.exp(-1j * np.angle(E[k])) / np.sqrt(I[k])
    return E


def pulse_parameters(E, dt, f0, thr=0.01, order=4):
    """Characteristic numbers of the pulse E(t) (envelope on carrier f0, 1/fs).

    Returns a dict with temporal / spectral FWHM, time-bandwidth product,
    transform-limited duration, center wavelength and the polynomial
    coefficients of the spectral phase (GDD fs^2, TOD fs^3, FOD fs^4)."""
    E = np.asarray(E, dtype=complex)
    N = E.size
    t = time_axis(N, dt)
    f = freq_axis(N, dt)
    It = np.abs(E) ** 2
    Ef = ft(E)
    Sf = np.abs(Ef) ** 2
    out = {}
    out["fwhm_t"] = fwhm(t, It)
    out["fwhm_f"] = fwhm(f, Sf)                       # 1/fs
    out["tbp"] = out["fwhm_t"] * out["fwhm_f"]
    Etl = ift(np.abs(Ef))
    out["fwhm_tl"] = fwhm(t, np.abs(Etl) ** 2)
    fc = np.sum(f * Sf) / np.sum(Sf)                  # centroid offset from f0
    out["f_center"] = f0 + fc
    out["wl_center"] = C_NM_FS / (f0 + fc) if f0 + fc > 0 else np.nan
    kpk = int(np.argmax(Sf))
    out["wl_peak"] = C_NM_FS / (f0 + f[kpk]) if f0 + f[kpk] > 0 else np.nan
    # spectral width in nm from the half-maximum crossings
    h = 0.5 * Sf.max()
    above = np.nonzero(Sf >= h)[0]
    out["fwhm_wl"] = np.nan
    if above[0] > 0 and above[-1] < N - 1:
        i1, i2 = above[0], above[-1]
        fl = f[i1 - 1] + (h - Sf[i1 - 1]) * (f[i1] - f[i1 - 1]) / (Sf[i1] - Sf[i1 - 1])
        fr = f[i2] + (h - Sf[i2]) * (f[i2 + 1] - f[i2]) / (Sf[i2 + 1] - Sf[i2])
        if f0 + fl > 0:
            out["fwhm_wl"] = C_NM_FS / (f0 + fl) - C_NM_FS / (f0 + fr)
    # spectral phase (Trebino sign) and its polynomial expansion around fc
    phi = spectral_phase(Ef, Sf)
    w = 2 * np.pi * (f - fc)                          # rad/fs
    m = Sf >= thr * Sf.max()
    coef = np.full(order + 1, np.nan)
    if np.count_nonzero(m) > order + 1:
        # weighted least squares, weights = spectral amplitude
        wt = np.sqrt(Sf[m])
        wn = w[m] / np.max(np.abs(w[m]))              # scaled for conditioning
        V = np.vander(wn, order + 1, increasing=True)
        c, *_ = np.linalg.lstsq(V * wt[:, None], phi[m] * wt, rcond=None)
        coef = c / np.max(np.abs(w[m])) ** np.arange(order + 1)
    fact = np.array([1.0, 1.0, 2.0, 6.0, 24.0, 120.0])[: order + 1]
    d = coef * fact                                   # derivatives at fc
    out["gd"] = d[1] if order >= 1 else np.nan
    out["gdd"] = d[2] if order >= 2 else np.nan
    out["tod"] = d[3] if order >= 3 else np.nan
    out["fod"] = d[4] if order >= 4 else np.nan
    out["phase_coef"] = coef
    return out


def spectral_phase(Ef, Sf=None, thr=1e-4):
    """Unwrapped spectral phase -arg(E~), unwrapped outward from the peak and
    set to zero at the spectral peak."""
    if Sf is None:
        Sf = np.abs(Ef) ** 2
    return _unwrap_from_peak(-np.angle(Ef), Sf)


def temporal_phase(E):
    """Unwrapped temporal phase -arg(E), zero at the intensity peak."""
    return _unwrap_from_peak(-np.angle(E), np.abs(E) ** 2)


def _unwrap_from_peak(p, w):
    k = int(np.argmax(w))
    out = np.empty_like(p)
    out[k:] = np.unwrap(p[k:])
    out[: k + 1] = np.unwrap(p[k::-1])[::-1]
    return out - out[k]


def field_error(E, Etrue, dt, allow_reversal=False):
    """Smallest relative rms difference between E and Etrue over the trivial
    ambiguities (complex scale, time shift and, if allowed, time reversal).
    Returns (error, aligned field)."""
    cands = [np.asarray(E, dtype=complex)]
    if allow_reversal:
        cands.append(time_reverse(cands[0]))
    N = Etrue.size
    f = freq_axis(N, dt)
    Ft = ft(Etrue)
    best = (np.inf, None)
    for Ec in cands:
        Fc = ft(Ec)
        cc = np.fft.ifft(np.fft.ifftshift(Ft * np.conj(Fc)))   # cross-correlation
        k0 = int(np.argmax(np.abs(cc)))
        t0 = (k0 if k0 < N // 2 else k0 - N) * dt

        def ov(tt):
            return -abs(np.sum(Ft * np.conj(Fc * np.exp(-2j * np.pi * f * tt))))
        # golden-section refinement of the shift within one sample
        a, b = t0 - dt, t0 + dt
        gr = (np.sqrt(5) - 1) / 2
        c, d = b - gr * (b - a), a + gr * (b - a)
        for _ in range(60):
            if ov(c) < ov(d):
                b = d
            else:
                a = c
            c, d = b - gr * (b - a), a + gr * (b - a)
        ts = 0.5 * (a + b)
        Es = ift(Fc * np.exp(-2j * np.pi * f * ts))
        s = np.vdot(Es, Etrue) / np.vdot(Es, Es)
        Ea = s * Es
        err = np.linalg.norm(Ea - Etrue) / np.linalg.norm(Etrue)
        if err < best[0]:
            best = (float(err), Ea)
    return best
