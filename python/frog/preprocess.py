"""From a measured trace (delay x wavelength) to the retrieval grid."""
import numpy as np
from .core import C_NM_FS, time_axis, freq_axis


def subtract_background(I, mode="edge", n_edge=3, value=0.0):
    """Background subtraction on a raw trace I[m, k] (delay x wavelength).

    'none'     : nothing
    'constant' : subtract a number (value)
    'edge'     : per-wavelength background = mean of the first and last
                 n_edge delays (dark spectrum, stray light of the single beams)
    'corner'   : one number = mean of the four corners (n_edge x 5 % of pixels)
    """
    I = np.array(I, dtype=float)
    if mode == "none":
        return I
    if mode == "constant":
        return I - value
    if mode == "edge":
        n = max(1, min(int(n_edge), I.shape[0] // 2))
        bg = 0.5 * (I[:n].mean(axis=0) + I[-n:].mean(axis=0))
        return I - bg[None, :]
    if mode == "corner":
        n = max(1, min(int(n_edge), I.shape[0] // 2))
        k = max(1, int(round(0.05 * I.shape[1])))
        bg = np.mean([I[:n, :k].mean(), I[:n, -k:].mean(),
                      I[-n:, :k].mean(), I[-n:, -k:].mean()])
        return I - bg
    raise ValueError(mode)


def to_frequency(wl, I, jacobian=True):
    """Wavelength axis (nm) -> frequency axis (1/fs), ascending. With
    jacobian the intensity per unit wavelength becomes intensity per unit
    frequency (I_f = I_lambda * lambda^2 / c)."""
    wl = np.asarray(wl, dtype=float)
    I = np.asarray(I, dtype=float)
    f = C_NM_FS / wl
    if jacobian:
        I = I * (wl ** 2 / C_NM_FS)[None, :]
    order = np.argsort(f)
    return f[order], I[:, order]


def trace_for_export(fG, T, use_wl):
    """Trace on the retrieval grid for "Export results" (T: delays x
    frequencies, fG ascending in 1/fs). Frequency: x = signal frequency
    (THz), intensity per unit frequency as on the grid. Wavelength: x =
    signal wavelength (nm), ascending, and the intensity per unit
    wavelength I_lambda = I_f * c / lambda^2, the inverse of the Jacobian
    applied when a trace is loaded (to_frequency); the wavelength steps
    are then unequal. Returns (x, Tx, note)."""
    fG = np.asarray(fG, dtype=float).ravel()
    T = np.asarray(T, dtype=float)
    if use_wl and np.all(fG > 0):
        wl = C_NM_FS / fG
        Tx = T * (C_NM_FS / wl ** 2)[None, :]
        note = ("first row: delay (fs); first column: signal wavelength "
                "(nm, unequal steps); intensity per unit wavelength on the "
                "retrieval grid")
        return wl[::-1], Tx[:, ::-1], note
    note = ("first row: delay (fs); first column: signal frequency (THz); "
            "intensity per unit frequency on the retrieval grid")
    return 1e3 * fG, T, note


def _extent(x, m, level=0.01):
    """Range of x where the marginal m exceeds level * max."""
    m = np.maximum(m, 0.0)
    idx = np.nonzero(m >= level * m.max())[0]
    return x[idx[0]], x[idx[-1]]


def delay_center(delay, I):
    """Intensity-weighted mean delay of the trace (zero delay of an SHG trace)."""
    m = np.maximum(I.sum(axis=1), 0.0)
    m = np.where(m >= 0.05 * m.max(), m, 0.0)
    return float(np.sum(delay * m) / np.sum(m))


def freq_center(f, I):
    m = np.maximum(I.sum(axis=0), 0.0)
    m = np.where(m >= 0.05 * m.max(), m, 0.0)
    return float(np.sum(f * m) / np.sum(m))


def auto_grid(delay, f, I, N=None, fill=1.0 / 3.0, level=0.01):
    """Time step dt (fs) that fills the delay and the frequency axis of an
    N x N Fourier grid equally. If N is None the smallest power of two is
    chosen for which the trace (above level * max of its marginals) covers
    at most the fraction fill of both axes.
    Returns (N, dt, fill_fraction)."""
    t1, t2 = _extent(delay, I.sum(axis=1), level)
    f1, f2 = _extent(f, I.sum(axis=0), level)
    dtau = max(t2 - t1, 1e-12)
    dfr = max(f2 - f1, 1e-12)
    if N is None:
        N = 64
        while np.sqrt(dtau * dfr / N) > fill and N < 4096:
            N *= 2
    dt = np.sqrt(dtau / (N * dfr))
    return int(N), float(dt), float(np.sqrt(dtau * dfr / N))


RESAMPLE_MODE = "box"


def _resample_axis(x, Y, xq):
    """Resample the columns of Y(x) (axis 1) at xq (equidistant), averaging
    over one cell of xq (area-preserving); zero outside the range of x."""
    x = np.asarray(x, dtype=float)
    xq = np.asarray(xq, dtype=float)
    d = xq[1] - xq[0]
    if RESAMPLE_MODE == "linear":
        out = np.empty((Y.shape[0], xq.size))
        for i in range(Y.shape[0]):
            out[i] = np.interp(xq, x, Y[i], left=0.0, right=0.0)
        return out
    # cumulative trapezoidal integral along axis 1
    C = np.zeros_like(Y)
    C[:, 1:] = np.cumsum(0.5 * (Y[:, 1:] + Y[:, :-1]) * np.diff(x)[None, :], axis=1)
    lo = np.clip(xq - 0.5 * d, x[0], x[-1])
    hi = np.clip(xq + 0.5 * d, x[0], x[-1])
    out = np.empty((Y.shape[0], xq.size))
    for i in range(Y.shape[0]):
        out[i] = (np.interp(hi, x, C[i]) - np.interp(lo, x, C[i])) / d
    return out


def resample_to_grid(delay, f, I, N, dt, f0, tau0=0.0):
    """Trace on the N x N Fourier grid: frequencies f0 + (n - N/2)/(N dt),
    delays (m - N/2) dt after moving tau0 to zero. Zero outside the data."""
    order = np.argsort(delay)
    delay = np.asarray(delay, dtype=float)[order] - tau0
    I = np.asarray(I, dtype=float)[order]
    fg = f0 + freq_axis(N, dt)
    tg = time_axis(N, dt)
    A = _resample_axis(f, I, fg)                 # (M0, N)
    T = _resample_axis(delay, A.T, tg).T         # (N, N)
    return T, tg, fg


def median_low(T, level):
    """Values below level (fraction of the peak) replaced by the median of
    their 3 x 3 neighborhood (edges repeated): removes isolated noise spikes
    in the wings and leaves the trace itself unchanged."""
    T = np.array(T, dtype=float)
    pk = T.max()
    if not pk > 0 or level <= 0:
        return T
    M, N = T.shape
    P = np.pad(T, 1, mode="edge")
    S = np.stack([P[a:a + M, b:b + N] for a in range(3) for b in range(3)])
    Md = np.median(S, axis=0)
    low = T < level * pk
    T[low] = Md[low]
    return T


def lowpass_trace(T, r):
    """Fourier low-pass filter of a grid trace (Fittinghoff et al., JOSA B
    12, 1955 (1995)): only the spatial frequencies within r times the
    Nyquist frequency (elliptical region, both axes) are kept."""
    T = np.asarray(T, dtype=float)
    M, N = T.shape
    km = (np.arange(M) + M // 2) % M - M // 2
    kn = (np.arange(N) + N // 2) % N - N // 2
    keep = (km[:, None] / (M / 2)) ** 2 + (kn[None, :] / (N / 2)) ** 2 <= r ** 2
    return np.real(np.fft.ifft2(np.fft.fft2(T) * keep))


def corner_suppress(T, D):
    """Corner suppression (Fittinghoff et al. 1995): the trace times a round
    super-Gaussian window centered on the grid, half height at the diameter
    D (fraction of the grid; 1 = the edges)."""
    T = np.asarray(T, dtype=float)
    M, N = T.shape
    y = (np.arange(M) - M // 2) / (M / 2)
    x = (np.arange(N) - N // 2) / (N / 2)
    rho2 = y[:, None] ** 2 + x[None, :] ** 2
    return T * np.exp(-np.log(2) * (rho2 / D ** 2) ** 6)


def clean_trace(T, clip_negative=True, threshold=0.0):
    """Normalize to peak 1; optionally set negative values to zero and values
    below threshold (fraction of the peak) to zero."""
    T = np.array(T, dtype=float)
    pk = T.max()
    if pk > 0:
        T = T / pk
    if clip_negative:
        T = np.maximum(T, 0.0)
    if threshold > 0:
        T = np.where(T < threshold, 0.0, T)
    return T


def noise_rms(X):
    """Rms noise of background-subtracted data, estimated from its negative
    values: where there is no signal the values scatter around zero, and
    signal hardly ever turns a value negative. Zero if there are fewer
    than 10 negative values."""
    v = np.asarray(X, dtype=float)
    v = v[v < 0]
    if v.size < 10:
        return 0.0
    return float(np.sqrt(np.mean(v ** 2)))


def smooth_box(X, nd=3, nw=5):
    """Moving average over nd delays x nw wavelengths (odd numbers), with
    zero padding and division by the number of points inside the data
    (same as conv2(X, ones(nd, nw), 'same') ./ conv2(ones, ...))."""
    X = np.asarray(X, dtype=float)
    kd, kw = np.ones(nd), np.ones(nw)

    def sm(A):
        A = np.apply_along_axis(lambda v: np.convolve(v, kd, mode="same"), 0, A)
        return np.apply_along_axis(lambda v: np.convolve(v, kw, mode="same"), 1, A)
    return sm(X) / sm(np.ones_like(X))


def column_noise(X):
    """Rms noise of every column (wavelength) of X (delay x wavelength),
    from the differences between neighboring delays: 1.4826 x median
    absolute deviation / sqrt(2). A signal that changes smoothly with delay
    hardly changes it; a delay-independent background does not enter.
    Columns without any scatter get 10 % of the median noise."""
    d = np.diff(np.asarray(X, dtype=float), axis=0)
    s = 1.4826 * np.median(np.abs(d - np.median(d, axis=0)), axis=0) / np.sqrt(2.0)
    pos = s[s > 0]
    floor = 0.1 * np.median(pos) if pos.size else 1.0
    return np.maximum(s, floor)


def clean_spectrum(S, level=5.0, margin=0.25):
    """Measured spectrum of the pulse (values on an ascending axis) ->
    spectrum for the marginal correction and the spectral constraint.

    The signal is where the spectrum smoothed over 5 pixels exceeds its
    median by level times its noise (noise from neighboring differences).
    This region is widened by margin x its extent (at least 10 pixels) on
    each side; the median of the rest is the baseline (dark level),
    taken as 0 if fewer than 10 % of the pixels are left. Outside the
    widened region the spectrum is set to 0, inside negative values are
    set to 0, and the peak is 1. Returns (S_clean, baseline)."""
    S = np.asarray(S, dtype=float).ravel()
    n = S.size
    d = np.diff(S)
    sig = 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2.0)
    k = 5 if n >= 5 else (3 if n >= 3 else 1)
    Ss = smooth_box(S[None, :], 1, k)[0]
    b0 = np.median(S)
    sig_s = sig / np.sqrt(k)
    peak = Ss.max() - b0
    thr = max(level * sig_s, 0.02 * peak)
    idx = np.nonzero(Ss - b0 > thr)[0]
    if idx.size == 0:
        idx = np.array([int(np.argmax(Ss))])
    m = max(10, int(np.floor(margin * (idx[-1] - idx[0]) + 0.5)))
    keep = np.zeros(n, dtype=bool)
    for i in idx:
        keep[max(0, i - m):min(n, i + m + 1)] = True
    off = ~keep
    base = float(np.median(S[off])) if np.count_nonzero(off) >= max(10, 0.1 * n) else 0.0
    out = np.where(keep, np.maximum(S - base, 0.0), 0.0)
    if out.max() > 0:
        out = out / out.max()
    return out, base


def find_trace(wl, I, level=6.0, margin=0.5):
    """Wavelength range of the FROG trace in raw data that cover a much
    wider range (e.g. 170-900 nm with scatter of the fundamental).

    The trace is the signal that changes with delay: the median over the
    delays (delay-independent background, scattered light, dark level) is
    subtracted, the data are smoothed over 3 delays x 5 pixels, and a pixel
    column belongs to a signal band where its maximum over the delays
    exceeds level times its noise. Bands closer than 1 % of the pixels are
    joined; the band with the largest signal is the trace.

    wl : wavelengths (ascending), I : raw data (delay x wavelength)
    Returns None if nothing is found, else a dict with
      range  : (w1, w2) suggested crop = band +- margin x band width
               (at least 10 pixels), within the data
      band   : (w_lo, w_hi) of the trace
      others : other bands with at least 5 % of its signal, strongest first
    """
    wl = np.asarray(wl, dtype=float)
    I = np.asarray(I, dtype=float)
    M, K = I.shape
    D = I - np.median(I, axis=0)
    nd = 3 if M >= 3 else 1
    nw = 5 if K >= 5 else (3 if K >= 3 else 1)
    Ds = smooth_box(D, nd, nw)
    Z = Ds / (column_noise(D) / np.sqrt(nd * nw))
    score = Z.max(axis=0)
    idx = np.nonzero(score > level)[0]
    if idx.size == 0:
        return None
    gap = max(3, int(np.floor(0.01 * K + 0.5)))     # MATLAB round()
    bands = []
    a = p = idx[0]
    for k in idx[1:]:
        if k - p > gap:
            bands.append((a, p))
            a = k
        p = k
    bands.append((a, p))
    strength = np.array([np.sum(np.where(Z[:, a:b + 1] > 3, Ds[:, a:b + 1], 0.0))
                         for a, b in bands])
    order = np.argsort(-strength, kind="stable")
    a, b = bands[order[0]]
    step = np.median(np.diff(wl))
    pad = max(margin * (wl[b] - wl[a]), 10 * step)
    out = dict(range=(max(wl[0], wl[a] - pad), min(wl[-1], wl[b] + pad)),
               band=(wl[a], wl[b]), others=[])
    for i in order[1:]:
        if strength[i] >= 0.05 * strength[order[0]]:
            out["others"].append((wl[bands[i][0]], wl[bands[i][1]]))
    return out


def auto_setup(delay, f, I, N=None, fill=1.0 / 3.0, level=0.01):
    """Grid size, time step, trace center (1/fs) and zero delay from the
    data (delay x frequency, background subtracted). Only points where the
    data smoothed over 3 delays x 5 pixels exceed four times their noise
    are used, so that noise does not widen the grid or pull the centers.
    The noise is estimated for every column, because it changes along the
    spectrum (Jacobian, shot noise of scattered light). If the data cover
    more than the trace, only the band that find_trace finds is used.
    Returns (N, dt, f0, tau0)."""
    I = np.asarray(I, dtype=float)
    f = np.asarray(f, dtype=float)
    M, K = I.shape
    nd = 3 if M >= 3 else 1
    nw = 5 if K >= 5 else (3 if K >= 3 else 1)
    sig = column_noise(I) / np.sqrt(nd * nw)
    Ic = np.where(smooth_box(I, nd, nw) > 4.0 * sig[None, :], np.maximum(I, 0.0), 0.0)
    band = find_trace(f, I)
    if band is not None:
        lo, hi = band["range"]
        Ic[:, (f < lo) | (f > hi)] = 0.0
    if Ic.max() <= 0:
        Ic = np.maximum(I, 0.0)
    tau0 = delay_center(delay, Ic)
    f0 = freq_center(f, Ic)
    N, dt, _ = auto_grid(delay, f, Ic, N, fill, level)
    return N, dt, f0, tau0


def auto_threshold(T):
    """Threshold (fraction of the peak) for a grid trace: three times the
    noise estimated from its negative values."""
    pk = np.max(T)
    if pk <= 0:
        return 0.0
    return 3.0 * noise_rms(T) / pk


def symmetrize_delay(T):
    """Average an N x N trace with its mirror image in delay (SHG-FROG
    traces are symmetric: I(f, tau) = I(f, -tau))."""
    N = T.shape[0]
    idx = (-np.arange(N)) % N
    return 0.5 * (T + T[idx, :])


def edge_fraction(T):
    """Largest value on the border of the grid relative to the peak; a large
    number means that the trace is cut off by the grid."""
    b = max(T[0].max(), T[-1].max(), T[:, 0].max(), T[:, -1].max())
    return float(b / T.max())


def shg_marginal_check(T, fg, f0_sig, f_spec, S_spec):
    """Frequency marginal of an SHG trace and the autoconvolution of the
    fundamental spectrum (S_spec per unit frequency at f_spec, 1/fs), both
    on the frequency grid fg of the trace and normalized to unit area.
    Returns (marginal, autoconvolution)."""
    N = fg.size
    df = fg[1] - fg[0]
    marg = np.maximum(T.sum(axis=0), 0.0)
    # fundamental spectrum on a grid with the spacing of the trace grid,
    # centered at f0_sig / 2
    fb = f0_sig / 2 + (np.arange(N) - N // 2) * df
    order = np.argsort(f_spec)
    S = np.interp(fb, np.asarray(f_spec)[order], np.asarray(S_spec)[order], left=0.0, right=0.0)
    S = np.maximum(S, 0.0)
    ac = np.convolve(S, S)                       # frequencies 2 fb[0] + k df
    fac = 2 * fb[0] + np.arange(ac.size) * df
    acg = np.interp(fg, fac, ac, left=0.0, right=0.0)
    if marg.sum() > 0:
        marg = marg / marg.sum()
    if acg.sum() > 0:
        acg = acg / acg.sum()
    return marg, acg
