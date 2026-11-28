"""FROG forward models and retrieval algorithms.

Conventions (shared with the MATLAB program FROGAnalyzer.m)
-----------------------------------------------------------
* Time in fs, frequency in 1/fs (PHz), wavelength in nm.
* Centered grids:  t = (n - N/2) dt,  f = (n - N/2) / (N dt),  n = 0..N-1.
* E(t) is the complex envelope on carrier f0:  E_phys = Re{E(t) exp(+i 2 pi f0 t)}.
* Spectrum  E~(f) = FT[E](f) = sum_t E(t) exp(-i 2 pi f t).
* Phases are *reported* in the convention of Trebino:
      E(t)  = sqrt(I(t)) exp(-i phi(t)),   E~(f) = sqrt(S(f)) exp(-i varphi(f)),
  so the group delay is d(varphi)/d(omega) and a positive GDD is an up-chirp.
* Traces are arrays T[m, n]: m = delay index, n = frequency index.
* A positive delay tau means that the delayed (gate) beam arrives later:
      SHG   : S = E(t)   E(t - tau)
      PG    : S = E(t)   |E(t - tau)|^2
      SD    : S = E(t)^2 E*(t - tau)
      THG   : S = E(t)^2 E(t - tau)
      TG1   : S = |E(t)|^2 E(t - tau)      (same trace as PG with tau -> -tau)
      TG2   : S = E(t)^2 E*(t - tau)       (same as SD)
      XFROG : S = E(t)   G(t - tau),  G = Eref (SFG), Eref* (DFG), |Eref|^2 (PG)
"""
import numpy as np

C_NM_FS = 299.792458  # speed of light, nm/fs

# name: (base nonlinearity, sign of delay, harmonic order of the signal carrier)
GEOMETRIES = {
    "shg":  ("shg", +1, 2),
    "pg":   ("pg",  +1, 1),
    "tg1":  ("pg",  -1, 1),
    "tg2":  ("sd",  +1, 1),
    "sd":   ("sd",  +1, 1),
    "thg":  ("thg", +1, 3),
    "xsfg": ("x",   +1, 1),
    "xdfg": ("x",   +1, 1),
    "xpg":  ("x",   +1, 1),
}


def ft(x):
    """Centered FFT along the last axis."""
    return np.fft.fftshift(np.fft.fft(np.fft.ifftshift(x, axes=-1), axis=-1), axes=-1)


def ift(x):
    """Centered inverse FFT along the last axis."""
    return np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(x, axes=-1), axis=-1), axes=-1)


def time_axis(N, dt):
    return (np.arange(N) - N // 2) * dt


def freq_axis(N, dt):
    return (np.arange(N) - N // 2) / (N * dt)


def gate_from_reference(Eref, geom):
    """Gate function of an XFROG measurement from the reference pulse."""
    if geom == "xsfg":
        return np.asarray(Eref, dtype=complex)
    if geom == "xdfg":
        return np.conj(Eref)
    if geom == "xpg":
        return np.abs(Eref) ** 2 + 0j
    raise ValueError("not an XFROG geometry: %s" % geom)


class FrogModel:
    """Forward model S_m(t), trace T_mn and the gradient of Z for one geometry."""

    def __init__(self, N, dt, tau, geom, Eref=None):
        if geom not in GEOMETRIES:
            raise ValueError("unknown geometry: %s" % geom)
        self.N = int(N)
        self.dt = float(dt)
        self.geom = geom
        self.base, sgn, self.harmonic = GEOMETRIES[geom]
        self.tau = sgn * np.asarray(tau, dtype=float).ravel()
        self.M = self.tau.size
        self.f = freq_axis(self.N, self.dt)
        # delay operator in the frequency domain, one row per delay
        self.ph = np.exp(-2j * np.pi * np.outer(self.tau, self.f))
        self.G = None
        if self.base == "x":
            if Eref is None:
                raise ValueError("XFROG needs a reference pulse")
            g = gate_from_reference(np.asarray(Eref), geom)
            self.G = ift(ft(g)[None, :] * self.ph)

    # -- forward ---------------------------------------------------------
    def delayed(self, E, rows=slice(None)):
        """E(t - tau_m) for the delays in rows (the gate rows for XFROG)."""
        if self.base == "x":
            return self.G[rows]
        return ift(ft(E)[None, :] * self.ph[rows])

    def signal(self, E, rows=slice(None)):
        B = self.delayed(E, rows)
        b = self.base
        if b == "shg" or b == "x":
            S = E[None, :] * B
        elif b == "pg":
            S = E[None, :] * np.abs(B) ** 2
        elif b == "sd":
            S = E[None, :] ** 2 * np.conj(B)
        elif b == "thg":
            S = E[None, :] ** 2 * B
        else:
            raise ValueError(b)
        return S, B

    def trace(self, E):
        S, _ = self.signal(E)
        return np.abs(ft(S)) ** 2

    # -- gradient --------------------------------------------------------
    def _adj(self, X, rows):
        """sum_m D(-tau_m) X_m  (adjoint of the delay operator, summed)."""
        return ift(np.sum(ft(X) * np.conj(self.ph[rows]), axis=0))

    def grad_z(self, E, B, dS, rows=slice(None)):
        """Gradient 2 dZ/dE* of Z = sum |S' - S(E)|^2, with dS = S' - S."""
        b = self.base
        Ec = np.conj(E)[None, :]
        if b == "x":
            g = np.sum(np.conj(B) * dS, axis=0)
        elif b == "shg":
            g = np.sum(np.conj(B) * dS, axis=0) + self._adj(Ec * dS, rows)
        elif b == "pg":
            g = (np.sum(np.abs(B) ** 2 * dS, axis=0)
                 + self._adj(2.0 * B * np.real(Ec * dS), rows))
        elif b == "sd":
            g = (np.sum(2.0 * Ec * B * dS, axis=0)
                 + self._adj(E[None, :] ** 2 * np.conj(dS), rows))
        elif b == "thg":
            g = (np.sum(2.0 * Ec * np.conj(B) * dS, axis=0)
                 + self._adj(Ec ** 2 * dS, rows))
        else:
            raise ValueError(b)
        return -2.0 * g


# ---------------------------------------------------------------------------
# error measures
# ---------------------------------------------------------------------------
def scale_factor(Tmeas, T):
    den = np.sum(T * T)
    return float(np.sum(Tmeas * T) / den) if den > 0 else 1.0


def frog_error(Tmeas, T):
    """FROG error G = sqrt(mean((Tmeas - mu T)^2)) / max(Tmeas), and mu."""
    mu = scale_factor(Tmeas, T)
    r = np.sum((Tmeas - mu * T) ** 2)
    G = np.sqrt(r / Tmeas.size) / np.max(Tmeas)
    return float(G), mu, float(r)


def _project(Sf, amp):
    mag = np.abs(Sf)
    unit = np.where(mag > 0, Sf / np.where(mag > 0, mag, 1.0), 1.0)
    return ift(unit * amp)



def fix_alias(E, geom):
    """Discrete-grid alias of harmonic geometries: for SHG (THG) the fields
    E(t_n) exp(2 pi i k n / h), h = 2 (3), give the same trace, i.e. the
    spectrum may come out shifted by N/h points. Returns the member of this
    family whose spectrum is concentrated at the center of the grid."""
    h = {"shg": 2, "thg": 3}.get(GEOMETRIES[geom][0], 1)
    if h == 1:
        return E
    N = E.size
    n = np.arange(N) - N // 2
    wgt = np.cos(2 * np.pi * n / N)
    best, score = E, -np.inf
    for k in range(h):
        Ek = E * np.exp(-2j * np.pi * k * n / h)
        sc = float(np.sum(np.abs(ft(Ek)) ** 2 * wgt))
        if sc > score:
            best, score = Ek, sc
    return best

def apply_spectrum(E, amp, weight=1.0):
    """Spectral constraint: the spectral amplitude |E~| is replaced by
    (1 - weight) |E~| + weight x amp (amp scaled to the energy of E), the
    spectral phase is kept. amp = sqrt(measured spectrum) on the grid."""
    if amp is None or weight <= 0:
        return E
    Ef = ft(E)
    a = np.abs(Ef)
    na = np.linalg.norm(amp)
    if na == 0:
        return E
    target = amp * (np.linalg.norm(a) / na)
    ph = np.where(a > 0, Ef / np.where(a > 0, a, 1.0), 1.0)
    return ift(((1.0 - weight) * a + weight * target) * ph)


# ---------------------------------------------------------------------------
# COPRA  (Geib, Zilk, Pertsch, Eilenberger, Optica 6, 495 (2019))
# ---------------------------------------------------------------------------
def copra(Tmeas, tau, dt, geom, E0, n_iter=300, Eref=None, alpha=0.25,
          patience=5, mode="auto", shuffle=True, spec_amp=None, spec_weight=1.0,
          rng=None, callback=None):
    """Common pulse retrieval algorithm for FROG traces.

    Tmeas : (M, N) measured trace on the retrieval grid (negative values allowed)
    tau   : (M,) delays (fs); need not be equidistant
    mode  : 'auto' (local stage, then global), 'local' or 'global'
    shuffle : random order of the delays in the local stage (False: in sequence)
    spec_amp, spec_weight : spectral constraint after every iteration
              (see apply_spectrum); None = off
    callback(it, G, E, stage) -> True to stop early
    Returns dict(E, G, mu, T, history, stage).
    """
    rng = np.random.default_rng() if rng is None else rng
    Tmeas = np.asarray(Tmeas, dtype=float)
    M, N = Tmeas.shape
    mdl = FrogModel(N, dt, tau, geom, Eref)
    amp_meas = np.sqrt(np.maximum(Tmeas, 0.0))
    E = np.array(E0, dtype=complex)

    def evaluate(E):
        S, B = mdl.signal(E)
        Sf = ft(S)
        T = np.abs(Sf) ** 2
        G, mu, r = frog_error(Tmeas, T)
        return S, B, Sf, T, G, mu, r

    S, B, Sf, T, G, mu, r = evaluate(E)
    # setup: largest gradient norm of the single-delay problems
    Sp = _project(Sf, amp_meas / np.sqrt(max(mu, 1e-300)))
    gmax = 0.0
    for m in range(M):
        g = mdl.grad_z(E, B[m:m + 1], (Sp - S)[m:m + 1], slice(m, m + 1))
        gmax = max(gmax, float(np.sum(np.abs(g) ** 2)))

    stage = "global" if mode == "global" else "local"
    best = dict(E=E.copy(), G=G, mu=mu, T=T)
    history = [G]
    since = 0
    for it in range(1, n_iter + 1):
        if stage == "local":
            gprev, gcur = gmax, 0.0
            smu = np.sqrt(max(mu, 1e-300))
            for m in (rng.permutation(M) if shuffle else range(M)):
                row = slice(m, m + 1)
                Sm, Bm = mdl.signal(E, row)
                Spm = _project(ft(Sm), amp_meas[row] / smu)
                dS = Spm - Sm
                Zm = float(np.sum(np.abs(dS) ** 2))
                g = mdl.grad_z(E, Bm, dS, row)
                gn = float(np.sum(np.abs(g) ** 2))
                gcur = max(gcur, gn)
                den = max(gcur, gprev)
                if den > 0:
                    E = E - (Zm / den) * g
            gmax = gcur
        else:
            gr = -4.0 * mu * N * ift((Tmeas - mu * T) * Sf)
            den = float(np.sum(np.abs(gr) ** 2))
            if den > 0:
                dS = -(alpha * r / den) * gr
                Z = float(np.sum(np.abs(dS) ** 2))
                g = mdl.grad_z(E, B, dS)
                gn = float(np.sum(np.abs(g) ** 2))
                if gn > 0:
                    E = E - (alpha * Z / gn) * g
        E = fix_alias(E, geom)
        E = apply_spectrum(E, spec_amp, spec_weight)
        S, B, Sf, T, G, mu, r = evaluate(E)
        history.append(G)
        if G < best["G"]:
            best = dict(E=E.copy(), G=G, mu=mu, T=T)
            since = 0
        else:
            since += 1
        if stage == "local" and mode == "auto" and since >= patience:
            stage = "global"
            E = best["E"].copy()
            S, B, Sf, T, G, mu, r = evaluate(E)
            since = 0
        if callback is not None and callback(it, best["G"], best["E"], stage):
            break
    best["history"] = np.array(history)
    best["stage"] = stage
    return best


# ---------------------------------------------------------------------------
# PCGPA  (Kane, IEEE J. Quantum Electron. 35, 421 (1999))
# ---------------------------------------------------------------------------
def pcgpa(Tmeas, dt, geom, E0, n_iter=300, Eref=None, spec_amp=None,
          spec_weight=1.0, callback=None):
    """Principal components generalized projections on the N x N Fourier grid.

    The trace must be N x N with delays tau_j = (j - N/2) dt.
    """
    Tmeas = np.asarray(Tmeas, dtype=float)
    N = Tmeas.shape[1]
    if Tmeas.shape[0] != N:
        raise ValueError("PCGPA needs an N x N trace with delay step dt")
    base, sgn, _ = GEOMETRIES[geom]
    if base in ("sd", "thg"):
        raise ValueError("PCGPA is offered for SHG, PG, TG (E1 or E3 delayed) "
                         "and XFROG; use COPRA for this geometry")
    if sgn < 0:                       # tau -> -tau : reverse the delay axis
        Tm = Tmeas[(-np.arange(N)) % N, :]
    else:
        Tm = Tmeas
    amp = np.sqrt(np.maximum(Tm, 0.0))
    tau = time_axis(N, dt)
    mdl = FrogModel(N, dt, tau, geom if base == "x" else base, Eref)
    ii = np.arange(N)[:, None]
    kk = np.arange(N)[None, :]
    Jinv = (ii - kk + N // 2) % N     # delay index holding gate sample k at time i
    E = np.array(E0, dtype=complex)
    gate_fixed = None
    if base == "x":
        gate_fixed = gate_from_reference(np.asarray(Eref), geom)

    def probe_gate(E):
        if base == "shg":
            return E, E
        if base == "pg":
            return E, np.abs(E) ** 2 + 0j
        return E, gate_fixed

    best = None
    history = []
    for it in range(0, n_iter + 1):
        T = mdl.trace(E)
        G, mu, _ = frog_error(Tm, T)
        history.append(G)
        if best is None or G < best["G"]:
            best = dict(E=E.copy(), G=G, mu=mu, T=T)
        if it == n_iter:
            break
        if callback is not None and it > 0 and callback(it, best["G"], best["E"], "pcgpa"):
            break
        S, _ = mdl.signal(E)                    # S[j, i] : delay j, time i
        Sp = _project(ft(S), amp)
        O = np.take_along_axis(Sp.T, Jinv, axis=1)   # outer-product form O[i, k]
        P, Gt = probe_gate(E)
        # probe = principal left vector of O: one step of the power method
        # on O O^H (for XFROG the gate is known: least-squares probe)
        if base == "x":
            E = O @ np.conj(Gt) / np.sum(np.abs(Gt) ** 2)
        else:
            E = O @ (O.conj().T @ P)
        nrm = np.max(np.abs(E))
        if nrm > 0:
            E = E / nrm
        E = fix_alias(E, geom)
        E = apply_spectrum(E, spec_amp, spec_weight)
    T = best["T"]
    if sgn < 0:
        best["T"] = T[(-np.arange(N)) % N, :]
    best["history"] = np.array(history)
    best["stage"] = "pcgpa"
    return best


# ---------------------------------------------------------------------------
# initial guesses and multi-start driver
# ---------------------------------------------------------------------------
def initial_guess(Tmeas, tau, dt, kind="gauss", rng=None, spec_amp=None):
    """Initial field with a Gaussian envelope whose width follows from the
    delay marginal of the trace.

    'gauss'        : flat phase
    'gauss-smooth' : smooth random phase (low-pass filtered noise, +-pi)
    'gauss-random' : independent random phase at every sample
    'noise'        : complex Gaussian noise under the envelope
    'spectrum'     : transform-limited pulse of the spectral amplitude
                     spec_amp (flat spectral phase)
    """
    rng = np.random.default_rng() if rng is None else rng
    N = Tmeas.shape[1]
    t = time_axis(N, dt)
    marg = np.maximum(np.sum(Tmeas, axis=1), 0.0)
    tau = np.asarray(tau, dtype=float)
    if marg.sum() > 0:
        c = np.sum(tau * marg) / marg.sum()
        sig = np.sqrt(np.sum((tau - c) ** 2 * marg) / marg.sum())
    else:
        sig = N * dt / 8
    sig = min(max(sig / np.sqrt(2.0), 2 * dt), N * dt / 6)
    env = np.exp(-t ** 2 / (4 * sig ** 2))     # field envelope, intensity rms = sig
    if kind == "spectrum" and spec_amp is not None:
        E = ift(np.asarray(spec_amp, dtype=complex))
        return E / np.max(np.abs(E))
    if kind == "gauss":
        return env + 0j
    if kind == "noise":
        return env * (rng.standard_normal(N) + 1j * rng.standard_normal(N))
    if kind == "gauss-smooth":
        k = np.fft.fftfreq(N) * N
        ph = np.real(np.fft.ifft(np.fft.fft(rng.standard_normal(N)) * np.exp(-(k / 4.0) ** 2)))
        ph = np.pi * ph / np.max(np.abs(ph))
        return env * np.exp(1j * ph)
    return env * np.exp(2j * np.pi * rng.random(N))


def start_kinds(n_starts, with_spectrum=False):
    """Kinds of the initial guesses of a multi-start run: flat phase first
    (the transform-limited pulse of the measured spectrum, if there is
    one), then smooth and fully random phases in turn."""
    first = "spectrum" if with_spectrum else "gauss"
    return [first] + ["gauss-smooth" if k % 2 else "gauss-random"
                      for k in range(1, max(1, n_starts))]


def time_reversed(E):
    """E*(-t) on the centered grid (the exact twin of SHG-FROG)."""
    N = E.size
    idx = (N - np.arange(N)) % N if N % 2 == 0 else np.arange(N)[::-1]
    return np.conj(E[idx])


def retrieve(Tmeas, tau, dt, geom, algorithm="copra", n_iter=300, n_starts=6,
             n_trial=20, E0=None, Eref=None, twin_check=True, spec_amp=None,
             spec_weight=1.0, rng=None, callback=None, **kw):
    """Retrieval with multi-start. Without E0, n_starts initial guesses (the
    first with a flat phase, then smooth and fully random phases in turn) are
    each iterated n_trial times; the one with the smallest FROG error is
    iterated n_iter times. The result is the best field found.

    twin_check: for PG, TG, SD and THG the time-reversed pulse E*(-t) gives
    a similar trace, and the search can end there. A second run starts from
    the time-reversed result and is taken if its FROG error is smaller.

    spec_amp: sqrt of the measured spectrum of the pulse on the frequency
    grid of the field (carrier + freq_axis); the spectral constraint is
    used in every iteration (weight spec_weight) and the first initial
    guess is the transform-limited pulse of this spectrum."""
    rng = np.random.default_rng() if rng is None else rng

    def run(E0, n, cb, trial=False):
        if algorithm == "pcgpa":
            return pcgpa(Tmeas, dt, geom, E0, n, Eref=Eref, spec_amp=spec_amp,
                         spec_weight=spec_weight, callback=cb)
        k = dict(kw)
        if trial:
            k["mode"] = "local"
        return copra(Tmeas, tau, dt, geom, E0, n, Eref=Eref, spec_amp=spec_amp,
                     spec_weight=spec_weight, rng=rng, callback=cb, **k)

    n_trials_run = 0
    if E0 is None:
        kinds = start_kinds(n_starts, spec_amp is not None)
        if len(kinds) == 1:
            E0 = initial_guess(Tmeas, tau, dt, kinds[0], rng, spec_amp)
        else:
            cands = [run(initial_guess(Tmeas, tau, dt, kd, rng, spec_amp), n_trial, None, True)
                     for kd in kinds]
            E0 = min(cands, key=lambda c: c["G"])["E"]
            n_trials_run = len(kinds)
    res = run(E0, n_iter, callback)
    res["twin"] = False
    if twin_check and GEOMETRIES[geom][0] in ("pg", "sd", "thg") and n_iter > 0:
        res2 = run(time_reversed(res["E"]), n_iter, callback)
        if res2["G"] < res["G"]:
            res = res2
            res["twin"] = True
    res["n_starts"] = n_trials_run
    return res
