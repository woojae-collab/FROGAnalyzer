"""Steps that combine preprocessing and retrieval."""
import numpy as np
from .core import copra


def fit_zero_delay(make_trace, tau, dt, geom, E_start, tau0, half_range=None,
                   n_coarse=7, n_refine=60, tol=None, Eref=None, spec_amp=None,
                   spec_weight=1.0, callback=None):
    """Zero delay of a trace that is not symmetric in delay (PG, TG, SD, THG).

    For a trial value of the zero delay the field E_start is refined with
    n_refine COPRA iterations of the global stage; the FROG error reached is
    minimized over the zero delay: n_coarse equidistant values in
    tau0 +- half_range first, then a golden-section search around the best.

    make_trace(tau0) -> trace on the retrieval grid for this zero delay
    E_start          : field retrieved for the starting value tau0
    half_range       : default 2 dt;  tol : default 0.02 dt
    spec_amp, spec_weight : spectral constraint of COPRA (None = off)
    callback(k, tau0_best, G_best) -> True to stop
    Returns (tau0_best, E_best, G_best).
    """
    half_range = 2 * dt if half_range is None else half_range
    tol = 0.02 * dt if tol is None else tol
    E_start = np.array(E_start, dtype=complex)
    best = dict(tau0=tau0, E=E_start, G=np.inf)
    count = [0]

    def cost(x):
        r = copra(make_trace(x), tau, dt, geom, E_start, n_refine, Eref=Eref, mode="global",
                  spec_amp=spec_amp, spec_weight=spec_weight)
        count[0] += 1
        if r["G"] < best["G"]:
            best.update(tau0=x, E=r["E"], G=r["G"])
        return r["G"]

    def stopped():
        return callback is not None and bool(callback(count[0], best["tau0"], best["G"]))

    xs = tau0 + half_range * (2.0 * np.arange(n_coarse) / (n_coarse - 1) - 1.0)
    cs = []
    for x in xs:
        cs.append(cost(x))
        if stopped():
            return best["tau0"], best["E"], best["G"]
    k = int(np.argmin(cs))
    step = xs[1] - xs[0]
    a, b = xs[k] - step, xs[k] + step
    gr = (np.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc_, fd_ = cost(c), cost(d)
    while b - a > tol:
        if fc_ < fd_:
            b, d, fd_ = d, c, fc_
            c = b - gr * (b - a)
            fc_ = cost(c)
        else:
            a, c, fc_ = c, d, fd_
            d = a + gr * (b - a)
            fd_ = cost(d)
        if stopped():
            break
    return best["tau0"], best["E"], best["G"]
