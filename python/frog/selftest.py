"""Self test of the numerical core: the same numbers as
FROGAnalyzer.selfTest of the MATLAB program (the reference values of both
come from this module and are stored in selftest_ref.json).

    python -m froggui --selftest
"""
import json
import os

import numpy as np

from .core import (FrogModel, ft, time_axis, freq_axis, copra, pcgpa,
                   initial_guess, frog_error, fix_alias, apply_spectrum, C_NM_FS)
from .simulate import make_pulse, simulate_trace, trace_to_wavelength
from .analysis import (pulse_parameters, field_error, shift_field,
                       time_reverse, normalize_field)
from . import preprocess as pp
from .pipeline import fit_zero_delay

REF_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "selftest_ref.json")


def compute():
    """The checked numbers, in a fixed order (dict)."""
    N, dt = 64, 5.0
    E = make_pulse(N, dt, fwhm_tl=30, gdd=300, tod=5000, spm=1.0,
                   double_amp=0.3, double_sep=60, double_phase=0.7)
    Eref = make_pulse(N, dt, fwhm_tl=40, gdd=200)
    tau = time_axis(N, dt)
    val = {}
    val["pulse_energy"] = np.sum(np.abs(E) ** 2)
    val["pulse_re20"] = E[19].real
    val["pulse_im40"] = E[39].imag
    geoms = ["shg", "pg", "tg1", "tg2", "sd", "thg", "xsfg", "xdfg", "xpg"]
    Tall = {}
    for g in geoms:
        Tg, _ = simulate_trace(E, dt, g, tau, Eref)
        Tall[g] = Tg
        val["trace_sum_" + g] = Tg.sum()
        val["trace_pix_" + g] = Tg[24, 29]
    E0 = initial_guess(Tall["shg"], tau, dt, "gauss")
    val["guess_energy"] = np.sum(np.abs(E0) ** 2)
    val["guess_G_shg"] = frog_error(Tall["shg"], FrogModel(N, dt, tau, "shg").trace(E0))[0]
    for g in ["shg", "pg", "tg1", "xsfg", "xpg"]:
        r = pcgpa(Tall[g], dt, g, initial_guess(Tall[g], tau, dt, "gauss"), 25, Eref=Eref)
        val["pcgpa_G_" + g] = r["G"]
    for g in ["shg", "pg", "tg1", "sd", "thg", "xdfg"]:
        r = copra(Tall[g], tau, dt, g, initial_guess(Tall[g], tau, dt, "gauss"), 25,
                  Eref=Eref, mode="global")
        val["copra_global_G_" + g] = r["G"]
    for g in ["shg", "pg", "sd", "thg", "xpg"]:
        r = copra(Tall[g], tau, dt, g, initial_guess(Tall[g], tau, dt, "gauss"), 3,
                  Eref=Eref, mode="local", shuffle=False)
        val["copra_local_G_" + g] = r["G"]
    par = pulse_parameters(E, dt, C_NM_FS / 800, thr=0.01, order=4)
    for k in ["fwhm_t", "fwhm_tl", "fwhm_f", "wl_center", "fwhm_wl", "gdd", "tod"]:
        val["par_" + k] = par[k]
    n = np.arange(N) - N // 2
    Etw = shift_field(time_reverse(E), dt, 7.3) * (0.5 - 0.2j)
    val["field_error_twin"] = 1 + field_error(Etw, E, dt, True)[0]
    val["alias_fix"] = 1 + np.linalg.norm(fix_alias(E * (-1.0) ** n, "shg") - E)
    En = normalize_field(shift_field(E, dt, 12.3) * np.exp(0.4j), dt, True)
    val["norm_re30"] = En[29].real
    val["norm_im30"] = En[29].imag
    f0s = 2 * C_NM_FS / 800
    fg = f0s + freq_axis(N, dt)
    wl, Iw = trace_to_wavelength(Tall["shg"], fg, 256, 1e-4)
    val["wl_first"] = wl[0]
    val["wl_last"] = wl[-1]
    val["raw_sum"] = Iw.sum()
    val["bg_edge_sum"] = pp.subtract_background(Iw + 0.01, "edge", 2).sum()
    val["bg_corner_sum"] = pp.subtract_background(Iw + 0.01, "corner", 2).sum()
    f, If = pp.to_frequency(wl, Iw, True)
    val["delay_center"] = 1 + pp.delay_center(tau, If)
    val["freq_center"] = pp.freq_center(f, If)
    N2, dt2, fill2 = pp.auto_grid(tau, f, If, None, 1 / 3, 0.01)
    val["auto_N"] = N2
    val["auto_dt"] = dt2
    val["auto_fill"] = fill2
    Tg, _, _ = pp.resample_to_grid(tau, f, If, N, dt, f0s, 0.0)
    Tg = pp.clean_trace(Tg, True, 0.0)
    val["regrid_sum"] = Tg.sum()
    val["regrid_pix"] = Tg[24, 29]
    val["regrid_dev"] = 1 + np.max(np.abs(Tg - Tall["shg"]))
    val["sym_pix"] = pp.symmetrize_delay(Tall["pg"])[19, 32]
    val["edge_fraction"] = 1 + pp.edge_fraction(Tall["shg"])
    fS = C_NM_FS / 800 + freq_axis(N, dt)
    mg, ac = pp.shg_marginal_check(Tall["shg"], fg, f0s, fS, np.abs(ft(E)) ** 2)
    val["marginal_overlap"] = np.sum(mg * ac) / np.sqrt(np.sum(mg ** 2) * np.sum(ac ** 2))

    ii, jj = np.meshgrid(np.arange(Iw.shape[0]), np.arange(Iw.shape[1]), indexing="ij")
    In = Iw + 0.01 * np.sin(12.9898 * ii + 78.233 * jj)
    val["noise_rms"] = pp.noise_rms(In)
    fn, Ifn = pp.to_frequency(wl, In, True)
    N3, dt3, f03, tau03 = pp.auto_setup(tau, fn, Ifn, None, 1 / 3, 0.01)
    val["setup_N"] = N3
    val["setup_dt"] = dt3
    val["setup_f0"] = f03
    val["setup_tau0"] = 1 + tau03
    Tn = pp.resample_to_grid(tau, fn, Ifn, N, dt, f0s, 0.0)[0]
    Tf = pp.lowpass_trace(Tn, 0.5)
    val["lowpass_pix"] = Tf[30, 33]
    val["lowpass_abs"] = np.abs(Tf).sum()
    val["corner_sum"] = pp.corner_suppress(Tn, 0.6).sum()
    val["median_sum"] = pp.median_low(Tn, 0.05).sum()
    val["auto_threshold"] = pp.auto_threshold(Tn)
    Tn = pp.clean_trace(Tn, False, val["auto_threshold"])
    val["thr_sum"] = Tn.sum()

    wl2 = np.linspace(250, 900, 700)
    Iw2 = np.array([np.interp(wl2, wl, Iw[m], left=0, right=0) for m in range(Iw.shape[0])])
    scat = 2 * np.exp(-((wl2 - 800) / 20) ** 2)
    ii2, jj2 = np.meshgrid(np.arange(Iw2.shape[0]), np.arange(wl2.size), indexing="ij")
    Iw2 = Iw2 + scat[None, :] + 0.01 * (1 + 3 * scat[None, :]) * np.sin(12.9898 * ii2 + 78.233 * jj2)
    ftr = pp.find_trace(wl2, Iw2, 6, 0.5)
    val["find_found"] = 1 + float(ftr is not None)
    val["find_lo"] = ftr["band"][0]
    val["find_hi"] = ftr["band"][1]
    val["find_w1"] = ftr["range"][0]
    val["find_w2"] = ftr["range"][1]
    val["find_others"] = 1 + len(ftr["others"])
    f2, If2 = pp.to_frequency(wl2, pp.subtract_background(Iw2, "edge", 2), True)
    N4, dt4, f04, tau04 = pp.auto_setup(tau, f2, If2, None, 1 / 3, 0.01)
    val["wide_N"] = N4
    val["wide_dt"] = dt4
    val["wide_f0"] = f04
    val["wide_tau0"] = 1 + tau04

    f0p = C_NM_FS / 800
    wlp, Ip = trace_to_wavelength(Tall["pg"], f0p + freq_axis(N, dt), 256, 1e-4)
    fp, Ifp = pp.to_frequency(wlp, Ip, True)
    def make_trace(x):
        return pp.clean_trace(pp.resample_to_grid(tau + 2.0, fp, Ifp, N, dt, f0p, x)[0], True, 0.0)
    tb, _, Gb = fit_zero_delay(make_trace, tau, dt, "pg", E, 3.1, 2 * dt, 7, 10, 0.02 * dt)
    val["fit_tau0"] = 10 + tb
    val["fit_G"] = 1 + Gb

    wlsT = np.linspace(300, 1000, 900)
    Sraw = np.exp(-((wlsT - 800) / 20) ** 2) + 0.05 + 0.01 * np.sin(12.9898 * np.arange(900))
    Sc, bS = pp.clean_spectrum(Sraw, 5, 0.25)
    nzS = np.nonzero(Sc > 0)[0]
    val["clean_base"] = bS
    val["clean_sum"] = Sc.sum()
    val["clean_lo"] = wlsT[nzS[0]]
    val["clean_hi"] = wlsT[nzS[-1]]
    amp = np.abs(ft(E))
    Ea = apply_spectrum(initial_guess(Tall["pg"], tau, dt, "gauss"), amp, 0.5)
    val["applyspec_re"] = Ea[29].real
    val["applyspec_im"] = Ea[29].imag
    E0s = initial_guess(Tall["pg"], tau, dt, "spectrum", None, amp)
    val["guess_spec_re"] = E0s[32].real
    r = copra(Tall["pg"], tau, dt, "pg", E0s, 25, Eref=Eref, mode="global", spec_amp=amp, spec_weight=1.0)
    val["copra_spec_G_pg"] = r["G"]
    r = pcgpa(Tall["shg"], dt, "shg", E0s, 25, Eref=Eref, spec_amp=amp, spec_weight=1.0)
    val["pcgpa_spec_G_shg"] = r["G"]
    return {k: float(v) for k, v in val.items()}


def reference():
    with open(REF_FILE, "r", encoding="utf-8") as fh:
        return json.load(fh)


def run(version="", out=print):
    """Compare with the reference values; prints one line per check and
    returns True if all pass (relative deviation < 1e-6; 2 % for the
    results of the zero-delay search)."""
    ref = reference()
    val = compute()
    out("FROGAnalyzer v%s (Python) self test" % version)
    bad = 0
    for name, b in ref.items():
        if name not in val:
            out("  %-28s MISSING" % name)
            bad += 1
            continue
        a = val[name]
        dev = abs(a - b) / max(abs(b), 1e-9)
        tol = 0.02 if name.startswith("fit_") else 1e-6
        ok = dev < tol
        bad += (not ok)
        out("  %-28s %-22.14g expected %-22.14g %s" % (name, a, b, "ok" if ok else "FAILED"))
    if bad == 0:
        out("All %d checks passed." % len(ref))
    else:
        out("%d of %d checks FAILED." % (bad, len(ref)))
    return bad == 0
