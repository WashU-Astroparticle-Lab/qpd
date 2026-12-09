"""Calibrated charge/parity smoothing and timestamp selection for LED records."""
from dataclasses import dataclass
from numbers import Real
from operator import index
from typing import Optional

import numpy as np
from scipy.stats import exponnorm

from .benchmark import as_complex_trace


@dataclass
class LEDPhysicsResult:
    flip_times: np.ndarray
    # [gap, subinterval], in expected physical flips (not toggle probabilities).
    expected_counts: np.ndarray
    # [sample, calibration column], when requested.
    charge_posterior: Optional[np.ndarray]
    # [sample], zero-based calibration column with the largest charge marginal.
    charge_index: Optional[np.ndarray] = None


def _expected_counts(times, rises, on, quiet, mean, mu, sigma, tau, subdivisions):
    step = (times[1] - times[0]) / subdivisions
    boundaries = np.arange((len(times) - 1) * subdivisions + 1) * step
    counts = np.full(len(boundaries) - 1, quiet * step)
    if mean:
        law = exponnorm(tau / sigma, loc=mu, scale=sigma)
        zero = law.cdf(0.)
        survival = law.sf(0.)
        # The omitted conditional tail is at most 1e-14 per LED event.
        horizon = on + law.isf(1e-14 * survival)
        nodes, weights = np.polynomial.legendre.leggauss(8)
        for rise in rises:
            left = max(0, boundaries.searchsorted(rise) - 1)
            right = boundaries.searchsorted(rise + horizon) + 1
            lag = np.maximum(0., boundaries[left:right] - rise)
            width = np.minimum(lag, on)
            cdf = np.zeros_like(lag)
            for node, weight in zip(nodes, weights):
                cdf += weight * (law.cdf(lag - width * (1 + node) / 2) - zero)
            cdf *= width / (2 * on * survival)
            counts[left:left + len(lag) - 1] += mean * np.maximum(0., np.diff(cdf))
    return counts.reshape(-1, subdivisions)


def _align(iq, branches, sigma):
    """Fit one rigid rotation and translation from the measured point cloud."""
    cloud = branches.ravel()
    widths = sigma.ravel()
    # In two quadratures the density normalization is proportional to 1/sigma².
    # Drop a common constant to preserve unit invariance.
    log_precision = 2 * (np.log(widths.min()) - np.log(widths))
    y = iq[::8]
    y_centered = y - y.mean()
    axis = .5 * np.angle(np.mean(y_centered**2) * np.conj(np.mean((cloud-cloud.mean())**2)))
    best_score = -np.inf
    for initial in (axis, axis + np.pi):
        rotation = np.exp(1j * initial)
        shift = y.mean() - rotation * cloud.mean()
        for iteration in range(7):
            logits = -.5 * (abs(y[:, None] - shift - rotation * cloud) / widths)**2 + log_precision
            peak = logits.max(axis=1)
            weights = np.exp(logits - peak[:, None])
            sums = weights.sum(axis=1)
            if iteration == 6:
                score = (peak + np.log(sums)).sum()
                if score > best_score:
                    best_score = score
                    aligned = (iq - shift) / rotation
                break
            # The rigid fit weights each sample/state pair by its posterior
            # responsibility times the precision of that state.
            log_fit_weight = logits - peak[:, None] - np.log(sums)[:, None] + log_precision
            fit_weight = np.exp(log_fit_weight - log_fit_weight.max())
            total = fit_weight.sum()
            y_center = fit_weight.sum(axis=1) @ y / total
            cloud_center = fit_weight.sum(axis=0) @ cloud / total
            cross = np.vdot(fit_weight @ (cloud - cloud_center), y - y_center)
            rotation = np.exp(1j * np.angle(cross))
            shift = y_center - rotation * cloud_center
    return aligned


def _pulse_schedule(times, first, on, off, active):
    if not active and first is None and on is None and off is None:
        return np.empty(0)
    if (first is None or on is None or off is None or
            not np.isfinite([first, on, off]).all() or first < 0 or on <= 0 or off <= 0):
        raise ValueError("supply a nonnegative first_pulse_time_s and positive ON/OFF times")
    if not active or first > times[-1]:
        return np.empty(0)
    period = on + off
    rises = first + np.arange(int(np.ceil((times[-1] - first)/period)) + 1) * period
    return rises[rises <= times[-1]]


def _redraw_probabilities(times, rises, background_rate, edge_probability):
    # Independent Poisson background and Bernoulli trials at physical rises.
    log_no_background = -background_rate * (times[1] - times[0])
    redraw = np.full(len(times), -np.expm1(log_no_background))
    if edge_probability and rises.size:
        edges_per_gap = np.bincount(times.searchsorted(rises), minlength=len(times))
        at_edge = edges_per_gap > 0
        if edge_probability == 1:
            redraw[at_edge] = 1.
        else:
            log_no_edge_reset = edges_per_gap[at_edge] * np.log1p(-edge_probability)
            redraw[at_edge] = -np.expm1(log_no_background + log_no_edge_reset)
    return redraw


def _viterbi_parity(initial, emission, log_stay, log_switch, log_hold, log_reset):
    """Best joint parity/charge path using the uniform redraw structure."""
    n, n_charge = len(log_hold), initial.shape[1]
    parent = np.empty((n, 2, n_charge), dtype=np.intp)
    bins = np.arange(n_charge)
    parities = np.arange(2)[:, None]
    same_charge = np.logaddexp(log_hold, log_reset)
    best = initial
    for k in range(1, n):
        stay = best + log_stay[k-1]
        flip = best[::-1] + log_switch[k-1]
        parity_source = np.where(stay >= flip, parities, 1-parities)
        stage = np.maximum(stay, flip)
        best_bin = stage.argmax(axis=1)[:, None]
        via_any = stage[parities, best_bin] + log_reset[k]
        via_same = stage + same_charge[k]
        source = np.where(via_same >= via_any, bins, best_bin)
        parent[k] = parity_source[parities, source] * n_charge + source
        best = np.maximum(via_same, via_any) + emission(k)
        best -= best.max()
    state = best.argmax()
    path = np.empty(n, dtype=np.int8)
    for k in range(n-1, 0, -1):
        path[k] = state // n_charge
        state = parent[k].flat[state]
    path[0] = state // n_charge
    return path


def _smooth(iq, branches, sigma, lambdas, redraw, return_charge, return_charge_index, use_viterbi):
    # Log space preserves unlikely paths across very long quiet runs or a
    # zero-rate gap. Both transition kernels are symmetric and commute.
    switch = -.5 * np.expm1(-2 * lambdas)
    with np.errstate(divide='ignore'):
        log_switch = np.log(switch)
        log_stay = np.log1p(-switch)
        log_reset = np.log(redraw) - np.log(branches.shape[1])
        log_hold = np.log1p(-redraw)

    def mix_charge(state, k):
        total = np.logaddexp.reduce(state, axis=1, keepdims=True)
        return np.logaddexp(state + log_hold[k], total + log_reset[k])

    log_precision = 2 * (np.log(sigma.min()) - np.log(sigma))

    def emission(k):
        return -.5 * (abs(iq[k] - branches) / sigma)**2 + log_precision

    forward = np.empty((len(iq), *branches.shape))
    initial = emission(0)  # uniform prior over parity and charge
    forward[0] = initial - initial.max()
    for k in range(1, len(iq)):
        prev = forward[k-1]
        state = np.logaddexp(prev + log_stay[k-1], prev[::-1] + log_switch[k-1])
        state = mix_charge(state, k) + emission(k)
        forward[k] = state - state.max()

    charge = np.empty((len(iq), branches.shape[1])) if return_charge else None
    charge_index = np.empty(len(iq), dtype=np.intp) if return_charge_index else None
    backward = np.zeros_like(branches.real)
    odd = np.empty_like(lambdas)
    for k in range(len(iq)-1, -1, -1):
        if return_charge or return_charge_index:
            log_joint = forward[k] + backward
            marginal = np.exp(log_joint - log_joint.max()).sum(axis=0)
            marginal /= marginal.sum()
            if return_charge:
                charge[k] = marginal
            if return_charge_index:
                charge_index[k] = marginal.argmax()
        if k == 0:
            break
        after = mix_charge(backward + emission(k), k)
        prev = forward[k-1]
        cross = log_switch[k-1] + np.logaddexp.reduce((prev + after[::-1]).ravel())
        stay = log_stay[k-1] + np.logaddexp.reduce((prev + after).ravel())
        odd[k-1] = np.exp(cross - np.logaddexp(cross, stay))
        backward = np.logaddexp(after + log_stay[k-1], after[::-1] + log_switch[k-1])
        backward -= backward.max()
    path = (_viterbi_parity(initial, emission, log_stay, log_switch, log_hold, log_reset)
            if use_viterbi else None)
    return odd, charge, charge_index, path


def _timestamps(counts, step, tolerance, budget, threshold):
    mass = counts.ravel()
    width = min(len(mass), max(1, round(2 * tolerance / step)))
    cumulative = np.r_[0., mass.cumsum()]
    gains = cumulative[width:] - cumulative[:-width]
    blocked = np.zeros(len(gains), dtype=bool)
    calls = []
    for start in np.argsort(-gains, kind='stable'):
        if len(calls) == budget or gains[start] < threshold:
            break
        if not blocked[start]:
            calls.append((start + width / 2) * step)
            blocked[max(0, start-width+1):start+width] = True
    return np.sort(calls)


def reconstruct_parity_flips_led_physics(
    iq, sample_rate, first_pulse_time_s=None, *, on_time_s=None, off_time_s=None,
    branch_iq, noise_sigma, call_budget=None, min_expected_count=None,
    tolerance_s=None, quiescent_rate_hz=20., mean_led_flips=1.,
    burst_mu_s=.0002, burst_sigma_s=.0004, burst_tau_s=.0008,
    charge_jump_rate_hz=1/.6, led_reset_probability=1., align_iq=False, return_charge=False,
    return_charge_index=False,
):
    """Infer continuous-time physical flips from sampled complex I/Q.

    Times are seconds relative to sample zero. The first physical LED rise is
    first_pulse_time_s (no earlier pulses); ON plus OFF is the period.
    branch_iq has shape (2, n_charge): even and odd complex means at the same
    equally weighted charge bins. noise_sigma is the single-sample standard
    deviation per quadrature, either a scalar or an array matching branch_iq.
    Set align_iq to estimate one rigid I/Q transform
    when calibration and waveform use different orientations or offsets.

    LED counts are Poisson. Excitation is uniform during ON with nonnegative-
    conditioned EMG delay. Each rise independently redraws charge uniformly
    with led_reset_probability. Background Poisson redraws remain active.
    Omit pulse timing when both led_reset_probability and mean_led_flips are zero.
    By default, report midpoint parity transitions on the joint Viterbi path.
    For posterior window selection, supply either call_budget (maximum calls)
    or min_expected_count (positive expected mass per selected window).
    Greedy disjoint windows can exhaust available space before spending a budget.
    Tolerance defaults to max(50 us, 2/sample_rate). Window widths are rounded
    to the nearest eighth of a sample, with at least one subinterval.
    charge_posterior columns correspond to the supplied calibration columns.
    Set return_charge_index=True for the most probable zero-based charge column
    at each I/Q sample, marginalized over parity. Exact ties use the first column
    among the tied maxima. This option is independent of return_charge.
    """
    iq = as_complex_trace(iq)
    branches = np.asarray(branch_iq, dtype=complex)
    if len(iq) < 2 or not np.isfinite(iq).all():
        raise ValueError("expected at least two finite I/Q samples")
    if branches.ndim != 2 or branches.shape[0] != 2 or not branches.shape[1] or not np.isfinite(branches).all():
        raise ValueError("branch_iq must contain finite paired means of shape (2, n_charge)")
    widths = np.asarray(noise_sigma)
    if np.iscomplexobj(widths) or widths.shape not in ((), branches.shape):
        raise ValueError("noise_sigma must be real and either scalar or the same shape as branch_iq")
    widths = widths.astype(float, copy=False)
    if not np.isfinite(widths).all() or np.any(widths <= 0):
        raise ValueError("noise_sigma must contain only positive, finite standard deviations")
    if (not isinstance(led_reset_probability, Real)
            or not 0 <= led_reset_probability <= 1):
        raise ValueError("led_reset_probability must be a scalar probability in [0, 1]")
    positive = (sample_rate, burst_sigma_s, burst_tau_s)
    nonnegative = (mean_led_flips, quiescent_rate_hz, burst_mu_s, charge_jump_rate_hz)
    if not all(np.isfinite(x) and x > 0 for x in positive):
        raise ValueError("sample rate and delay scales must be positive and finite")
    if not all(np.isfinite(x) and x >= 0 for x in nonnegative):
        raise ValueError("rates, burst location and LED mean must be nonnegative and finite")
    tolerance = max(50e-6, 2/sample_rate) if tolerance_s is None else tolerance_s
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance_s must be positive and finite")
    if call_budget is not None and min_expected_count is not None:
        raise ValueError("supply at most one of call_budget or min_expected_count")
    if call_budget is not None and index(call_budget) < 0:
        raise ValueError("call_budget must be a nonnegative integer")
    if min_expected_count is not None and (not np.isfinite(min_expected_count) or min_expected_count <= 0):
        raise ValueError("min_expected_count must be positive and finite")

    times = np.arange(len(iq)) * (1/sample_rate)
    rises = _pulse_schedule(times, first_pulse_time_s, on_time_s, off_time_s,
                            mean_led_flips > 0 or led_reset_probability > 0)
    subdivisions = 8
    counts = _expected_counts(times, rises, on_time_s, quiescent_rate_hz,
                              mean_led_flips, burst_mu_s, burst_sigma_s, burst_tau_s, subdivisions)
    redraw = _redraw_probabilities(times, rises, charge_jump_rate_hz, led_reset_probability)
    if align_iq:
        iq = _align(iq, branches, widths)
    lambdas = counts.sum(axis=1)
    odd, charge, charge_index, path = _smooth(
        iq, branches, widths, lambdas, redraw, return_charge, return_charge_index,
        use_viterbi=call_budget is None and min_expected_count is None,
    )
    # Conditional Poisson means for even/odd counts in a gap. Inside a gap
    # the conditional event-time density stays proportional to the prior rate.
    tanh = np.tanh(lambdas)
    scale = (1-odd)*tanh + np.divide(odd, tanh, out=np.zeros_like(odd), where=tanh > 0)
    counts *= scale[:, None]
    if path is None:
        calls = _timestamps(counts, 1/(subdivisions*sample_rate), tolerance,
                            call_budget, min_expected_count or 0.)
    else:
        calls = (np.flatnonzero(np.diff(path)) + .5) / sample_rate
    return LEDPhysicsResult(calls, counts, charge, charge_index)
