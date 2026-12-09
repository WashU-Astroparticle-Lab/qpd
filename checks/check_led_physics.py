"""Regression checks for calibrated LED smoothing. Run from the repository root."""
from itertools import product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from qpd.reconstruction import reconstruct_parity_flips_led_physics as decode


def check_posterior(sigma, edge_probability=1.):
    # Enumerate joint states on a short trace with an off-grid scheduled redraw
    # and unscheduled redraws. This checks both backward smoothing and gap counts.
    branches = np.array([[0+0j, 1j], [1+1j, 1+0j]])
    iq = np.array([.1+.1j, .6+.9j, .95+.8j, .2+.8j])
    fs, rate = 1000, 70
    widths = np.broadcast_to(sigma, branches.shape)
    result = decode(iq, fs, .0013, on_time_s=.00005, off_time_s=.03,
                    branch_iq=branches, noise_sigma=sigma, mean_led_flips=0,
                    quiescent_rate_hz=rate, charge_jump_rate_hz=40,
                    led_reset_probability=edge_probability, return_charge=True,
                    return_charge_index=True)
    toggle = -.5*np.expm1(-2*rate/fs)
    charge_sum = np.zeros((len(iq), 2))
    odd_sum = np.zeros(len(iq)-1)
    total = 0.
    best_weight = -1.
    for trajectory in product(range(4), repeat=len(iq)):
        parity, charge = np.divmod(trajectory, 2)
        residual = iq - branches[parity, charge]
        local_sigma = widths[parity, charge]
        density = np.exp(-.5*(abs(residual)/local_sigma)**2) / local_sigma**2
        weight = density.prod()/4
        changes = np.diff(parity) != 0
        weight *= np.where(changes, toggle, 1-toggle).prod()
        reset = 1 - np.exp(-40/fs) * np.array([1., 1.-edge_probability, 1.])
        weight *= (reset/2 + (1-reset)*(np.diff(charge)==0)).prod()
        if weight > best_weight:
            best_weight = weight
            best_calls = (np.flatnonzero(changes) + .5)/fs
        odd_sum += weight*changes
        charge_sum[np.arange(len(iq)), charge] += weight
        total += weight
    odds = odd_sum/total
    lam = rate/fs
    np.testing.assert_allclose(result.expected_counts.sum(axis=1),
                               lam*((1-odds)*np.tanh(lam)+odds/np.tanh(lam)))
    np.testing.assert_allclose(result.charge_posterior, charge_sum/total)
    np.testing.assert_array_equal(result.charge_index, charge_sum.argmax(axis=1))
    np.testing.assert_array_equal(result.flip_times, best_calls)


def check_pulse_and_calls():
    # Flat, indistinguishable branches leave the event intensity equal to its prior.
    kwargs = dict(sample_rate=10000, first_pulse_time_s=.002031,
                  on_time_s=.000047, off_time_s=.2, noise_sigma=.1,
                  branch_iq=np.zeros((2, 3)), quiescent_rate_hz=0,
                  mean_led_flips=2., return_charge=True)
    trace = np.zeros((400, 2))
    result = decode(trace, call_budget=3, tolerance_s=.0002, return_charge_index=True, **kwargs)
    np.testing.assert_allclose(result.expected_counts.sum(), 2., atol=1e-11)
    assert result.expected_counts.ravel()[:162].sum() == 0
    assert len(result.flip_times) == 3 and np.all(np.diff(result.flip_times) >= .0004-1e-14)
    np.testing.assert_allclose(result.charge_posterior, 1/3)
    np.testing.assert_array_equal(result.charge_index, np.zeros(len(trace), dtype=int))
    kwargs.update(first_pulse_time_s=1.)
    quiet = decode(trace, min_expected_count=.01, align_iq=True, **kwargs)
    assert quiet.flip_times.size == 0 and quiet.expected_counts.sum() == 0


def check_charge_grid_size():
    for n_charge in (7, 30, 65):
        centers = np.arange(n_charge)
        branches = np.stack([centers, centers + 2j])
        # Exercise the last column in each parity row and a single known flip.
        iq = np.repeat(branches[:, -1], 8)
        for timing in (dict(led_reset_probability=0., mean_led_flips=0.),
                       dict(first_pulse_time_s=.004, on_time_s=.001, off_time_s=.03)):
            result = decode(iq, 1000, branch_iq=branches, noise_sigma=.05,
                            return_charge=True, **timing)
            np.testing.assert_array_equal(result.flip_times, [.0075])
            assert result.charge_posterior.shape == (len(iq), n_charge)
            np.testing.assert_allclose(result.charge_posterior[:, -1], 1.)


def check_charge_index_trace():
    # Charge changes at sample 8. Only parity changes at sample 16.
    branches = np.array([[0j, 2+0j], [1j, 2+1j]])
    iq = np.repeat([0j, 2+0j, 2+1j], 8)
    expected = np.repeat([0, 1, 1], 8)
    kwargs = dict(sample_rate=1000, branch_iq=branches, noise_sigma=.05,
                  first_pulse_time_s=.0075, on_time_s=.001, off_time_s=.03)
    for policy in [{}, dict(call_budget=2), dict(min_expected_count=.4)]:
        baseline = decode(iq, **kwargs, **policy)
        indexed = decode(iq, return_charge_index=True, **kwargs, **policy)
        assert baseline.charge_index is None and indexed.charge_posterior is None
        assert np.issubdtype(indexed.charge_index.dtype, np.integer)
        np.testing.assert_array_equal(indexed.charge_index, expected)
        np.testing.assert_array_equal(indexed.flip_times, baseline.flip_times)
        np.testing.assert_array_equal(indexed.expected_counts, baseline.expected_counts)


def check_noise_inputs():
    branches = np.array([[0j, 2+1j], [-1j, 3-2j]])
    data = np.repeat(branches.ravel(), 12) + .1j
    kwargs = dict(sample_rate=10000, first_pulse_time_s=.001,
                  on_time_s=.00005, off_time_s=.03, branch_iq=branches,
                  call_budget=2, return_charge=True)
    for align in (False, True):
        shared = decode(data, noise_sigma=.3, align_iq=align, **kwargs)
        same_grid = decode(data, noise_sigma=np.full((2, 2), .3), align_iq=align, **kwargs)
        np.testing.assert_allclose(shared.expected_counts, same_grid.expected_counts)
        np.testing.assert_allclose(shared.charge_posterior, same_grid.charge_posterior)
        np.testing.assert_array_equal(shared.flip_times, same_grid.flip_times)
    for bad in ([.3, .4], [[.3], [.4]], [[.3, .4], [.2, 0]],
                [[.3, np.nan], [.2, .1]], np.inf, -.2, .3j):
        with np.testing.assert_raises_regex(ValueError, "noise_sigma"):
            decode(data, noise_sigma=bad, **kwargs)


def check_alignment():
    from qpd.reconstruction.led_physics import _align

    # Well-separated clusters have known assignments. A small dilation leaves
    # the rigid-fit angle intact but shifts its optimal translation according
    # to the precision-weighted (rather than uniform) centroid.
    branches = np.array([[0j, 3+1j], [8+1j, 9+5j]])
    widths = np.array([[.04, .08], [.10, .13]])
    rotation = np.exp(.4j)
    trace = np.repeat(1.01 * rotation * branches.ravel() + (2-3j), 8)
    centroid = np.average(branches, weights=1/widths**2)
    expected = np.repeat(1.01 * branches.ravel() - .01 * centroid, 8)
    np.testing.assert_allclose(_align(trace, branches, widths), expected, atol=1e-9)


def check_led_resets():
    from qpd.reconstruction.led_physics import _redraw_probabilities

    times = np.arange(4) / 1000
    # Two rises between sample 0 and 1; a third exactly on sample 2.
    rises = np.array([.0002, .0008, .002])
    for prob in [0., .4, 1.]:
        redraw = _redraw_probabilities(times, rises, 40., prob)
        expected = 1 - np.exp(-.04) * (1 - prob)**np.array([2, 1, 0])
        np.testing.assert_allclose(redraw[1:], expected)

    branches = np.array([[0j, 2+0j], [1j, 2+1j]])
    iq = np.repeat([0j, 2+0j, 2+1j, 1j], 8)
    kwargs = dict(sample_rate=1000, mean_led_flips=0., branch_iq=branches,
                  noise_sigma=.15, return_charge=True)
    schedule = dict(first_pulse_time_s=.0075, on_time_s=.001, off_time_s=.015)
    for policy in [{}, dict(call_budget=2), dict(min_expected_count=.4)]:
        quiet = decode(iq, led_reset_probability=0., **kwargs, **policy)
        with_clock = decode(iq, led_reset_probability=0., **schedule, **kwargs, **policy)
        default = decode(iq, **schedule, **kwargs, **policy)
        certain = decode(iq, led_reset_probability=1., **schedule, **kwargs, **policy)
        for a, b in [(quiet, with_clock), (default, certain)]:
            for field in ('flip_times', 'charge_posterior', 'expected_counts'):
                np.testing.assert_array_equal(getattr(a, field), getattr(b, field))
    for bad in [-.1, 1.1, np.nan, np.inf, [.5]]:
        with np.testing.assert_raises_regex(ValueError, 'led_reset_probability'):
            decode(iq, led_reset_probability=bad, **kwargs)
    for mean, prob in [(0., .5), (1., 0.)]:
        with np.testing.assert_raises_regex(ValueError, 'first_pulse_time_s'):
            decode(iq, 1000, branch_iq=branches, noise_sigma=.15,
                   led_reset_probability=prob, mean_led_flips=mean)


if __name__ == "__main__":
    check_posterior(.4)
    check_posterior(np.array([[.22, .7], [.48, .32]]))
    for probability in (0., .35):
        check_posterior(.4, probability)
    check_led_resets()
    check_charge_grid_size()
    check_charge_index_trace()
    check_noise_inputs()
    check_alignment()
    check_pulse_and_calls()
    print("LED physics decoder checks passed.")
