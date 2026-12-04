"""Regression checks for calibrated LED smoothing. Run from the repository root."""
from itertools import product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from qpd.reconstruction import reconstruct_parity_flips_led_physics as decode


def check_posterior(sigma):
    # Enumerate joint states on a short trace with an off-grid scheduled redraw
    # and unscheduled redraws. This checks both backward smoothing and gap counts.
    branches = np.array([[0+0j, 1j], [1+1j, 1+0j]])
    iq = np.array([.1+.1j, .6+.9j, .95+.8j, .2+.8j])
    fs, rate = 1000, 70
    widths = np.broadcast_to(sigma, branches.shape)
    result = decode(iq, fs, .0013, on_time_s=.00005, off_time_s=.03,
                    branch_iq=branches, noise_sigma=sigma, mean_led_flips=0,
                    quiescent_rate_hz=rate, charge_jump_rate_hz=40,
                    call_budget=0, return_charge=True)
    toggle = -.5*np.expm1(-2*rate/fs)
    charge_sum = np.zeros((len(iq), 2))
    odd_sum = np.zeros(len(iq)-1)
    total = 0.
    for trajectory in product(range(4), repeat=len(iq)):
        parity, charge = np.divmod(trajectory, 2)
        residual = iq - branches[parity, charge]
        local_sigma = widths[parity, charge]
        density = np.exp(-.5*(abs(residual)/local_sigma)**2) / local_sigma**2
        weight = density.prod()/4
        changes = np.diff(parity) != 0
        weight *= np.where(changes, toggle, 1-toggle).prod()
        reset = np.array([-np.expm1(-40/fs), 1., -np.expm1(-40/fs)])
        weight *= (reset/2 + (1-reset)*(np.diff(charge)==0)).prod()
        odd_sum += weight*changes
        charge_sum[np.arange(len(iq)), charge] += weight
        total += weight
    odds = odd_sum/total
    lam = rate/fs
    np.testing.assert_allclose(result.expected_counts.sum(axis=1),
                               lam*((1-odds)*np.tanh(lam)+odds/np.tanh(lam)))
    np.testing.assert_allclose(result.charge_posterior, charge_sum/total)
    assert result.flip_times.size == 0


def check_pulse_and_calls():
    # Flat, indistinguishable branches leave the event intensity equal to its prior.
    kwargs = dict(sample_rate=10000, first_pulse_time_s=.002031,
                  on_time_s=.000047, off_time_s=.2, noise_sigma=.1,
                  branch_iq=np.zeros((2, 3)), quiescent_rate_hz=0,
                  mean_led_flips=2., return_charge=True)
    trace = np.zeros((400, 2))
    result = decode(trace, call_budget=3, tolerance_s=.0002, **kwargs)
    np.testing.assert_allclose(result.expected_counts.sum(), 2., atol=1e-11)
    assert result.expected_counts.ravel()[:162].sum() == 0
    assert len(result.flip_times) == 3 and np.all(np.diff(result.flip_times) >= .0004-1e-14)
    np.testing.assert_allclose(result.charge_posterior, 1/3)
    kwargs.update(first_pulse_time_s=1.)
    quiet = decode(trace, min_expected_count=.01, align_iq=True, **kwargs)
    assert quiet.flip_times.size == 0 and quiet.expected_counts.sum() == 0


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


if __name__ == "__main__":
    check_posterior(.4)
    check_posterior(np.array([[.22, .7], [.48, .32]]))
    check_noise_inputs()
    check_alignment()
    check_pulse_and_calls()
    print("LED physics decoder checks passed.")
