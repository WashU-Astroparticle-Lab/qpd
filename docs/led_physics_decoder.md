# Calibrated LED parity-flip reconstruction

Use this decoder when a readout calibration provides paired even and odd complex I/Q means on an equally weighted offset-charge grid. Both rows must refer to the same charges in the same order. Supply the single-sample noise standard deviation per quadrature in the same I/Q units. A scalar `noise_sigma` applies to every blob. For a calibration with different blob widths, pass `noise_sigma=np.stack([sigma_even, sigma_odd])`, with one positive width per charge bin in each row, in the same order as `branch_iq`. Each blob is circular in I/Q. Both smoothing and optional alignment use these widths.

```python
import numpy as np
from qpd.reconstruction import reconstruct_parity_flips_led_physics

result = reconstruct_parity_flips_led_physics(
    I + 1j*Q, sample_rate=10_000, first_pulse_time_s=0.010,
    on_time_s=50e-6, off_time_s=30e-3,
    branch_iq=np.stack([even_iq, odd_iq]), noise_sigma=sigma_iq,
    led_reset_probability=1.0,
    return_charge=True, return_charge_index=True,
)
flip_times = result.flip_times         # seconds from sample zero
charge_mass = result.charge_posterior  # [sample, charge bin]
charge_index = result.charge_index     # [sample], aligned with I and Q
```

At sample `k`, `charge_index[k]` is the zero-based column of `branch_iq` with the largest smoothed charge probability after summing over even and odd parity. An exact tie selects the lowest tied index. This estimate is available with every flip-timing policy. Request `return_charge_index=True` alone to keep just the index trace, or also request `return_charge=True` to inspect competing bins. Both outputs are opt-in.

The target for future calibrations is 30 charge bins per parity. This gives `branch_iq.shape == (2, 30)` and 60 joint states. The decoder takes the bin count from the calibration, so changing the grid requires no separate decoder setting.

By default the decoder returns the midpoints of gaps where parity changes on the most likely joint charge/parity path (Viterbi). To select posterior windows instead, supply a maximum `call_budget` or a positive `min_expected_count`. The latter is an expected number of flips in a timing window and can exceed one. Calibrate a standalone threshold on independent active and zero-LED records.

At each rising edge, the LED independently redraws the charge with probability `led_reset_probability` (default 1). On a redraw every charge bin, including the current one, is equally likely. Otherwise the edge leaves charge alone. Background Poisson jumps can occur in every gap. For a gap of duration `dt` with `m` rises, the probability of no redraw from either source is `exp(-charge_jump_rate_hz * dt) * (1 - led_reset_probability)**m`.

For a non-LED record, omit the pulse schedule and disable both LED effects:

```python
result = reconstruct_parity_flips_led_physics(
    I + 1j*Q, sample_rate=10_000, branch_iq=np.stack([even_iq, odd_iq]),
    noise_sigma=sigma_iq, led_reset_probability=0.0, mean_led_flips=0.0,
)
```

The flip rate combines quiescent flips with a Poisson yield at each pulse, distributed in time by uniform excitation during ON and a nonnegative-conditioned exponentially modified Gaussian delay. Defaults correspond to one mean LED flip per pulse, a quiet rate of 20 Hz, and a charge redraw rate of 100 per minute. These are model assumptions. The estimator uses the supplied schedule and does not know the realized charge or event history.

Forward–backward inference averages over both charge and parity. `expected_counts[k]` contains eight subinterval expectations between samples k and k+1, including even-multiplicity flips invisible in the sampled parity. The optional window policy greedily covers disjoint windows of width approximately twice the requested tolerance. Close flips can compete for a window. The optional charge posterior can have multiple modes. With `align_iq=True` the decoder estimates one rigid rotation and translation per record. Input already in the calibration frame needs no alignment.

The likelihood assumes instantaneous parity sampling and independent Gaussian I/Q noise with equal variance in each quadrature. Sample averaging, coloured noise, drift during a record or calibration errors can change the operating point on an instrument.

Working memory grows with samples times charge bins. Run the focused check with `python checks/check_led_physics.py`.
