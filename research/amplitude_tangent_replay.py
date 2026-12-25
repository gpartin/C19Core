"""Compare the exact V3.7 linearized ripple with nonlinear native histories."""

import numpy as np

from area_long_wave_replay import density, exact_spatial
from operational_scale_replay import CHI0, DT
from phase_modulation_replay import read_ripple, replay, ripple_setup

CHANNELS = ((0, 0), (1, 1), (1, 2))


def tangent_force(state, variation):
    # The polarized exact sector has three complex entries. An off-axis
    # variation is outside the readout certified by this test.
    a, b, c = state[0, 0], state[1, 1], state[1, 2]
    da, db, dc = variation[0, 0], variation[1, 1], variation[1, 2]
    p, s = density(state[0]), density(state[1])
    dp = 2*np.real(da*a.conj())
    ds = 2*np.real(db*b.conj()+dc*c.conj())
    wa, wc = exact_spatial(b*a), exact_spatial(c*a)
    dwa = exact_spatial(db*a+b*da)
    dwc = exact_spatial(dc*a+c*da)
    well = 3*(s-CHI0**2)**5/CHI0**8
    slope = 15*(s-CHI0**2)**4/CHI0**8
    derivative = np.zeros_like(state)
    derivative[0, 0] = (
        -(dp+ds)*a-(p+s)*da
        + (db.conj()*wa+b.conj()*dwa+dc.conj()*wc+c.conj()*dwc)/CHI0**2
    )
    derivative[1, 1] = (
        -(dp+slope*ds)*b-(p+well)*db+exact_spatial(db)
        + (da.conj()*wa+a.conj()*dwa)/CHI0**2
    )
    derivative[1, 2] = (
        -(dp+slope*ds)*c-(p+well)*dc+exact_spatial(dc)
        + (da.conj()*wc+a.conj()*dwc)/CHI0**2
    )
    return derivative


def tangent_replay(size, mode):
    layer, phase_tangent, tick = ripple_setup(size, mode, localized=True)
    previous = phase_tangent*layer(0)
    current = phase_tangent*layer(1)
    steps = round(1/tick)
    for n in range(1, steps):
        previous, current = current, 2*current-previous+DT**2*tangent_force(layer(n), current)
    region = slice(size//4, size//4+1)
    return np.array(read_ripple(layer(steps), current, region))


def relative_components(variation, base):
    z = np.stack([(variation[k]/base[k]).ravel() for k in CHANNELS], axis=1)
    return np.concatenate((z.real, z.imag), axis=1)


def centered_symbol(size, layer):
    """Fourier matrices of the exact tangent recurrence in carrier coordinates."""
    old, now, following = (layer(n) for n in range(3))
    kernel = np.zeros((size, 6, 6))
    previous_layer = np.zeros((6, 6))
    for component in range(6):
        key = CHANNELS[component % 3]
        weight = 1j if component >= 3 else 1
        perturbation = np.zeros_like(now)
        perturbation[key][0, 0, 0] = weight*now[key][0, 0, 0]
        update = 2*perturbation+DT**2*tangent_force(now, perturbation)
        kernel[:, :, component] = relative_components(update, following)
        perturbation.fill(0)
        perturbation[key][0, 0, 0] = weight*old[key][0, 0, 0]
        previous_layer[:, component] = relative_components(-perturbation, following)[0]
    symbol = np.zeros((size, 12, 12), dtype=complex)
    symbol[:, :6, :6] = np.fft.fft(kernel, axis=0)
    symbol[:, :6, 6:] = previous_layer
    symbol[:, 6:, :6] = np.eye(6)
    return symbol


def spectral_replay(size, mode, elapsed=1):
    layer, phase_tangent, tick = ripple_setup(size, mode, localized=True)
    symbol = centered_symbol(size, layer)
    steps = round(elapsed/tick)
    original = relative_components(phase_tangent*layer(0), layer(0))
    coefficients = np.fft.fft(np.concatenate((original, original), axis=1), axis=0)
    # Both launch layers have the same carrier-relative infinitesimal phase.
    following = np.linalg.matrix_power(symbol, steps-1) @ coefficients[..., None]
    response = np.fft.ifft(following[:, :6, 0], axis=0).real
    z = response[:, :3]+1j*response[:, 3:]
    q = layer(steps)
    variation = np.zeros_like(q)
    for column, key in enumerate(CHANNELS):
        variation[key] = q[key]*z[:, column, None, None]
    eigenvalues = np.max(np.abs(np.linalg.eigvals(symbol)), axis=1)
    return np.array(read_ripple(q, variation, slice(size//4, size//4+1))), eigenvalues, tick


if __name__ == "__main__":
    for n in (48, 96, 144, 192, 288, 384):
        for mode, channel in (("psi", 1), ("chi_beat", 0)):
            forecast, gain, tick = spectral_replay(n, mode)
            if n <= 288:
                tangent = tangent_replay(n, mode)
                large = np.array(replay(n, mode, 1e-5, localized=True))
                small = np.array(replay(n, mode, 5e-6, localized=True))
                temporal_error = np.max(np.abs(forecast-tangent))
                nonlinear_error = np.max(np.abs(tangent-small))
                if n <= 192:
                    assert temporal_error < 1e-6 and nonlinear_error < 1e-5
                print(f"N={n} {mode} errors Fourier/time={temporal_error:.2e}, "
                      f"nonlinear/time={np.max(np.abs(tangent-large)):.2e},{nonlinear_error:.2e}",
                      flush=True)
            print(f"N={n} {mode} cross={forecast[channel]:.8g} amplitudes={forecast[3:]} "
                  f"gain={gain.max():.8g} log_gain/slow_unit={np.log(gain.max())/tick:.5g} "
                  f"first_mode_log_gain/slow_unit={np.log(gain[1])/tick:.5g}",
                  flush=True)
            if n >= 288:
                # Diagnostic timing only. A single spatial ruler chord
                # replaces its square in the clock normalization.
                shorter = np.sqrt(48)*np.sin(2*np.pi/n)
                short_forecast, _, _ = spectral_replay(n, mode, shorter)
                short_run = np.array(replay(n, mode, 5e-6, localized=True, elapsed=shorter))
                short_error = np.max(np.abs(short_forecast-short_run))
                assert short_error < 1e-5
                print(f"N={n} {mode} shorter clock error={short_error:.2e} "
                      f"first_mode_log_gain/short_unit={np.log(gain[1])*shorter/tick:.5g}",
                      flush=True)
