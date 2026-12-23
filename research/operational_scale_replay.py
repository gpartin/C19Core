"""Read the clock and ruler from exact V3.7 trajectories on periodic cubic arrays."""

import numpy as np

from area_long_wave_replay import acceleration, exact_spatial
from coarse_graining_replay import CHI0


DT = 1 / 64
CHI_DENSITY = 18**2


def rotated_phase(rate):
    return 1-DT**2*rate/2 + 1j*DT*np.sqrt(rate*(1-DT**2*rate/4))


def measure(old, now):
    # For equal occupations this is 1-Re(now*conj(old))/|old|^2.
    return np.abs(now-old)**2 / (2*np.abs(old)**2)


def run(size, slow_clock, traveling_chi=False):
    theta = 2*np.pi/size
    # The stencil coefficient is the on-axis C19 symbol obtained in Lean.
    spatial = 48*np.sin(theta/2)**2
    chi_spatial = spatial if traveling_chi else 0.0
    clock_area = chi_spatial
    ruler_area = 48*np.sin(theta)**2 if traveling_chi else spatial
    chi_density = 10**2 if traveling_chi else CHI_DENSITY
    chi_rate = theta**2 if slow_clock else 0.0
    available = chi_rate-chi_spatial-3*(chi_density-CHI0**2)**5/CHI0**8
    q = available/(2*(1+ruler_area/CHI0**2))
    p = available/(2*(1+clock_area/CHI0**2))
    clock_rate = p+q+chi_density*(1+clock_area/CHI0**2)
    ruler_rate = p+q+chi_density*(1+ruler_area/CHI0**2)
    phase = np.exp(1j*theta*np.arange(size))[:, None, None]

    def layer(n):
        state = np.zeros((2, 3, size, size, size), dtype=complex)
        state[0, 1] = np.sqrt(p)*rotated_phase(clock_rate)**n
        state[0, 2] = np.sqrt(q)*rotated_phase(ruler_rate)**n*phase
        state[1, 0] = np.sqrt(chi_density)*rotated_phase(chi_rate)**n
        if traveling_chi:
            state[1, 0] *= phase
        return state

    old, now = layer(0), layer(1)
    area = np.abs(acceleration(now, exact_spatial)-acceleration(now, exact_spatial, area=False))
    max_area = area.max(axis=(1, 2, 3, 4))
    if traveling_chi:
        assert np.abs(exact_spatial(now[1])).max() > 0
    error = 0.0
    for n in range(2, 10):
        old, now = now, 2*now-old+DT**2*acceleration(now, exact_spatial)
        error = max(error, np.abs(now-layer(n)).max())
    assert error < 1e-10 and np.all(max_area > 0)

    clock, ruler = measure(old[0, 1:, 0, 0, 0], now[0, 1:, 0, 0, 0])
    _, spatial_phase = np.angle(now[0, 2, [0, 1], 0, 0] / now[0, 2, 0, 0, 0])
    assert abs(spatial_phase-theta) < 1e-11
    normalized = ((ruler-clock)/clock, clock, ruler, error)
    if not slow_clock:
        return normalized
    chi = measure(old[1, 0, 0, 0, 0], now[1, 0, 0, 0, 0])
    assert chi > 0
    return ((ruler-clock)/chi, clock/chi, ruler/chi, error)


if __name__ == "__main__":
    before = None
    for size in (8, 16, 32, 48):
        stationary, _, _, stationary_error = run(size, False)
        corrected, rest, _, slow_error = run(size, True)
        print(f"N={size:2d}  detuning in Psi-clock units={stationary:.8g}  "
              f"area in slow-chi units={corrected:.8g}  rest in slow-chi units={rest:.8g}  "
              f"max history error={max(stationary_error, slow_error):.3g}", flush=True)
        if before is not None:
            assert stationary < before[0] and rest > before[1]
        before = stationary, rest
    for size in (8, 16, 32):
        corrected, rest, _, error = run(size, True, traveling_chi=True)
        print(f"N={size:2d}  traveling chi with spring active  area={corrected:.8g}  "
              f"rest={rest:.8g}  max history error={error:.3g}", flush=True)
