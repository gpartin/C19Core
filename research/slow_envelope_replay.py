"""Track the relative Ψ phase and the χ clock during exact V3.7 updates."""

import numpy as np

from area_long_wave_replay import acceleration, exact_spatial
from operational_scale_replay import CHI0, DT, rotated_phase


def replay(size, longer, traveling_chi):
    theta = 2*np.pi/size
    direct = 48*np.sin(theta/2)**2 if traveling_chi else 0.0
    clock_area = direct
    probe_area = 48*np.sin(theta if traveling_chi else theta/2)**2
    density = 100 if traveling_chi else 324
    slow = theta**2
    well = 3*(density-CHI0**2)**5/CHI0**8
    load = slow-direct-well
    p = load/(2*(1+clock_area/CHI0**2))
    q = load/(2*(1+probe_area/CHI0**2))
    r0 = p+q+density*(1+clock_area/CHI0**2)
    r1 = p+q+density*(1+probe_area/CHI0**2)
    z0, z1, zc = map(rotated_phase, (r0, r1, slow))
    phase = np.exp(1j*theta*np.arange(size))[:, None, None]

    def layer(n):
        # The y and z components of the spatial profile are constant.
        # Every C19 offset still contributes with its full native weight.
        state = np.zeros((2, 3, size, 1, 1), dtype=complex)
        state[0, 1] = np.sqrt(p)*z0**n
        state[0, 2] = np.sqrt(q)*z1**n*phase
        state[1, 0] = np.sqrt(density)*zc**n
        if traveling_chi:
            state[1, 0] *= phase
        return state

    old, now = layer(0), layer(1)
    area = acceleration(now, exact_spatial)-acceleration(now, exact_spatial, area=False)
    assert np.all(np.max(np.abs(area), axis=(1, 2, 3, 4)) > 0)
    if traveling_chi:
        assert np.max(np.abs(exact_spatial(now[1]))) > 0
    # On the longer trial, hold theta squared times native time fixed.
    # Otherwise stop after the same measured χ phase has elapsed.
    dt_report = DT*theta**2 if longer else np.angle(now[1, 0, 0, 0, 0]/old[1, 0, 0, 0, 0])
    steps = round(1/dt_report)
    for _ in range(1, steps):
        old, now = now, 2*now-old+DT**2*acceleration(now, exact_spatial)
    analytical_error = np.max(np.abs(now-layer(steps)))
    assert analytical_error < 1e-8, analytical_error
    relative = now[0, 2, 0, 0, 0]*now[0, 1, 0, 0, 0].conj()
    beat = np.angle(relative)
    clock = steps*np.angle(now[1, 0, 0, 0, 0]/old[1, 0, 0, 0, 0])
    return beat, clock, analytical_error


if __name__ == "__main__":
    for traveling_chi in (False, True):
        previous = None
        for size in (8, 16, 32, 48):
            beat, clock, error = replay(size, False, traveling_chi)
            long_beat, long_clock, long_error = replay(size, True, traveling_chi)
            print(f"traveling_chi={traveling_chi} N={size:2d}: "
                  f"chi={clock:.5f} psi_beat={beat:.7f}, "
                  f"long_chi={long_clock:.5f} long_psi_beat={long_beat:.7f}, "
                  f"history_error={max(error, long_error):.1e}", flush=True)
            if previous is not None:
                assert abs(beat) < abs(previous[0]) and long_clock > previous[1]
            previous = beat, long_clock
