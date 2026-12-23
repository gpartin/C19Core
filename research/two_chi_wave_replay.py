"""Replay the exact two-chi reference family with native centered updates."""

import numpy as np

from area_long_wave_replay import acceleration, exact_spatial
from operational_scale_replay import CHI0, DT, rotated_phase


def replay(size, psi_density, probe_density, counterpropagating=True):
    theta = 2*np.pi/size
    direct = 48*np.sin(theta/2)**2
    doubled = 48*np.sin(theta)**2
    density = 256
    well = 3*(density-CHI0**2)**5/CHI0**8
    ref_area = 0 if counterpropagating else direct
    probe_area = doubled if counterpropagating else direct
    rates = (
        psi_density+density+(probe_density*probe_area+(density-probe_density)*ref_area)/CHI0**2,
        psi_density+well+direct+psi_density*probe_area/CHI0**2,
        psi_density+well+direct+psi_density*ref_area/CHI0**2,
    )
    psi_step, probe_step, ref_step = map(rotated_phase, rates)
    wave = np.exp(1j*theta*np.arange(size))[:, None, None]

    def layer(n):
        # All 18 native offsets contribute. Transverse translation symmetry
        # lets a single y/z plane value represent the rest of the 3D lattice.
        state = np.zeros((2, 3, size, 1, 1), dtype=complex)
        psi_wave = wave if counterpropagating else 1
        ref_wave = wave.conj() if counterpropagating else wave
        state[0, 0] = np.sqrt(psi_density)*psi_step**n*psi_wave
        state[1, 1] = np.sqrt(probe_density)*probe_step**n*wave
        state[1, 2] = np.sqrt(density-probe_density)*ref_step**n*ref_wave
        return state

    old, now = layer(0), layer(1)
    area = acceleration(now, exact_spatial)-acceleration(now, exact_spatial, area=False)
    assert np.max(np.abs(area[0])) > 0 and np.max(np.abs(area[1])) > 0
    # The time unit is the squared ruler chord times the normalized
    # reference-wave chord. Read both from native fields at startup.
    beat_space = now[1, 1, :, 0, 0]*now[1, 2, :, 0, 0].conj()
    if not counterpropagating:
        beat_space = now[1, 1, :, 0, 0]**2
    ruler = 12*abs(beat_space[1]/beat_space[0]-1)**2
    clock = abs(now[1, 2, 0, 0, 0]/old[1, 2, 0, 0, 0]-1)
    measured_tick = ruler*clock
    assert abs(ruler-doubled) < 1e-12
    steps = round(1/measured_tick)
    for _ in range(1, steps):
        old, now = now, 2*now-old+DT**2*acceleration(now, exact_spatial)
    error = np.max(np.abs(now-layer(steps)))
    assert error < 1e-8, error
    chi_phase = np.angle(now[1, 1, 0, 0, 0]/now[1, 2, 0, 0, 0])
    return now[0, 0, 0, 0, 0], chi_phase, measured_tick*steps, error


if __name__ == "__main__":
    _, symmetric, _, error = replay(24, 4, 64, counterpropagating=False)
    assert abs(symmetric) < 1e-9
    print(f"symmetric chi beat={symmetric:.3e}, replay error={error:.2e}")
    for size in (24, 48, 96):
        p1, c1, t1, e1 = replay(size, 4, 64)
        p2, _, t2, e2 = replay(size, 4, 128)
        _, c3, t3, e3 = replay(size, 6, 64)
        assert abs(t1-t2) < 1e-12
        psi_response = np.angle(p2*p1.conj())/t1
        chi_response = c3/t3-c1/t1
        assert abs(psi_response) > 1e-4 and abs(chi_response) > 1e-4
        print(f"N={size:2d}, Psi shift={psi_response:.7f}, chi beat={c1/t1:.7f}, "
              f"chi shift={chi_response:.7f}, max replay error={max(e1,e2,e3):.2e}", flush=True)
