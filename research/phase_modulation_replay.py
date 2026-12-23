"""Launch phase-only ripples in the exact counterpropagating V3.7 history."""

import numpy as np

from area_long_wave_replay import acceleration, exact_spatial
from operational_scale_replay import CHI0, DT, rotated_phase


def ripple_setup(size, mode, localized=False):
    theta = 2*np.pi/size
    phase = theta*np.arange(size)[:, None, None]
    wave = np.exp(1j*phase)
    ripple = np.cos(phase)
    if localized:
        distance = np.abs(np.angle(wave))
        ripple = np.where(distance < np.pi/3, np.cos(1.5*distance)**4, 0)
    p, b, c = 4, 64, 192
    l = 48*np.sin(theta/2)**2
    d = 48*np.sin(theta)**2
    well = 3*(b+c-CHI0**2)**5/CHI0**8
    ref = p+well+l
    psi_z, probe_z, ref_z = map(rotated_phase, (p+b+c+b*d/CHI0**2, ref+p*d/CHI0**2, ref))
    turn = {
        "psi": (1, 0, 0),
        "chi_beat": (0, 0.5, -0.5),
        "common_chi": (0, 1, 1),
    }[mode]

    def layer(n, amount=0):
        q = np.zeros((2, 3, size, 1, 1), dtype=complex)
        q[0, 0] = np.sqrt(p)*psi_z**n*wave*np.exp(1j*amount*turn[0]*ripple)
        q[1, 1] = np.sqrt(b)*probe_z**n*wave*np.exp(1j*amount*turn[1]*ripple)
        q[1, 2] = np.sqrt(c)*ref_z**n*wave.conj()*np.exp(1j*amount*turn[2]*ripple)
        return q

    q0, q1 = layer(0), layer(1)
    beat_space = q1[1, 1, :, 0, 0]*q1[1, 2, :, 0, 0].conj()
    ruler = 12*abs(beat_space[1]/beat_space[0]-1)**2
    clock_tick = abs(q1[1, 2, 0, 0, 0]/q0[1, 2, 0, 0, 0]-1)
    phase_tangent = np.zeros_like(q0)
    phase_tangent[0, 0] = 1j*turn[0]*ripple
    phase_tangent[1, 1] = 1j*turn[1]*ripple
    phase_tangent[1, 2] = 1j*turn[2]*ripple
    return layer, phase_tangent, ruler*clock_tick


def read_ripple(base, tangent, region):
    psi = tangent[0, 0]/base[0, 0]
    probe = tangent[1, 1]/base[1, 1]
    reference = tangent[1, 2]/base[1, 2]
    return tuple(float(np.max(np.abs(value[region]))) for value in
                 (psi.imag, (probe-reference).imag, reference.imag,
                  psi.real, probe.real, reference.real))


def replay(size, mode, amplitude=1e-5, localized=False, elapsed=1):
    layer, _, tick = ripple_setup(size, mode, localized)
    q1 = layer(1)
    steps = round(elapsed/tick)

    def evolve(amount):
        old, now = layer(0, amount), layer(1, amount)
        assert np.max(np.abs(np.abs(now)-np.abs(q1))) < 1e-12
        for _ in range(1, steps):
            old, now = now, 2*now-old+DT**2*acceleration(now, exact_spatial)
        return now

    positive, negative = evolve(amplitude), evolve(-amplitude)
    base = layer(steps)
    tangent = (positive-negative)/(2*amplitude)
    region = slice(size//4, size//4+1) if localized else slice(None)
    return read_ripple(base, tangent, region)


def winding_replay(size):
    theta = 2*np.pi/size
    wave = np.exp(1j*theta*np.arange(size))[:, None, None]
    l, d, e = (48*np.sin(m*theta/2)**2 for m in (1, 2, 3))
    p, b, c = 4, 64, 192
    k = p+3*(b+c-CHI0**2)**5/CHI0**8
    base_rates = (p+b+c+b*d/CHI0**2, k+l+p*d/CHI0**2, k+l)
    twist_rates = (p+b+c+(b*e+c*l)/CHI0**2, k+d+p*e/CHI0**2, k+p*l/CHI0**2)

    def layer(n, twist):
        q = np.zeros((2, 3, size, 1, 1), dtype=complex)
        z_psi, z_probe, z_ref = map(rotated_phase, twist_rates if twist else base_rates)
        q[0, 0] = np.sqrt(p)*z_psi**n*wave
        q[1, 1] = np.sqrt(b)*z_probe**n*(wave**2 if twist else wave)
        q[1, 2] = np.sqrt(c)*z_ref**n*(1 if twist else wave.conj())
        return q

    a0, a1 = layer(0, False), layer(1, False)
    b0 = layer(0, True)
    assert np.max(np.abs(a0[0]-b0[0])) < 1e-12
    assert np.max(np.abs(a0[1, 1]*a0[1, 2].conj()-b0[1, 1]*b0[1, 2].conj())) < 1e-12
    assert np.max(np.abs(np.abs(a0)-np.abs(b0))) < 1e-12
    beat = a0[1, 1, :, 0, 0]*a0[1, 2, :, 0, 0].conj()
    tick = 12*abs(beat[1]/beat[0]-1)**2*abs(a1[1, 2, 0, 0, 0]/a0[1, 2, 0, 0, 0]-1)
    steps = round(1/tick)
    outputs = []
    for twist in (False, True):
        old, now = layer(0, twist), layer(1, twist)
        for _ in range(1, steps):
            old, now = now, 2*now-old+DT**2*acceleration(now, exact_spatial)
        assert np.max(np.abs(now-layer(steps, twist))) < 1e-8
        outputs.append(now[0, 0, 0, 0, 0])
    shift = np.angle(outputs[1]*outputs[0].conj())/(steps*tick)
    predicted = (5*b+c)/(4*CHI0**2)/(2*np.sqrt(p+b+c)
                                     *np.sqrt(1-DT**2*(p+b+c)/4)*np.sqrt(k))
    assert shift > 0
    return shift, predicted


if __name__ == "__main__":
    for n in (24, 48, 96, 144, 192):
        shift, predicted = winding_replay(n)
        print(f"N={n:2d} common winding: Psi phase rate={shift:.7f} limit={predicted:.7f}")
        if n <= 96:
            for ripple in ("psi", "chi_beat", "common_chi"):
                readout = replay(n, ripple)
                finer = replay(n, ripple, 5e-6)
                assert np.max(np.abs(np.array(readout)-finer)) < 1e-5
                values = " ".join(f"{x:.7f}" for x in finer)
                print(f"N={n:2d} launch={ripple:10s} phase(psi,beat,ref), amplitude(psi,probe,ref) {values}",
                      flush=True)
        for ripple, receiver in (("psi", 1), ("chi_beat", 0)):
            readout = replay(n, ripple, localized=True)[receiver]
            finer = replay(n, ripple, 5e-6, localized=True)[receiver]
            assert abs(readout-finer) < 1e-5
            print(f"N={n:2d} local {ripple:10s} companion phase at quarter cycle={finer:.7e}", flush=True)
