"""Replay the V3.7 long-wave certificate on a periodic 3D occupied profile."""

from itertools import product

import numpy as np
from scipy.integrate import solve_ivp


OFFSETS = [
    (offset, 3 - sum(map(abs, offset)))
    for offset in product((-1, 0, 1), repeat=3)
    if 1 <= sum(map(abs, offset)) <= 2
]
AXES = (0, 1, 2)
CHI0 = 19
TIME = 0.14


def onsite(p, c):
    return -(p * p + c * c) * p, -(p * p + 3 * (c * c - CHI0**2)**5 / CHI0**8) * c


def native_force(p, c):
    fp, fc = onsite(p, c)
    for offset, weight in OFFSETS:
        fc += 2 * weight * (np.roll(c, offset, axis=AXES) - c)
    return np.stack((fp, fc))


def energy(q, velocity):
    p, c = q
    local = (c * c - CHI0**2)**6 / (4 * CHI0**8) + (c * p)**2 / 2 + p**4 / 4
    spring = sum(weight * (np.roll(c, offset, axis=AXES) - c)**2 / 2
                 for offset, weight in OFFSETS)
    return np.mean(local + spring + np.sum(velocity**2, axis=0) / 2)


def run(size, step_multiplier=1):
    x, y, z = np.meshgrid(*([2 * np.pi * np.arange(size) / size] * 3), indexing="ij")
    # Both fields are occupied, with variations along every axis and mixed directions.
    q = np.stack((0.28 + 0.07 * np.sin(x) * np.cos(y + z),
                  18.8 + 0.12 * np.cos(x + y) + 0.05 * np.sin(z)))
    v = np.stack((0.09 * np.sin(y - z), 0.03 * np.cos(x + z)))
    layout = (4, size, size, size)
    initial = np.concatenate((q, v)).ravel()
    freq = 2 * np.pi * np.fft.fftfreq(size, 1 / size)
    lap = -(freq[:, None, None]**2 + freq[None, :, None]**2 + freq[None, None, :]**2)
    steps = size**2 * step_multiplier
    h = TIME / steps

    def reference(end, spring_factor):
        def rhs(_, flat):
            p, c, vp, vc = flat.reshape(layout)
            fp, fc = onsite(p, c)
            if spring_factor:
                fc += spring_factor * np.fft.ifftn(lap * np.fft.fftn(c)).real
            return np.stack((vp, vc, fp, fc)).ravel()

        solution = solve_ivp(rhs, (0, end), initial, method="DOP853", rtol=2e-13, atol=2e-14)
        if not solution.success:
            raise RuntimeError(solution.message)
        return solution.y[:, -1].reshape(layout)[:2]

    old = reference(-h, 12 / size**2)
    previous_velocity = (q - old) / h
    accel = native_force(*q)
    e0 = energy(q, previous_velocity + h * accel / 2)
    max_drift = 0.0
    for _ in range(steps):
        previous_velocity += h * accel
        q += h * previous_velocity
        accel = native_force(*q)
        max_drift = max(max_drift, abs(energy(q, previous_velocity + h * accel / 2) / e0 - 1))

    corrected = reference(TIME, 12 / size**2)
    local = reference(TIME, 0)
    diff = np.abs(q - corrected)
    coarse = np.abs((q - corrected).reshape(2, 2, size//2, 2, size//2, 2, size//2)
                    .mean(axis=(2, 4, 6)))
    return np.array([diff.max(axis=(1, 2, 3)),
                     coarse.max(axis=(1, 2, 3)),
                     np.abs(q - local).max(axis=(1, 2, 3))]), max_drift


if __name__ == "__main__":
    previous = None
    for size in (8, 16, 32):
        errors, drift = run(size)
        print(f"N={size:2d}: site {errors[0]}, block {errors[1]}, local {errors[2]}, "
              f"relative energy drift {drift:.4e}", flush=True)
        if not np.all(errors[0] < errors[2]):
            raise AssertionError("The spatial correction must improve both site errors")
        if previous is not None and not np.all(8 * errors[:2] < previous[:2]):
            raise AssertionError("Doubling the grid must reduce corrected site and block errors")
        if size == 16:
            drift_16 = drift
        previous = errors
    errors, drift = run(16, step_multiplier=2)
    print(f"N=16, half dt: site {errors[0]}, block {errors[1]}, local {errors[2]}, "
          f"relative energy drift {drift:.4e}")
    if drift >= drift_16 / 3:
        raise AssertionError("The energy readout should improve with time refinement")
