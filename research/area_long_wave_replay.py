"""Exact complex V3.7 replay and smooth periodic reference with both area rows active."""

import numpy as np
from scipy.integrate import solve_ivp

from coarse_graining_replay import CHI0, OFFSETS


TIME = 0.10
AXES = (-3, -2, -1)


def wedge(u, v):
    return np.stack((u[0]*v[1]-u[1]*v[0], u[0]*v[2]-u[2]*v[0], u[1]*v[2]-u[2]*v[1]))


def adjoint(u, z):
    u = u.conj()
    return np.stack((-u[1]*z[0]-u[2]*z[1], u[0]*z[0]-u[2]*z[2], u[0]*z[1]+u[1]*z[2]))


def density(u):
    return np.sum(np.abs(u)**2, axis=0)


def potential(q):
    p, c = q
    a, b = density(p), density(c)
    w = wedge(c, p)
    local = (b-CHI0**2)**6/(4*CHI0**8) + a*b/2 + a*a/4
    bonds = sum(weight * (density(np.roll(w, offset, axis=AXES)-w)/CHI0**2
                          + density(np.roll(c, offset, axis=AXES)-c))/2
                for offset, weight in OFFSETS)
    return np.sum(local+bonds)


def exact_spatial(u):
    return sum(2*weight*(np.roll(u, offset, axis=AXES)-u) for offset, weight in OFFSETS)


def acceleration(q, spatial, area=True):
    p, c = q
    a, b = density(p), density(c)
    f = -(a+b)*p
    g = -(a+3*(b-CHI0**2)**5/CHI0**8)*c + spatial(c)
    if area:
        dw = spatial(wedge(c, p))/CHI0**2
        f += adjoint(c, dw)
        g -= adjoint(p, dw)
    return np.stack((f, g))


def prepare(size):
    x, y, z = np.meshgrid(*([2*np.pi*np.arange(size)/size]*3), indexing="ij")
    p = np.stack((0.04*np.cos(y), 0.27+0.06*np.cos(x+y)+0.05j*np.sin(z),
                  0.05*np.cos(x-z)+0.02j*np.sin(y)))
    c = np.stack((18.7+0.12*np.cos(x)+0.08j*np.sin(y), 0.11*np.cos(y-z),
                  0.11*np.sin(x+z)+0.08j*np.cos(z)))
    q = np.stack((p, c)).astype(complex)
    v = 0.03j*q
    return q, v


def run(size):
    q, v = prepare(size)
    initial = np.stack((q, v)).ravel()
    layout = (2, 2, 3, size, size, size)
    freq = 2*np.pi*np.fft.fftfreq(size, 1/size)
    lap = -(freq[:, None, None]**2+freq[None, :, None]**2+freq[None, None, :]**2)
    steps = size**2
    h = TIME/steps

    def spectral(u):
        return (12/size**2)*np.fft.ifftn(lap*np.fft.fftn(u, axes=AXES), axes=AXES)

    def reference(end, area=True):
        def rhs(_, flat):
            position, velocity = flat.reshape(layout)
            return np.stack((velocity, acceleration(position, spectral, area))).ravel()

        solution = solve_ivp(rhs, (0, end), initial, method="DOP853", rtol=2e-12, atol=2e-14)
        if not solution.success:
            raise RuntimeError(solution.message)
        return solution.y[:, -1].reshape(layout)[0]

    def energy(position, velocity):
        return potential(position) + np.sum(np.abs(velocity)**2)/2

    old = reference(-h)
    incoming = (q-old)/h
    accel = acceleration(q, exact_spatial)
    e0 = energy(q, incoming+h*accel/2)
    area = np.abs(accel-acceleration(q, exact_spatial, area=False)).max(axis=(1, 2, 3, 4))
    for _ in range(steps):
        incoming += h*accel
        q += h*incoming
        accel = acceleration(q, exact_spatial)
    drift = abs(energy(q, incoming+h*accel/2)/e0-1)
    error = (q-reference(TIME)).reshape(2, 3, 2, size//2, 2, size//2, 2, size//2)
    site = np.abs(error).max(axis=(1, 2, 3, 4, 5, 6, 7))
    block = np.abs(error.mean(axis=(3, 5, 7))).max(axis=(1, 2, 3, 4))
    no_area = np.abs(q-reference(TIME, area=False)).max(axis=(1, 2, 3, 4))
    return site, block, no_area, area, drift


if __name__ == "__main__":
    q, _ = prepare(8)
    rng = np.random.default_rng(317)
    probe = rng.normal(size=q.shape) + 1j*rng.normal(size=q.shape)
    dt = 5e-6
    finite = (potential(q+dt*probe)-potential(q-dt*probe))/(2*dt)
    actual = -np.vdot(probe, acceleration(q, exact_spatial)).real
    assert np.isclose(finite, actual, rtol=2e-7, atol=2e-7), (finite, actual)
    print(f"Action directional derivative check: absolute error {abs(actual-finite):.3g}", flush=True)
    previous = None
    for size in (8, 16, 32):
        site, block, no_area, area, drift = run(size)
        print(f"N={size}: site {site}, block {block}, no area {no_area}, "
              f"initial area forces {area}, final energy drift {drift:.3g}", flush=True)
        assert np.all(area > 0)
        if previous is not None:
            assert np.all(6*site < previous)
        if size == 32:
            assert np.all(site < no_area)
        previous = site
