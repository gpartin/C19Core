# Paper 45 v40.5 and the V3.7 substrate

## Native fields, constants, and C19 geometry

Every periodic cubic-lattice site carries

```text
Psi_i in C^3
chi_i in C^3
```

and their time companions. C19 has six face neighbors of weight 2 and twelve
edge neighbors of weight 1. The action sums all 18 directed neighbors at every
site, so each undirected bond occurs in both orientations.

```text
chi0 = 19
B = 1
kappa = chi0/B = 19
```

## Canonical reciprocal action

Define

```text
rhoPsi_i = Psi_i^dagger Psi_i
rhoChi_i = chi_i^dagger chi_i
W_i = chi_i cross Psi_i
```

The action and continuous-time Hamiltonian are

```text
L = T - U
H = T + U

T = 1/2 sum_i ||d_t Psi_i||^2
  + 1/2 sum_i ||d_t chi_i||^2

Ulocal = sum_i [
    (rhoChi_i-chi0^2)^6/(4 chi0^8)
  + 1/2 rhoChi_i rhoPsi_i
  + 1/4 rhoPsi_i^2
]

Uarea = sum_i sum_(n in N19)
        w_n ||W_(i+n)-W_i||^2/(2 chi0^2)

UchiSpring = sum_i sum_(n in N19)
             w_n ||chi_(i+n)-chi_i||^2/2

U = Ulocal + Uarea + UchiSpring
```

The direct full-vector C19 `chi` spring is part of canonical v40.5. It is the
native conservative spatial channel that allows a local `chi` dent to send
deformation energy into neighboring C19 shells. It is not damping: total
action energy remains conserved in continuous time.

Relative to v40.3, v40.5 makes exactly two action-level changes:

1. the quartic density well is replaced by the flat sixth-power density well;
2. the direct full-vector C19 `chi` spring is added.

The sixth-power density well is twelfth order in the components of `chi`. It
is not the older scalar flat-octic potential.

## Canonical governing equations

Define

```text
S_i = rhoPsi_i + rhoChi_i
G_i = sum_(n in N19) w_n [W_i-W_(i+n)]
H_i = sum_(n in N19) w_n [chi_i-chi_(i+n)]
```

Then

```text
d2 Psi_i/dt2 = -S_i Psi_i
                -(2/chi0^2)[G_i cross conj(chi_i)]

d2 chi_i/dt2 = -[rhoPsi_i
                  +3(rhoChi_i-chi0^2)^5/chi0^8] chi_i
                -(2/chi0^2)[conj(Psi_i) cross G_i]
                -2 H_i
```

The star/conjugation is componentwise. Both bond-force factors of two follow
from the directed enumeration. An undirected implementation must use the
equivalent normalization rather than copying the directed factor.

## Synchronous centered update

For `q=(Psi,chi)` and the acceleration obtained from the same action,

```text
q_i^(m+1) = 2 q_i^m - q_i^(m-1) + dt^2 a_i(q^m)
```


Evaluate both accelerations from the same committed layer. The closed-form
equations here specify conventions. The Lean force uses component probes of
the same potential. The cyclic order of the vector cross product corresponds
to the signed permutation of the three exterior-area coordinates.

Source SHA-256 digests

- LFM_CURRENT_FRAMEWORK_V40_5.md `57b5efb0c7a2121d3c7c0f8bdf1db5f8d5d82b0e47b166c90dded42c4a61cb33`
- framework_lock_v40_5.json `aa0c54a4adb7a4cc34732a7f4ed6f0c84dc24c1792cdfc629b66cb1da963bc76`
