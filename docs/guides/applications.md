# Uses, by field

A sum over pairs of particles looks much the same in every field, but the names, signs and constants differ. fmmgen leaves out
all constants: find your problem here for what to pass in, and what to multiply the results by. Throughout, `x` are positions,
`phi` is the sum of the kernel, and `field` is minus its gradient.

| Field | Sources | Kernel | Points |
|---|---|---|---|
| [Gravity](#gravity) | masses | $1/r$, or softened | space, or a plane |
| [Electrostatics](#electrostatics-and-chemistry) | charges, dipoles, quadrupoles | $1/r$ | space, or a plane for a flat molecule or a charged layer |
| [Ions in solution, colloids](#ions-in-solution-and-colloids) | charges | Yukawa | space, or a plane for a layer at an interface |
| [Dispersion](#dispersion) | 1 for each atom | Lennard-Jones, $r^{-6}$ | space |
| [Magnetism](#magnetism) | magnetic moments | $1/r$ | space, or a plane for a lattice of spins |
| [Heat and diffusion](#heat-and-diffusion) | sources and sinks | $1/r$, or Yukawa | space |
| [Sound and other waves](#sound-and-other-waves) | complex amplitudes | Helmholtz | space |
| [Vortices and currents](#vortices-and-currents) | vectors, as three solves | $1/r$ | space |

(gravity)=
## Gravity

```python
from fmmgen.kernel import power_law, softened_power

phi, field = fmmgen.FMM(6)(x, mass)
potential, acceleration = -G * phi, -G * field

# Softened, for particles that stand for many stars each
fmm = fmmgen.FMM(6, softened_power(eps), far_kernel=power_law(1))
```

(electrostatics-and-chemistry)=
## Electrostatics and chemistry

```python
k = 1 / (4 * np.pi * epsilon_0)
phi, field = fmmgen.FMM(6)(x, charge)
E = k * field
force = charge[:, None] * E
energy = 0.5 * k * np.sum(charge * phi)
```

The sources can be charges, or dipoles and quadrupoles, as in a multipole expansion of a molecule. A dipole's potential has the
opposite sign to the usual one, so with moments `p`:

```python
phi, field = fmmgen.FMM(6, source_order=1)(x, -p)
```

The force on a dipole takes the [gradient of the field](../getting-started.md#the-gradient-of-the-field), as for
[magnetic moments](#magnetism).

A periodic cell can repeat in one or two directions, for a chain or a slab. That is a [domain](periodic.md), such as
`fmmgen.Space(period=(Lx, Ly))`. In all three, the sum of $1/r$ depends on the shape
of the whole crystal, so there it needs a number of `copies`. All pairs are added up, so subtract those that a force field
leaves out, such as bonded neighbours.

(ions-in-solution-and-colloids)=
## Ions in solution and colloids

Ions screen a charge over the Debye length, which gives the Yukawa kernel $e^{-r/\lambda}/r$:

```python
from fmmgen.kernel import yukawa

phi, field = fmmgen.FMM(6, yukawa(1 / debye_length))(x, charge)
```

For particles trapped at an interface, `domain=fmmgen.Plane()` takes positions `(n, 2)` and is faster.

(dispersion)=
## Dispersion

```python
from fmmgen.kernel import lennard_jones

phi, field = fmmgen.FMM(6, lennard_jones(epsilon, sigma))(x, np.ones(len(x)))
force, energy = field, 0.5 * phi.sum()
```

This is for atoms of a single kind. With parameters that differ from atom to atom, the operators can be
[generated](kernels.md#per-particle-parameters-and-mixing-rules), but `FMM` cannot yet run them. If everything beyond some
distance may be ignored, a neighbour list is simpler and probably faster.

(magnetism)=
## Magnetism

The stray field of magnetic moments `m`, as in a micromagnetic or atomistic simulation:

```python
phi, field = fmmgen.FMM(6, source_order=1)(x, m)
H = -field / (4 * np.pi)
energy = -0.5 * mu_0 * np.sum(m * H)
```

The force on each moment comes from the gradient of the field, which is `(n, 3, 3)`:

```python
phi, field, gradient = fmmgen.FMM(6, source_order=1, gradient=True)(x, m)
force = -mu_0 / (4 * np.pi) * np.einsum("nij,nj->ni", gradient, m)
torque = mu_0 * np.cross(m, -field / (4 * np.pi))
```

Spins on a flat lattice take `domain=fmmgen.Plane()`. They are `(n, 3)` if they can point anywhere, as in a Heisenberg model, and
`(n, 2)` if they stay in the plane, as in an XY model: see [points in a plane](plane.md). A film or a wire can
[repeat](periodic.md). Magnetic
charges, $-\nabla\cdot M$ and $M\cdot n$, are ordinary charges.

(heat-and-diffusion)=
## Heat and diffusion

The steady temperature around sources that give off `power`, in a material of conductivity `kappa`:

```python
phi, field = fmmgen.FMM(6)(x, power)
temperature = phi / (4 * np.pi * kappa)
heat_flux = field / (4 * np.pi)
```

A substance with diffusivity $D$ that also decays at a rate $\mu$ has the kernel `yukawa(sqrt(mu / D))`. Heat that spreads
over time has a different kernel for each time, a Gaussian, for which an FMM is rarely the right tool.

(sound-and-other-waves)=
## Sound and other waves

Waves of one frequency, with wavenumber $k$. A complex amplitude for each source holds its strength and phase:

```python
from fmmgen.kernel import helmholtz

amplitude = strength * np.exp(1j * phase)
pressure, field = fmmgen.FMM(6, helmholtz(k), backend="kernel-independent")(x, amplitude)
```

It is accurate while the box around the particles is a few wavelengths across at most. Beyond that it needs a method made for
high frequencies, which fmmgen does not have.

(vortices-and-currents)=
## Vortices and currents

The velocity around vortex elements `w`, or the magnetic field of current elements, comes from the law of Biot and Savart,
$\sum_j w_j \times r / (4\pi r^3)$. That is three solves on one tree:

```python
tree = fmmgen.FMM(6, potential=False).build(x)
fx, fy, fz = (tree(w[:, i]) for i in range(3))
velocity = np.stack([fy[:, 2] - fz[:, 1], fz[:, 0] - fx[:, 2], fx[:, 1] - fy[:, 0]], axis=1) / (4 * np.pi)
```

In two dimensions, vortices are points, each with a circulation `gamma`, and one solve is enough:

```python
from fmmgen.kernel import laplace_2d

field = fmmgen.FMM(8, laplace_2d(), potential=False)(x, gamma)      # x is (n, 2)
velocity = np.stack([-field[:, 1], field[:, 0]], axis=1) / (2 * np.pi)
```

Parallel wires with currents `gamma` are the same sum: times $\mu_0$ it is their magnetic field.

Vortices in a superconductor act on each other over the penetration depth `depth`. In units where the energy of a pair is $K_0$,
the force on each is

```python
from fmmgen.kernel import yukawa_2d

force = fmmgen.FMM(8, yukawa_2d(1 / depth), potential=False)(x, np.ones(len(x)))
```

`domain=fmmgen.Plane(period=(Lx, Ly))` repeats them without end.

## Boundary elements

In a boundary element method, a layer of charge on a surface becomes charges at its quadrature points, and a double layer becomes
dipoles along the normals. `targets` evaluates somewhere else than at the sources, and
[several sets of sources](accuracy.md#several-sets-of-sources) can be solved for at once, as for the components of a current. The integrals over elements that touch, or
nearly do, need a correction of your own, as they are not sums over points.

## What is missing

- Kernels that are matrices, for viscous flow (`stokeslet()`) and elastic solids (`kelvin(nu)`): these can be generated as code, but
  not run with `FMM`.
- Two-dimensional kernels with the backends other than the Cartesian one.
