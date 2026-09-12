# Analytic Kerr-Schild metric derivatives (not yet used)

`metric/geodesic.hpp` currently computes `d(g^{mu nu})/dx^i` by central
finite difference, deliberately, for robustness (see the comment right above
`detail::metricDerivative` for the reasoning). This file writes down the
closed-form analytic derivatives as a documented starting point for whoever
picks up the "switch to analytic derivatives" performance work later (see
DESIGN.md section 8) — so that work starts from a checked derivation instead
of from scratch, but the switch itself, and re-validating the render output
against the finite-difference version, is still future work.

## Setup

Same conventions as `metric/kerr_schild.hpp`: mostly-plus signature,
`G = c = 1`, black hole mass `M`, spin `a`.

```
rho^2 = x^2 + y^2 + z^2
term  = rho^2 - a^2
S     = sqrt(term^2 + 4 a^2 z^2)
r^2   = (term + S) / 2
```

## Derivatives of r

```
dS/dx = 2*term*x / S
dS/dy = 2*term*y / S
dS/dz = 2*z*(term + 2a^2) / S

dr/dx = r*x / S
dr/dy = r*y / S
dr/dz = z*(r^2 + a^2) / (r*S)
```

(Sanity check at `a = 0`: `S = term = rho^2`, so `dr/dx = r*x/rho^2 = x/r`
since `r = rho` — the ordinary Euclidean-radius gradient. Checks out.)

## Derivative of f

```
f = 2*M*r^3 / D,   D = r^4 + a^2*z^2

dD/dx = 4*r^3 * dr/dx
dD/dy = 4*r^3 * dr/dy
dD/dz = 4*r^3 * dr/dz + 2*a^2*z

df/dx_i = 2M * [ dr/dx_i * r^2 * (3D - 4r^4) ] / D^2      (i = x, y)
df/dz   = 2M * [ dr/dz   * r^2 * (3D - 4r^4) - 2*a^2*z*r^3 ] / D^2

using 3D - 4r^4 = 3a^2 z^2 - r^4
```

## Derivatives of k_x, k_y, k_z

```
Q = r^2 + a^2,  dQ/dx_i = 2*r*dr/dx_i

k_x = (r*x + a*y) / Q
dk_x/dx = [ (dr/dx * x + r) * Q - (r*x+a*y) * dQ/dx ] / Q^2
dk_x/dy = [ (dr/dy * x + a) * Q - (r*x+a*y) * dQ/dy ] / Q^2
dk_x/dz = [ (dr/dz * x)     * Q - (r*x+a*y) * dQ/dz ] / Q^2

k_y = (r*y - a*x) / Q
dk_y/dx = [ (dr/dx * y - a) * Q - (r*y-a*x) * dQ/dx ] / Q^2
dk_y/dy = [ (dr/dy * y + r) * Q - (r*y-a*x) * dQ/dy ] / Q^2
dk_y/dz = [ (dr/dz * y)     * Q - (r*y-a*x) * dQ/dz ] / Q^2

k_z = z / r
dk_z/dx = -z * dr/dx / r^2
dk_z/dy = -z * dr/dy / r^2
dk_z/dz = 1/r - z * dr/dz / r^2

k_t = 1 always -> all derivatives of k_t are zero.
```

## Assembling d(g^{mu nu})

`g^{mu nu} = eta^{mu nu} - f k^mu k^nu`, `k^t = -1` (constant), `k^i = k_i`:

```
d(g^{tt})/dx_i  = -df/dx_i
d(g^{ti})/dx_j  =  df/dx_j * k_i + f * dk_i/dx_j
d(g^{ij})/dx_k  = -df/dx_k * k_i*k_j - f*(dk_i/dx_k * k_j + k_i * dk_j/dx_k)   (i, j spatial)
```

That's every term `detail::metricDerivative` would need to reproduce
analytically. Whoever does this switch should validate it against the
existing finite-difference implementation on a grid of points (including
near the horizon and off-axis for `a != 0`) before trusting it for images.
