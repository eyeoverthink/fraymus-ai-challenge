"""Fraymus AI quantum-gravity model — shared definitions.

Field evolution:
  v1: harmonic corrections; z,t,w contribute slice-constants only.
  v2: w compactified into an angular drive (golden angle), Fibonacci
      angular spectrum, aeon-cyclic time envelope.  Has a topological
      branch cut because irrational winding is not single-valued.
  v3: Kaluza-Klein charge quantization — integer Fibonacci windings and
      w-charges heal the cut; golden angle survives as phase offsets.
  v4: F is dynamical — lap u = kappa*rho (Poisson / Newtonian limit);
      conformal metric ds^2 = e^{2u}(dx^2+dy^2), K = -e^{-2u} lap u.
  v5: coupled loop — matter drifts under the field it sources.
"""
import numpy as np

PHI = (1 + np.sqrt(5)) / 2            # golden ratio
ALPHA = 2 * np.pi / PHI**2            # golden angle ~2.39996 rad ~137.5 deg
FIB = [1, 1, 2, 3, 5, 8, 13]


def fraymus_v1(x, y, z, t, w):
    """Original model — z, t, w only add constants to an x-y slice."""
    return (np.sin(x * PHI) * np.cos(y * PHI)
            + np.tanh(z / PHI) * np.exp(-t / PHI) + np.sin(w * PHI))


def aeon_envelope(t, period=10.0, floor=0.15):
    """Cyclic time: exp decay within each aeon, revival at the boundary,
    nonzero floor ('light that does not age', conformal-cyclic flavor)."""
    s = (t % period) / period
    return np.exp(-PHI * s * 2) + floor


def fraymus_v2(x, y, z, t, w, n_modes=6):
    """w = compact angular drive; Fibonacci spectrum. NOT single-valued:
    irrational winding Fn*phi*theta leaves a branch cut."""
    r = np.hypot(x, y)
    th = np.arctan2(y, x)
    base = np.sin(x * PHI) * np.cos(y * PHI)
    s = np.zeros_like(np.broadcast_arrays(base, r)[0])
    for n in range(1, n_modes + 1):
        Fn = FIB[n]
        s += PHI**-n * np.sin(Fn * PHI * th + w * ALPHA * Fn
                              - r / np.sqrt(PHI))
    return base + np.tanh(z / PHI) * aeon_envelope(t) * s


def fraymus_v3(x, y, z, t, w, n_modes=6):
    """KK-quantized: integer windings + w-charges -> single-valued on the
    (x,y) x S1_w bundle. Golden angle survives as phase offsets n*ALPHA."""
    r = np.hypot(x, y)
    th = np.arctan2(y, x)
    base = np.sin(x * PHI) * np.cos(y * PHI)
    s = np.zeros_like(np.broadcast_arrays(base, r)[0])
    for n in range(1, n_modes + 1):
        Fn = FIB[n]                     # integer winding AND w-charge
        s += PHI**-n * np.sin(Fn * th + Fn * w + n * ALPHA
                              - r * PHI / np.sqrt(PHI))
    return base + np.tanh(z / PHI) * aeon_envelope(t) * s


# ---------- dynamical machinery (v4/v5) ----------

def k2_grid(n, dx):
    """Spectral |k|^2 for a periodic grid (zero mode set to 1, handled
    by removing it in solve_poisson)."""
    kx = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    KX, KY = np.meshgrid(kx, kx)
    K2 = KX**2 + KY**2
    K2[0, 0] = 1.0
    return K2


def make_rho(X, Y, positions, sigma=0.55, L=None):
    """Deposit Gaussian sources, using minimum-image distances if L is given."""
    rho = np.zeros_like(X, dtype=float)
    for x, y in positions:
        offset_x, offset_y = X - x, Y - y
        if L is not None:
            offset_x = np.remainder(offset_x + L / 2, L) - L / 2
            offset_y = np.remainder(offset_y + L / 2, L) - L / 2
        rho += np.exp(-(offset_x**2 + offset_y**2) / (2 * sigma**2))
    return rho


def solve_poisson(rho, K2, kappa=1.0):
    """Solve lap u = kappa * (rho - mean(rho)) with mean(u) = 0."""
    rho_hat = np.fft.fft2(rho)
    rho_hat[0, 0] = 0
    return kappa * np.fft.ifft2(-rho_hat / K2).real


def periodic_gradient(field, dg):
    """Return (dy, dx) central differences with periodic boundaries."""
    return tuple((np.roll(field, -1, axis=axis) - np.roll(field, 1, axis=axis)) / (2 * dg)
                 for axis in (0, 1))


def curvature(u, dg, *, periodic=False):
    """Gaussian curvature of ds^2 = e^{2u}(dx^2+dy^2), with optional periodic edges."""
    if periodic:
        laplacian = (np.roll(u, 1, axis=0) + np.roll(u, -1, axis=0)
                     + np.roll(u, 1, axis=1) + np.roll(u, -1, axis=1) - 4 * u) / dg**2
    else:
        uy, ux = np.gradient(u, dg)
        laplacian = np.gradient(ux, dg, axis=1) + np.gradient(uy, dg, axis=0)
    return -np.exp(-2 * u) * laplacian


def bilinear(field, pos, dg, L):
    """Bilinear interpolation of a periodic grid field at particle positions."""
    n = field.shape[0]
    fx = np.mod(pos[:, 0] + L / 2, L) / dg
    fy = np.mod(pos[:, 1] + L / 2, L) / dg
    x0 = np.floor(fx).astype(int) % n
    y0 = np.floor(fy).astype(int) % n
    x1, y1 = (x0 + 1) % n, (y0 + 1) % n
    dx, dy = fx - np.floor(fx), fy - np.floor(fy)
    return (field[y0, x0] * (1 - dx) * (1 - dy) + field[y0, x1] * dx * (1 - dy)
            + field[y1, x0] * (1 - dx) * dy + field[y1, x1] * dx * dy)
