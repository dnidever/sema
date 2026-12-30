"""Observed solar continuum limb darkening: Neckel & Labs (1994, SoPh 153, 91) as represented analytically by
Neckel (2005, SoPh 229, 13), valid 422.6-1100 nm, fitted for mu >= 0.12.
I(mu)/I(1) = sum_k a_k mu^k,  a_k = sum_n A_kn lambda^-n  (lambda in micron, n = 0, 1, 5)."""
import numpy as np
A = np.array([[0.75267, -0.265577, 0.0],
              [0.93874, 0.265577, -0.004095],
              [-1.89287, 0.0, 0.012582],
              [2.42234, 0.0, -0.017117],
              [-1.71150, 0.0, 0.011977],
              [0.49062, 0.0, -0.003347]])

def ld(wave_A, mu):
    """Observed solar continuum limb darkening I(mu)/I(1) (Neckel 2005 fit).

    Parameters
    ----------
    wave_A : float or array_like
        Air wavelength(s) (A); valid 4226-11000 A.
    mu : float or array_like
        mu = cos(theta) value(s); the fit is valid for mu >= 0.12.

    Returns
    -------
    numpy.ndarray
        I(mu)/I(1), shape (len(wave), len(mu)).
    """
    lam = np.atleast_1d(wave_A) / 1e4; mu = np.atleast_1d(mu)
    a = A[:, 0][:, None] + A[:, 1][:, None] / lam + A[:, 2][:, None] / lam ** 5   # (6, nw)
    return np.einsum("kw,km->wm", a, mu[None, :] ** np.arange(6)[:, None])
