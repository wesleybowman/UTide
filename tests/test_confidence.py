import numpy as np
import pytest

from utide import solve
from utide.periodogram import band_psd


@pytest.fixture
def semidiurnal():
    # 60 days at three-hour intervals. S2 and the two nearby noise tones
    # fall on separate Fourier bins, so the fitted residual is known.
    t = 735000 + np.arange(480) / 8
    angle = 2 * np.pi * np.arange(t.size) / t.size
    du = 0.2 * np.cos(110 * angle)
    dv = 0.1 * np.sin(115 * angle) + 0.5 * du
    u = 2 * np.cos(120 * angle) + du
    v = 0.5 * np.sin(120 * angle) + dv
    opts = {
        "lat": 30,
        "constit": ["S2"],
        "phase": "raw",
        "nodal": False,
        "trend": False,
        "epoch": "python",
        "verbose": False,
    }
    psd = band_psd(t, du + 1j * dv, np.array([1 / 12]))
    # One-sided spectral density times the bin width in cycles per hour.
    power = np.array([psd.Puu[2], psd.Pvv[2], psd.Puv[2]]) / (3 * t.size)
    return t, u, v, opts, power


def test_linear_band_power(semidiurnal):
    t, u, v, opts, (pu, pv, _) = semidiurnal
    h = solve(t, u, **opts)
    np.testing.assert_allclose(h.A_ci, 1.96 * np.sqrt(pu))
    # For an axis-aligned ellipse the major and minor errors depend on
    # the noise along each axis, regardless of which component is first.
    for a, b in ((u, v), (v, u)):
        c = solve(t, a, b, **opts)
        np.testing.assert_allclose(c.Lsmaj_ci, 1.96 * np.sqrt(pu))
        np.testing.assert_allclose(c.Lsmin_ci, 1.96 * np.sqrt(pv))


def test_mc_band_power(semidiurnal, monkeypatch):
    t, u, v, opts, (pu, pv, puv) = semidiurnal
    covariances = []

    def sample(mean, cov, size):
        covariances.append(cov)
        return np.random.default_rng(0).multivariate_normal(mean, cov, size)

    monkeypatch.setattr(np.random, "multivariate_normal", sample)
    solve(t, u, conf_int="MC", **opts)
    solve(t, u, v, conf_int="MC", **opts)
    solve(t, u, -v, conf_int="MC", **opts)
    # Each quadrature has the same variance over a whole number of cycles.
    np.testing.assert_allclose(covariances[0], pu * np.eye(2), atol=1e-12)
    expected = np.kron([[pu, puv], [puv, pv]], np.eye(2))
    np.testing.assert_allclose(covariances[1], expected, atol=1e-12)
    reflected = np.kron([[pu, -puv], [-puv, pv]], np.eye(2))
    np.testing.assert_allclose(covariances[2], reflected, atol=1e-12)
