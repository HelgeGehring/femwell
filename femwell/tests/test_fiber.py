import numpy as np
import pytest

from femwell.fiber import mfr_at, r_at, zr

MFR, N, WAVELENGTH = 5.2, 1.0, 1.55


def test_rayleigh_range():
    assert zr(MFR, N, WAVELENGTH) == pytest.approx(np.pi * MFR**2 * N / WAVELENGTH)


@pytest.mark.parametrize("ratio", [0.5, 1.0, 3.0])
def test_beam_radius_and_curvature_follow_gaussian_beam(ratio):
    z_r = zr(MFR, N, WAVELENGTH)
    z = ratio * z_r
    assert mfr_at(MFR, z, N, WAVELENGTH) == pytest.approx(MFR * np.sqrt(1 + ratio**2))
    assert r_at(z, MFR, N, WAVELENGTH) == pytest.approx(z * (1 + 1 / ratio**2))


def test_beam_limits():
    z_r = zr(MFR, N, WAVELENGTH)
    assert mfr_at(MFR, 0, N, WAVELENGTH) == MFR
    assert r_at(0, MFR, N, WAVELENGTH) == np.inf
    # the curvature radius is smallest, 2 z_R, at the Rayleigh range
    assert r_at(z_r, MFR, N, WAVELENGTH) == pytest.approx(2 * z_r)
    # far field: the beam grows linearly with divergence w0 / z_R
    z = 1e4 * z_r
    assert mfr_at(MFR, z, N, WAVELENGTH) == pytest.approx(MFR * z / z_r, rel=1e-6)
