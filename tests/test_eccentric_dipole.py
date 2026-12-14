"""Schmidt eccentric dipole (LaundalRichmond2017, Sect. 3.3, eqs 23-33). Tolerances fixed before the first run
(2026-12-09): the paper prints the offset to 0.1 km and the poles to 0.01 deg, with IGRF-12 at 2015.0."""
import math

import numpy as np
import pytest

from cutoff.field import EccentricDipoleField, IGRFField

from cutoff.constants import A_REF_KM as A_KM   # IGRF reference radius (Beggan2026), the unit of positions in cutoff.field
IGRF12 = "refs/igrf12/igrf12coeffs.txt"


@pytest.fixture(scope="module")
def ed2015():
    return IGRFField(2015.0, shc_path=IGRF12, max_degree=2).eccentric_dipole()


def test_offset_igrf12_2015(ed2015):
    """LaundalRichmond2017 eq. 33: delta ≈ 576.8 km (IGRF-12, 2015)."""
    assert np.linalg.norm(ed2015.offset_a) * A_KM == pytest.approx(576.8, abs=0.1)


def _pole(ed, sign):
    """Where the dipole axis through the ED centre crosses r = a; sign=+1 northern (along -m̂)."""
    c, u = ed.offset_a, -sign * ed.m_unit
    b = np.dot(c, u)
    s = -b + math.sqrt(b * b - (np.dot(c, c) - 1.0))
    p = c + s * u
    return math.degrees(math.acos(p[2])), math.degrees(math.atan2(p[1], p[0]))


def test_poles_igrf12_2015(ed2015):
    """LaundalRichmond2017 p. 11 (arXiv): NH pole at 5.86 deg colatitude, -97.78 deg longitude; SH at 165.72, 117.51."""
    n, s = _pole(ed2015, +1), _pole(ed2015, -1)
    assert n == pytest.approx((5.86, -97.78), abs=0.01)
    assert s == pytest.approx((165.72, 117.51), abs=0.01)


def test_field_is_the_centred_dipole_translated(ed2015):
    cd = IGRFField(2015.0, shc_path=IGRF12).dipole()
    x = np.array([0.3, -1.1, 0.4])
    np.testing.assert_allclose(ed2015.B_T(x), cd.B_T(x - ed2015.offset_a), rtol=1e-14, atol=0)


def test_closer_to_degree2_than_the_centred_dipole():
    """By construction (minimises the n = 2 terms) the ED must be closer to IGRF truncated at n = 2 than the CD."""
    f2 = IGRFField(2027.0, max_degree=2)
    ed, cd = f2.eccentric_dipole(), f2.dipole()
    rng = np.random.default_rng(3)
    pts = rng.normal(size=(400, 3))
    pts /= np.linalg.norm(pts, axis=1)[:, None]
    e_ed = np.mean([np.sum((ed.B_T(p) - f2.B_T(p)) ** 2) for p in pts])
    e_cd = np.mean([np.sum((cd.B_T(p) - f2.B_T(p)) ** 2) for p in pts])
    assert e_ed < e_cd


def test_requires_degree_two():
    with pytest.raises(ValueError):
        IGRFField(2027.0, max_degree=1).eccentric_dipole()
