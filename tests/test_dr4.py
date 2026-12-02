"""Gaia DR4 on the period, from the rows of the release that tests/fixtures/dr4.json holds (tools/make_fixtures.py). Test functions: the checks are on the fits of one set of rows."""
import json
from pathlib import Path

import numpy as np
import pytest

from hd170312 import dr4

FIXTURE = json.loads((Path(__file__).parent / "fixtures" / "dr4.json").read_text())


@pytest.fixture(scope="module")
def rows():
    return dr4.read_orbits(FIXTURE["nss_two_body_orbit"]), dr4.read_epochs(FIXTURE["rvs_epoch_parameters_double"])


@pytest.fixture(scope="module")
def result(rows):
    return dr4.analyse(*rows)


def test_both_orbit_rows_of_dr4_are_at_68_95_d_and_far_from_137_90_d(rows):
    orbits, _ = rows
    for kind, row in orbits.items():
        assert abs(row["period"] - dr4.P26) < 3 * row["period_error"] and abs(row["period"] - dr4.P137) > 100 * row["period_error"], kind


def test_the_refit_of_the_double_lined_epochs_prefers_68_95_d(result):
    assert result["transits"] == 43 and result["reordered"] == 21
    assert result["at_68_95"]["chi2"] == pytest.approx(1920.4, abs=0.5) and result["at_137_90"]["chi2"] == pytest.approx(6251.1, abs=0.5)
    assert result["at_68_95"]["chi2"] < result["at_137_90"]["chi2"] / 3 and result["at_68_95"]["dof"] == result["at_137_90"]["dof"] == 80


def test_the_odd_and_the_even_cycles_of_68_95_d_give_the_same_orbit(result):
    odd, even = result["odd"], result["even"]
    assert (odd["transits"], even["transits"]) == (25, 18)
    assert abs(odd["k1"] - even["k1"]) < 3 and abs(odd["k2"] - even["k2"]) < 3 and abs(odd["e"] - even["e"]) < 0.05


def test_a_transit_that_dr4_flags_as_reordered_has_its_velocities_swapped(rows):
    _, epochs = rows
    v1, _, v2, _ = dr4.swapped(epochs)
    flag = epochs["reordered"]
    assert np.array_equal(v1[flag], epochs["v2"][flag]) and np.array_equal(v2[flag], epochs["v1"][flag]) and np.array_equal(v1[~flag], epochs["v1"][~flag])


def test_a_circular_orbit_of_equal_velocities_has_no_separation_at_conjunction():
    v1, v2 = dr4.velocities(np.array([0.0, 17.5]), 70.0, -10.0, 20.0, 30.0, 0.0, 0.0, 0.0)
    assert v1[0] == pytest.approx(10.0) and v2[0] == pytest.approx(-40.0) and v1[1] == pytest.approx(v2[1], abs=1e-9)
