"""The forecast of the deeper eclipse in sector 114."""
from hd170312 import forecast


def test_the_deep_eclipse_of_68_95_d_falls_inside_sector_114_and_no_other_period_has_one_there():
    events = [{"time": 2377.1543, "error": 0.00015, "kind": "shallow"}, {"time": 4131.0663, "error": 0.00012, "kind": "deep"}, {"time": 4169.8482, "error": 0.0005, "kind": "shallow"}]
    rows = forecast.forecast(events)
    march = forecast.march_eclipse(rows)
    assert march["N"] == 26 and abs(march["time"] - 4475.8152) < 2e-4 and march["error"] < 3e-4 and march["date"] == "2027-03-11"
    assert abs(march["days_before_the_end"] - 2.68) < 0.01
    assert all(times == [] for times in march["deeper_eclipses_in_the_window_of_the_other_periods"].values())
    assert forecast.minimum_gap(rows)[26] == 1 and sum(forecast.minimum_gap(rows).values()) == 1


EVENTS = [{"time": 2377.1543, "error": 0.00015, "kind": "shallow"}, {"time": 4131.0663, "error": 0.00012, "kind": "deep"}, {"time": 4169.8482, "error": 0.0005, "kind": "shallow"}]


def test_the_eccentricity_bound_comes_from_the_phase_of_the_deep_eclipse_at_each_period():
    bounds = forecast.eccentricity(forecast.forecast(EVENTS))
    assert abs(bounds[26]["phase_of_deep"] - 0.4375) < 1e-3 and abs(bounds[26]["e_cos_omega_at_least"] - 0.098) < 2e-3
    assert abs(bounds[13]["phase_of_deep"] - 0.7188) < 1e-3 and abs(bounds[13]["e_cos_omega_at_least"] - 0.344) < 2e-3


def test_a_secondary_at_half_phase_gives_no_eccentricity_bound():
    events = [{"time": 0.0, "error": 1e-4, "kind": "shallow"}, {"time": 5.0, "error": 1e-4, "kind": "deep"}, {"time": 100.0, "error": 1e-4, "kind": "shallow"}]
    assert forecast.eccentricity(forecast.forecast(events, divisors=(10,)))[10]["e_cos_omega_at_least"] < 1e-9


def test_the_date_changes_with_the_light_travel_time_within_six_minutes_of_midnight():
    from astropy.time import Time

    from hd170312 import neowise

    arrival = Time("2026-12-02 00:03:00", scale="utc")  # at the geocentre; the barycentric time is about 5 minutes earlier, on 2026 December 1
    btjd = float(neowise.btjd_of(arrival.mjd))
    assert Time(btjd + forecast.JD_OFFSET, format="jd", scale="tdb").utc.strftime("%Y-%m-%d") == "2026-12-01"
    assert forecast.calendar_date(btjd) == "2026-12-02"
    assert abs((forecast.arrival_utc(btjd) - arrival).to("s").value) < 1.0
