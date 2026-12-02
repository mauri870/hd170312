"""The forecast of the deeper eclipse in TESS sector 114.

For each period P = DeltaT / N the three complete eclipses give an ephemeris, and the eclipse of each kind in the window of sector 114 is predicted with its error. The window, BTJD 4449.5 to 4478.5, is the planned
dates of the sector (https://heasarc.gsfc.nasa.gov/docs/tess/sector.html)."""
import numpy as np

from hd170312.data import STAR
from hd170312.eclipses import assign_cycles, fit_ephemeris, predict

SECTOR_114 = (4449.5, 4478.5)  # BTJD at 0 h UT of the planned start and stop
DIVISORS = (1, 2, 3, 4, 9, 13, 26)
JD_OFFSET = 2457000.0


def _fit(events, divisor):
    """The ephemeris fitted to the events at P = (T_3 - T_1) / divisor, the separation of the first and last shallow eclipses."""
    shallow = [e for e in events if e["kind"] == "shallow"]
    period = (shallow[-1]["time"] - shallow[0]["time"]) / divisor
    fit_events = [{"time": e["time"], "error": e["error"], "kind": e["kind"]} for e in events]
    for event, cycle in zip(fit_events, assign_cycles([e["time"] for e in fit_events], [e["kind"] for e in fit_events], period)):
        event["cycle"] = cycle
    return fit_ephemeris(fit_events)


def forecast(events, divisors=DIVISORS, window=SECTOR_114):
    """{N: {period, period_error, epochs, predictions}} for P = (T_3 - T_1) / N, with the predicted eclipses within 6 d before the window and 1 d after it."""
    rows = {}
    for divisor in divisors:
        fit = _fit(events, divisor)
        predictions = []
        for kind in fit["kinds"]:
            for cycle in range(-1, 40):
                time, error = predict(fit, kind, cycle)
                if window[0] - 6 <= time <= window[1] + 1:
                    predictions.append({"kind": kind, "cycle": cycle, "time": time, "error": error})
        rows[divisor] = {"period": fit["period"], "period_error": fit["period_error"], "epochs": fit["epochs"], "predictions": predictions}
    return rows


def arrival_utc(btjd):
    """The UTC time at which light that reaches the barycentre at BTJD (BJD_TDB - 2457000) arrives at the geocentre: t_observed = t_barycentric - light_travel_time(t_observed), iterated three times.

    https://docs.astropy.org/en/stable/time/index.html#barycentric-and-heliocentric-light-travel-time-corrections"""
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time

    star = SkyCoord(*STAR, unit="deg")
    geocentre = EarthLocation.from_geocentric(0, 0, 0, unit="m")
    barycentric = Time(btjd + JD_OFFSET, format="jd", scale="tdb")
    observed = barycentric
    for _ in range(3):
        observed = barycentric - observed.light_travel_time(star, kind="barycentric", location=geocentre)
    return observed.utc


def calendar_date(btjd):
    """The calendar date (UTC) at the geocentre of an eclipse at BTJD, as arrival_utc."""
    return arrival_utc(btjd).strftime("%Y-%m-%d")


def march_eclipse(rows, window=SECTOR_114):
    """The deeper-kind eclipse that the shortest period, 68.95 d, predicts in the window and the others do not: (N, prediction) of the largest N, with the days before the end of the window and the JD and date."""
    divisor = max(rows)
    inside = [p for p in rows[divisor]["predictions"] if p["kind"] == "deep" and window[0] <= p["time"] <= window[1]]
    if not inside:
        return None
    prediction = inside[0]
    others = {n: [p["time"] for p in row["predictions"] if p["kind"] == "deep" and window[0] <= p["time"] <= window[1]] for n, row in rows.items() if n != divisor}
    return {"N": divisor, **prediction, "jd": prediction["time"] + JD_OFFSET, "date": calendar_date(prediction["time"]), "days_before_the_end": float(window[1] - prediction["time"]), "deeper_eclipses_in_the_window_of_the_other_periods": {n: [float(t) for t in times] for n, times in others.items()}}


def eccentricity(rows):
    """{N: {phase_of_deep, e_cos_omega_at_least}}: the phase of the deep eclipse after the shallow one in each period's fit, and the lower bound on the eccentricity it implies, |e cos w| = (pi / 2) |phase - 1/2|, to first order in e (Winn 2010, in Exoplanets, ed. Seager, eq. 33: the secondary eclipse falls at P / 2 (1 + 4 e cos w / pi) after the primary)."""
    bounds = {}
    for divisor, row in rows.items():
        phase = ((row["epochs"]["deep"] - row["epochs"]["shallow"]) / row["period"]) % 1.0
        bounds[divisor] = {"phase_of_deep": float(phase), "e_cos_omega_at_least": float(np.pi / 2 * abs(phase - 0.5))}
    return bounds


def minimum_gap(rows, window=SECTOR_114):
    """For each period, the number of its predicted eclipses (either kind) inside the window."""
    return {n: int(np.sum([window[0] <= p["time"] <= window[1] for p in row["predictions"]])) for n, row in rows.items()}
