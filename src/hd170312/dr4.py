"""Gaia DR4 on the period: the two orbit rows that DR4 publishes for HD 170312, and a refit of its double-lined epoch velocities at 68.95 and 137.90 d.

The rows come from two files of the release's bulk download, the HEALPix region of the star in the tables nss_two_body_orbit and rvs_epoch_parameters_double (https://gea.esac.esa.int/archive/documentation/GDR4/,
https://cdn.gea.esac.esa.int/Gaia/gdr4/). obs_time_rv is BJD in TCB less 2455197.5 d. A transit that DR4 flags as is_reordered has its two velocities swapped. The refit is a Keplerian of one gamma, two
semi-amplitudes, e, omega and the time of periastron at a fixed period, weighted by the published errors."""
import numpy as np
from scipy.optimize import least_squares

from hd170312.alias import T_SHALLOW_1
from hd170312.data import DATA, verified
from hd170312.preregistered import P26

SOURCE = 6432867570594613248  # the Gaia DR4 source_id of HD 170312, the same number as in DR3
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
ORBIT_FILE = "dr4/NssTwoBodyOrbit_B022_001_001.parquet"
EPOCH_FILE = "dr4/RvsEpochParametersDouble_B022_001_001.parquet"
URLS = {ORBIT_FILE: BASE + "Non-single_stars/NssTwoBodyOrbit/data/region=B022/sector_001/NssTwoBodyOrbit_B022_001_001.parquet",
        EPOCH_FILE: BASE + "Spectroscopy/RvsEpochParametersDouble/data/region=B022/sector_001/RvsEpochParametersDouble_B022_001_001.parquet"}
P137 = 2 * P26
BTJD_ZERO = 2457000.0
OBS_TIME_ZERO = 2455197.5  # JD of the zero of obs_time_rv
REFERENCE_EPOCH = 936.875  # BTJD of J2017.5, from which DR4 counts t_periastron
ORBIT_COLUMNS = {"SB2": ("period", "period_error", "eccentricity", "eccentricity_error", "semi_amplitude_primary", "semi_amplitude_primary_error", "semi_amplitude_secondary", "semi_amplitude_secondary_error",
                         "center_of_mass_velocity", "arg_periastron", "t_periastron", "gof"),
                 "Orbital": ("period", "period_error", "eccentricity", "eccentricity_error", "inclination", "inclination_error")}
EPOCH_COLUMNS = {"v1": "radial_velocity_primary", "e1": "radial_velocity_primary_error", "v2": "radial_velocity_secondary", "e2": "radial_velocity_secondary_error"}
STARTS, SEED = 60, 1


def star_rows(path):
    """The rows of HD 170312 in a bulk file of the release, as dictionaries."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    table = pq.read_table(path)
    return table.filter(pc.equal(table["source_id"], SOURCE)).to_pylist()


def read_orbits(rows):
    """{solution_type: {column: value}} of the SB2 and Orbital rows."""
    found = {row["solution_type"]: row for row in rows}
    return {kind: {name: float(found[kind][name]) for name in columns} for kind, columns in ORBIT_COLUMNS.items()}


def read_epochs(rows):
    """{t (BTJD, TDB), v1, e1, v2, e2, reordered} of the double-lined transits, in time order."""
    from astropy.time import Time

    rows = sorted(rows, key=lambda row: row["obs_time_rv"])
    tcb = np.array([row["obs_time_rv"] for row in rows]) + OBS_TIME_ZERO
    out = {"t": np.asarray(Time(tcb, format="jd", scale="tcb").tdb.jd) - BTJD_ZERO}
    out.update({name: np.array([row[column] for row in rows], float) for name, column in EPOCH_COLUMNS.items()})
    out["reordered"] = np.array([bool(row["is_reordered"]) for row in rows])
    return out


def velocities(t, period, gamma, k1, k2, e, omega, t_periastron):
    """The velocities of the two stars on a Keplerian orbit; omega (radians) is that of the first."""
    mean = 2 * np.pi * (((t - t_periastron) / period) % 1.0)
    eccentric = mean if e < 0.8 else np.full_like(mean, np.pi)
    for _ in range(60):
        eccentric = eccentric - (eccentric - e * np.sin(eccentric) - mean) / (1 - e * np.cos(eccentric))
    true = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(eccentric / 2), np.sqrt(1 - e) * np.cos(eccentric / 2))
    shape = np.cos(true + omega) + e * np.cos(omega)
    return gamma + k1 * shape, gamma - k2 * shape


def swapped(epochs):
    """(v1, e1, v2, e2) with the two components exchanged where DR4 flags a reordering."""
    flag = epochs["reordered"]
    return (np.where(flag, epochs["v2"], epochs["v1"]), np.where(flag, epochs["e2"], epochs["e1"]),
            np.where(flag, epochs["v1"], epochs["v2"]), np.where(flag, epochs["e1"], epochs["e2"]))


def _residuals(parameters, epochs, period, order):
    gamma, k1, k2, h, c, t_periastron = parameters
    e = min(h * h + c * c, 0.95)  # h = sqrt(e) sin omega, c = sqrt(e) cos omega
    m1, m2 = velocities(epochs["t"], period, gamma, k1, k2, e, np.arctan2(h, c), t_periastron)
    if order == "dr4":
        v1, e1, v2, e2 = swapped(epochs)
        return np.concatenate([(v1 - m1) / e1, (v2 - m2) / e2])
    straight = np.array([(epochs["v1"] - m1) / epochs["e1"], (epochs["v2"] - m2) / epochs["e2"]])
    turned = np.array([(epochs["v2"] - m1) / epochs["e2"], (epochs["v1"] - m2) / epochs["e1"]])
    return np.where((turned**2).sum(0) < (straight**2).sum(0), turned, straight).ravel()


def fit(epochs, period, order):
    """The weighted least squares of the orbit at a fixed period from STARTS random starts (seed SEED). order "dr4" swaps the transits that DR4 flags as reordered; "either" takes for each transit the order with the
    smaller chi-square. Returns chi2, dof, gamma, k1, k2 (km/s, positive), e, omega (degrees, of the first star)."""
    generator = np.random.default_rng(SEED)
    best = None
    for _ in range(STARTS):
        e, omega = generator.uniform(0, 0.8), generator.uniform(0, 2 * np.pi)
        start = [generator.uniform(-20, -5), generator.uniform(-60, 60), generator.uniform(-60, 60), np.sqrt(e) * np.sin(omega), np.sqrt(e) * np.cos(omega), epochs["t"][0] + generator.uniform(0, period)]
        found = least_squares(_residuals, start, args=(epochs, period, order), max_nfev=60)
        if best is None or found.cost < best.cost:
            best = found
    best = least_squares(_residuals, best.x, args=(epochs, period, order))
    gamma, k1, k2, h, c, _ = best.x
    e, omega = h * h + c * c, np.degrees(np.arctan2(h, c))
    if k1 < 0:
        k1, k2, omega = -k1, -k2, omega + 180
    return {"chi2": float(2 * best.cost), "dof": int(2 * epochs["t"].size - best.x.size), "gamma": float(gamma), "k1": float(k1), "k2": float(k2), "e": float(e), "omega": float(omega % 360)}


def subset(epochs, keep):
    return {name: values[keep] for name, values in epochs.items()}


def analyse(orbits, epochs):
    """The two rows of DR4 and the refits: at 68.95 d with DR4's order, at 137.90 d with the order of each transit free, and at 68.95 d for the odd and the even cycles counted from the sector 39 eclipse."""
    cycle = np.floor((epochs["t"] - T_SHALLOW_1) / P26).astype(int)
    parts = {name: {"transits": int(keep.sum()), **fit(subset(epochs, keep), P26, "dr4")} for name, keep in (("odd", cycle % 2 != 0), ("even", cycle % 2 == 0))}
    return {"orbits": orbits, "transits": int(epochs["t"].size), "reordered": int(epochs["reordered"].sum()), "at_68_95": fit(epochs, P26, "dr4"), "at_137_90": fit(epochs, P137, "either"), **parts}


def read(directory=DATA):
    """(orbits, epochs) of the two bulk files that `fetch` downloaded, checked against their recorded sha256."""
    return read_orbits(star_rows(verified(directory / ORBIT_FILE, directory))), read_epochs(star_rows(verified(directory / EPOCH_FILE, directory)))
