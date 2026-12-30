"""Evaluate EpiSewer's Stan model for each option and write one JSON file each.

Run after options.R, with the path of EpiSewer's inst/stan/EpiSewer_main.stan:
    python options.py path/to/EpiSewer_main.stan

Each file has the data, and points with the values of our parameters by name
and the log density. `offset` is what our choice of parameters adds to Stan's.
Where the data have days to forecast, a point has Stan's forecast of R too, and
of the concentration when nothing random is in it.
"""
import glob
import json
import math
import os
import re
import sys

import bridgestan
import numpy as np

# Our names, and Stan's.
NAMES = {
    "seeding.start": "iota_log_seed_intercept", "seeding.sd":
    "iota_log_seed_sd", "seeding.steps": "iota_log_ar_noise",
    "load_variation.z": "zeta_raw_approx", "sample_effects.effect": "eta",
    "outliers.extra": "epsilon", "noise.cv": "nu_upsilon_a",
    "noise.pre_replicate_cv": "nu_psi",
    "noise.error": "concentration_with_noise_raw",
    "noise.max_partitions": "max_partitions",
    "noise.partition_loss_mean": "partition_loss_mu",
    "noise.partition_loss_variation": "partition_loss_sigma",
    "noise.lost": "partition_loss_raw", "noise.volume": "nu_upsilon_c",
    "infections": "I", "R.start": "R_intercept",
}
WALK = {"R.sd": "R_sd_baseline", "R.sd_change": "R_sd_changepoints",
        "R.z": "ets_noise"}
CHANGES = {"R.z": "scp_noise"}
CURVE = {
    "default": {
        "R.long.ℓ": "gp_length", "R.long.σ": "gp_sigma",
        "R.long.β": "gp_noise_raw", "R.short.ℓ": "gp2_length",
        "R.short.σ": "gp2_sigma", "R.short.β": "gp2_noise_raw"},
    "ets": {**WALK, "R.trend": "ets_trend_start", "R.smooth": "ets_alpha",
            "R.trend_smooth": "ets_beta"},
    "splines": {"R.slow_sd": "R_sd_changepoints", "R.fast_sd":
                "R_sd_baseline", "R.slow": "bs_coeff_noise_raw",
                "R.fast": "bs2_coeff_noise_raw"},
    "smooth_derivative": {"R.trend_variance": "bs_coeff_noise_lomax",
                          "R.z": "bs_coeff_noise_raw"},
    "piecewise": {**CHANGES, "R.change_sd": "scp_sd"},
    "changepoint_splines": {**CHANGES, "R.trend_sd": "scp_sd"},
}


def retry(build, values):
    """Vectors of length one are written as numbers, which Stan refuses."""
    while True:
        try:
            return build(json.dumps(values))
        except Exception as error:
            found = re.search(
                r"variable name=(\w+); dims declared=\(([\d,]*)\); "
                r"dims found=\(\)", str(error)
            )
            if not found:
                raise
            values[found.group(1)] = [values[found.group(1)]]


def flat(x):
    return x if isinstance(x, list) else [x]


def timing(values, data):
    """The Dirichlet weights, and the log density they add to Stan's."""
    windows, every = data["scp_n_knots"], data["scp_break_dist"]
    windows, every = flat(windows)[0], flat(every)[0]
    raw = np.array(values["scp_break_delays_raw"]).reshape(windows, -1)
    full = np.hstack([raw, np.zeros((windows, 1))])
    weights = np.exp(full) / np.exp(full).sum(axis=1, keepdims=True)
    # Stan's prior is on `raw`, so it has the Jacobian of the weights, and it
    # leaves out the constant of the Dirichlet distribution.
    offset = -np.log(weights).sum()
    for window in range(windows):
        shape = data["scp_alpha_" + ("adjusted" if window else "base")]
        offset += math.lgamma(sum(shape)) - sum(map(math.lgamma, shape))
    return weights.tolist(), offset


counts = json.load(open("work/counts.json"))
for path in sorted(glob.glob("work/*_data.json")):
    name = os.path.basename(path)[: -len("_data.json")]
    option = name.removeprefix("ahead_")
    data, start = (
        json.load(open(f"work/{name}_{part}.json")) for part in ("data", "start")
    )
    model = retry(lambda text: bridgestan.StanModel(sys.argv[1], text), data)
    base = retry(model.param_unconstrain_json, start)
    rng = np.random.default_rng(1)
    names = {**NAMES, **CURVE.get(option, WALK)}
    points = []
    for i in range(4):
        # Small steps, as large ones give more infections than there are people.
        scale = 0 if i == 0 else 0.1 if option == "default" else 0.01
        free = base + scale * rng.normal(size=base.size)
        values = {}
        for key, value in zip(model.param_names(), model.param_constrain(free)):
            if not np.isfinite(value):
                raise ValueError(f"{name}: {key} is {value}")
            values.setdefault(key.split(".")[0], []).append(value)
        ours = {a: values[b] for a, b in names.items() if b in values}
        offset = 0.0
        if option in ("piecewise", "changepoint_splines"):
            # Stan's array has a row for each window.
            rows = np.array(values["scp_break_delays_raw"])
            windows = flat(data["scp_n_knots"])[0]
            values["scp_break_delays_raw"] = (
                rows.reshape(-1, windows).T.ravel().tolist()
            )
            weights, offset = timing(values, data)
            ours["R.delay"] = sum(weights, [])
        if option == "changepoint_splines":
            # Stan samples noise for the spline too, which it never uses.
            unused = np.array(values["bs_coeff_noise_raw"])
            offset += (unused**2 / 2 + math.log(2 * math.pi) / 2).sum()
        if option not in CURVE:
            # Stan's random walk has a trend with a prior, which it never uses.
            trend = values["ets_trend_start"][0]
            offset += (trend / 0.1) ** 2 / 2 + math.log(0.1 * math.sqrt(
                2 * math.pi))
        if "psi" in values:
            # The log concentration of each sample, with the error in it.
            ours["psi"] = values["psi"]
        density = model.log_density(free, propto=False, jacobian=False)
        point = dict(values=ours, offset=offset, log_density=density)
        if data["h"] > 0:
            later = {}
            for key, value in zip(
                model.param_names(include_tp=True, include_gq=True),
                model.param_constrain(free, include_tp=True, include_gq=True,
                                      rng=model.new_rng(1))
            ):
                later.setdefault(key.split(".")[0], []).append(value)
            point["R"] = later["R_forecast"]
            if option != "default":
                point["concentration"] = np.exp(
                    later["kappa_log_forecast"]).tolist()
        points.append(point)

    day = np.array(flat(data["sample_to_date"]))
    measured = np.array(flat(data["measure_to_sample"]))
    saved = dict(
        days=day[measured - 1].tolist(),
        samples=flat(data["measured_concentrations"]), flow=data["flow"],
        load_per_case=float(flat(data["load_mean"])[0]),
        residence_dist=flat(data["residence_dist"]),
        generation_dist=data["generation_dist"],
        shedding_dist=data["shedding_dist"],
        incubation_dist=data["incubation_dist"],
        start=data["iota_log_seed_intercept_prior"],
    )
    if name == "partitions":
        saved.update(samples=counts["positive"], total=counts["total"])
    if data["h"] > 0:
        saved["flow"] = data["flow"][: -data["h"]]
        saved["flow_later"] = data["flow"][-data["h"]:]
        saved["damping"] = data["forecast_damping"]
    if option in ("piecewise", "changepoint_splines"):
        saved["windows"] = flat(data["scp_n_knots"])[0]
        saved["timing"] = [data["scp_alpha_base"], data["scp_alpha_adjusted"]]
    with open(f"{name}.json", "w") as file:
        json.dump(dict(data=saved, points=points), file, ensure_ascii=False)
        file.write("\n")
    print(name, len(base), [round(p["log_density"], 2) for p in points])
