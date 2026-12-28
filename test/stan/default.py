"""Evaluate EpiSewer's Stan model at six points and write default.json.

Run after default.R, with the path of EpiSewer's inst/stan/EpiSewer_main.stan:
    python default.py path/to/EpiSewer_main.stan
"""
import json
import re
import sys

import bridgestan
import numpy as np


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


data = json.load(open("default_data.json"))
start = json.load(open("default_start.json"))
model = retry(lambda text: bridgestan.StanModel(sys.argv[1], text), data)
base = retry(model.param_unconstrain_json, start)

# Our order of the parameters, by their names in the Stan file.
order = [
    "gp_length", "gp_sigma", "gp_noise_raw", "gp2_length", "gp2_sigma",
    "gp2_noise_raw", "iota_log_seed_intercept", "iota_log_seed_sd",
    "iota_log_ar_noise", "zeta_raw_approx", "epsilon", "nu_upsilon_a", "I",
]
names = [name.split(".")[0] for name in model.param_names()]
rng = np.random.default_rng(1)
points = []
for i in range(6):
    free = base + (0 if i == 0 else 0.1 * rng.normal(size=base.size))
    values = model.param_constrain(free)
    x = [v for key in order for n, v in zip(names, values) if n == key]
    density = model.log_density(free, propto=False, jacobian=False)
    points.append(dict(x=x, log_density=density))

concentration = [None] * data["T"]
for value, sample in zip(
    data["measured_concentrations"], data["measure_to_sample"]
):
    concentration[data["sample_to_date"][sample - 1] - 1] = value
kept = ("flow", "generation_dist", "shedding_dist", "incubation_dist")
saved = dict(
    concentration=concentration, load_per_case=float(data["load_mean"]),
    **{key: data[key] for key in kept}
)
with open("default.json", "w") as file:
    json.dump(dict(data=saved, points=points), file)
