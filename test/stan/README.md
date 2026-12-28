# Densities from EpiSewer's Stan model

`default.json` holds made-up data, six sets of parameter values and the log density that EpiSewer's own Stan file gives each.
It was written with EpiSewer 56f873c and BridgeStan 2.9.0.

- `default.R` makes the data and EpiSewer's default model, without fitting it.
- `default.py` evaluates the Stan file and writes the JSON file.

The density keeps its constants and leaves out the Jacobian of Stan's transformations.
The parameter values are in the order of `parameter_rows`.

EpiSewer is by Adrian Lison and colleagues, under the MIT licence.
The shedding weights in the data are invented.
