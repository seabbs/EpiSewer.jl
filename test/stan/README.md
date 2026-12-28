# Densities from EpiSewer's Stan model

Each JSON file is for one option, and holds made-up data, four sets of parameter values by name, and the log density that EpiSewer's own Stan file gives each.
They were written with EpiSewer 56f873c and BridgeStan 2.9.0.

- `options.R` makes the data and EpiSewer's model for each option, without fitting it.
- `options.py` evaluates the Stan file and writes the JSON files.

The density keeps its constants and leaves out the Jacobian of Stan's transformations.
`offset` is what has to be added to Stan's density where its parameters differ from ours, such as noise that it samples and never uses.

EpiSewer is by Adrian Lison and colleagues, under the MIT licence.
The shedding weights in the data are invented.
