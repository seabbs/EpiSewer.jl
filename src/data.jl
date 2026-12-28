# Zurich SARS-CoV-2 example data loader.
#
# The CSV files are written by `data/raw/extract_zurich.R`.

const _EXAMPLE_DATA_DIR = joinpath(@__DIR__, "..", "data", "example_zurich")

@doc raw"""
    example_data()

Daily SARS-CoV-2 concentrations, flows and cases at the Zurich treatment
plant, from 1 January to 30 April 2022.

These are the example data of the EpiSewer R package, which EAWAG gave to the
public domain.
The result has the tables `measurements`, `flows` and `cases`, with `missing`
on days with no value.

# Examples

```jldoctest
julia> using EpiSewer

julia> size(EpiSewer.example_data().measurements)
(120, 2)
```
"""
function example_data()
    measurements = CSV.read(
        joinpath(_EXAMPLE_DATA_DIR, "measurements.csv"), DataFrame;
        missingstring = "NA",
        types = Dict(
            "date" => Date, "concentration" => Union{Missing, Float64}
        ),
    )
    flows = CSV.read(
        joinpath(_EXAMPLE_DATA_DIR, "flows.csv"), DataFrame;
        types = Dict("date" => Date, "flow" => Float64),
    )
    cases = CSV.read(
        joinpath(_EXAMPLE_DATA_DIR, "cases.csv"), DataFrame;
        missingstring = "NA",
        types = Dict("date" => Date, "cases" => Union{Missing, Float64}),
    )
    return (measurements = measurements, flows = flows, cases = cases)
end
