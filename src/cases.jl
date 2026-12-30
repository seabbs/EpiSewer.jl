# --- The model of reported cases ---------------------------------------------
#
# These two know nothing of `sewer_model` or its options, which only call them.

# The cases expected on each day, from the infections whose incubation period
# ends on each day. The first `lead` days come before the first count.
_expected_cases(ill, report, ascertainment; lead) =
    ascertainment .* report(ill; start = lead + 1)

# The log density of counts with variance `mean + overdispersion * mean^2`.
function _cases_logpdf(expected, overdispersion, counts)
    laws = map(expected) do mean
        reparameterise(
            NegativeBinomial; mean, overdispersion, check_args = false
        )
    end
    return _total_logpdf(laws, counts)
end

# The delay as a convolution, the same on every date or a column for each.
_reports(chances::AbstractVector) = Convolution(chances)
_reports(chances::AbstractMatrix) = Convolution(TimeVarying(chances, Primary()))

function _reporting(delay)
    chances = delay isa AbstractMatrix ? delay : _daily(delay)
    all(>=(0), chances) && all(<=(1 + 1.0e-6), sum(chances; dims = 1)) || throw(
        ArgumentError(
            "the delay must hold the chance of each number of days, 0 or " *
                "more and adding up to 1 at most"
        )
    )
    return chances
end

# --- The options -------------------------------------------------------------

@doc raw"""
    cases_observe(delay; ascertainment, overdispersion)

Fit reported cases along with the samples, as both follow the same infections.

Infections go through the incubation period of
[`sewer_assumptions`](@ref) and then `delay`, and a share of them is reported.
The counts have a negative binomial distribution, with variance
`mean + overdispersion * mean^2`.

Give the counts to [`sewer_data`](@ref) as `cases`.

# Arguments

- `delay`: the chance of each number of days from the end of the incubation
  period to the report, from 0 days on, or a distribution in days.
  When the chances depend on the date, give a matrix with a row for each number
  of days and a column for each date.
  With `n` rows, the first column is `n - 1` days before the first count, and
  the last is the last day.
  The `chances` of a delay from ReportingDelays, such as a `weekday_effect`,
  are such a matrix.

# Keyword Arguments

A number is fixed, and a distribution is a prior.

- `ascertainment`: the reported cases for each infection.
  It is measured against the `load_per_case` of
  [`sewer_assumptions`](@ref): when that was worked out from reported cases,
  infections are in units of reported cases and this is near 1.
- `overdispersion`: how much more the counts vary than a Poisson distribution.

# Examples

```jldoctest
julia> using EpiSewer

julia> cases = EpiSewer.cases_observe([0.2, 0.5, 0.3]; ascertainment = 0.4);

julia> cases.settings.ascertainment
0.4
```
"""
function cases_observe(
        delay; ascertainment, overdispersion = _positive(0, 0.2)
    )
    chances = _reporting(delay)
    return Choice(
        :cases_observe; delay = chances, ascertainment, overdispersion
    ) do series
        (; data) = series
        haskey(data, :cases) || throw(
            ArgumentError(
                "cases_observe needs the counts: " *
                    "`sewer_data(concentration, flow; cases)`"
            )
        )
        before = size(chances, 1) - 1
        dates = data.case_series_days + before
        chances isa AbstractMatrix && size(chances, 2) != dates && throw(
            DimensionMismatch(
                "the delay needs a column for each of $dates dates, from " *
                    "$before days before the first count to the last day, " *
                    "got $(size(chances, 2))"
            )
        )
        report = _reports(chances)
        # Of everyone whose incubation period has ended, the last `dates` days.
        return Part((; ascertainment, overdispersion)) do θ, ill
            _expected_cases(
                ill[(end - dates + 1):end], report, θ.ascertainment;
                lead = before
            )
        end
    end
end

@doc raw"""
    cases_none()

Fit the samples alone.

# Examples

```jldoctest
julia> using EpiSewer

julia> EpiSewer.cases_none()
cases_none()
```
"""
cases_none() = Choice(:cases_none) do series
    haskey(series.data, :cases) && throw(
        ArgumentError(
            "the data have cases: say how they are reported, with " *
                "`cases = EpiSewer.cases_observe(delay; ascertainment)`, or " *
                "leave them out of `sewer_data`"
        )
    )
    return Part(Returns(nothing), (;))
end

# The days before the samples start that the cases need infections for, past
# the incubation period.
function _case_days_before(choice, data)
    haskey(choice.settings, :delay) && haskey(data, :cases) || return 0
    return data.case_series_days - length(data.flow) +
        size(choice.settings.delay, 1) - 1
end

_score_cases(::Nothing, values, observed) = false
function _score_cases(expected::AbstractVector, values, observed::NamedTuple)
    (; cases, case_days) = observed
    return _cases_logpdf(expected[case_days], values.overdispersion, cases)
end
_score_cases(expected::AbstractVector, values, observed) = throw(
    ArgumentError(
        "this model has cases, so fit it to all of the data, as in " *
            "`to_wren(model, data)`"
    )
)
