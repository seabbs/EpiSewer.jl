# PACKAGE-OWNED — scaffold writes this once and never overwrites it.
#
# Optional JET configuration for the isolated runner (test/jet/runtests.jl).
# If this file defines `JET_REPORT_FILTER` (a `report -> Bool` predicate; a
# report is kept when it returns `true`), the runner switches from
# `test_package` to `report_package` + filter and fails only on kept reports.
#
# No `JET_REPORT_FILTER` keeps the strict default (fail on any report).
