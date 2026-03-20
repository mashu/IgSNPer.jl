"""
Report writer abstractions for output formatting.
"""

export ReportWriter, TsvReportWriter, write_aggregated_report, write_final_report

abstract type ReportWriter end

struct TsvReportWriter <: ReportWriter end

function write_aggregated_report(::TsvReportWriter, filepath::AbstractString, variants_df::DataFrame)
    CSV.write(filepath, variants_df, delim='\t')
end

function write_final_report(::TsvReportWriter, filepath::AbstractString, summary_df::DataFrame)
    CSV.write(filepath, summary_df, delim='\t')
end
