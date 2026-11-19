# The C library from Julia via ccall: a run compared with the command line's, and an error.
#   ./build.sh && ./build.sh library && julia tests/library_test.jl

using Libdl

const root = normpath(joinpath(@__DIR__, ".."))
const lib = joinpath(root, "bin", "libectophys." * Libdl.dlext)

# NA reads as NaN
function read_csv(path)
    lines = filter(!isempty, readlines(path))
    names = [strip(name, '"') for name in split(lines[1], ",")]
    number(text) = text == "NA" ? NaN : parse(Float64, text)
    rows = [number.(split(line, ",")) for line in lines[2:end]]
    columns = [[row[j] for row in rows] for j in eachindex(names)]
    return names, columns
end

error_text(call) = unsafe_string(ccall((:ectophys_error, lib), Cstring, (Ptr{Cvoid},), call))

function result_columns(call)
    rows = ccall((:ectophys_result_rows, lib), UInt64, (Ptr{Cvoid},), call)
    count = ccall((:ectophys_result_columns, lib), UInt64, (Ptr{Cvoid},), call)
    columns = Dict{String,Vector{Float64}}()
    for j in 0:Int(count)-1 # count is unsigned: 0:count-1 would wrap at 0
        name = unsafe_string(ccall((:ectophys_result_name, lib), Cstring, (Ptr{Cvoid}, UInt64), call, j))
        values = Vector{Float64}(undef, rows)
        ccall((:ectophys_result_numbers, lib), Cvoid, (Ptr{Cvoid}, UInt64, Ptr{Float64}), call, j, values)
        columns[name] = values
    end
    return columns
end

environment = joinpath(root, "tests", "data", "madison_year_open.csv")
names, columns = read_csv(environment)

call = ccall((:ectophys_begin, lib), Ptr{Cvoid}, ())
for (name, values) in zip(names, columns)
    ccall((:ectophys_environment_column, lib), Cint, (Ptr{Cvoid}, Cstring, Ptr{Float64}, UInt64),
          call, name, values, length(values))
end
status = ccall((:ectophys_run, lib), Cint, (Ptr{Cvoid},), call)
status == 0 || error("the run failed: ", error_text(call))
result = result_columns(call)
ccall((:ectophys_end, lib), Cvoid, (Ptr{Cvoid},), call)

output = tempname() * ".csv"
run(pipeline(`$(joinpath(root, "bin", "ectophys")) - $environment $output`, stderr = devnull))
program_names, program_columns = read_csv(output)
rm(output); rm(output * ".info")
# the CSV has 10 digits; on Windows the C runtime's exp, log and pow (one DLL per process) can
# round a last digit differently in Julia, which the step control carries up to its tolerance
tolerance = Sys.iswindows() ? 1e-3 : 5e-10
worst, worst_name, first_row, first_name = 0.0, "", typemax(Int), ""
for (name, values) in zip(program_names, program_columns)
    for (row, (a, b)) in enumerate(zip(result[name], values))
        isnan(a) && isnan(b) && continue
        difference = abs(a - b) / max(abs(b), 1e-300)
        difference > worst && (global worst, worst_name = difference, name)
        difference > tolerance && row < first_row && (global first_row, first_name = row, name)
    end
end
if worst > tolerance
    # a difference from the first row points at the inputs or the arithmetic; a later one at a
    # last digit carried by the step control
    println("julia: first difference at row $first_row ($first_name), the largest in $worst_name; ",
            "the first row's time_s and temperature_core_C: library ", result["time_s"][1], " ",
            result["temperature_core_C"][1], ", program ", program_columns[findfirst(==("time_s"), program_names)][1],
            " ", program_columns[findfirst(==("temperature_core_C"), program_names)][1])
    error("the run differs from the command line's: largest relative difference ", worst)
end
println("julia: $(length(result["time_s"])) rows, the command line's to its 10 digits (largest relative difference $worst)")

call = ccall((:ectophys_begin, lib), Ptr{Cvoid}, ())
status = ccall((:ectophys_parameter, lib), Cint, (Ptr{Cvoid}, Cstring, Cstring), call, "standard_mass_g", "abc")
message = error_text(call)
ccall((:ectophys_end, lib), Cvoid, (Ptr{Cvoid},), call)
(status == 1 && message == "parameter standard_mass_g: not a number: abc") || error("unexpected error: ", message)
println("julia: an error comes back with its message")

call = ccall((:ectophys_begin, lib), Ptr{Cvoid}, ())
status = ccall((:ectophys_table_file, lib), Cint, (Ptr{Cvoid}, Cstring), call, environment)
status == 0 || error("the table file failed: ", error_text(call))
table = result_columns(call)
ccall((:ectophys_end, lib), Cvoid, (Ptr{Cvoid},), call)
all(table[name] == values for (name, values) in zip(names, columns)) || error("the table file differs from the file")
println("julia: a table file reads as the file")
