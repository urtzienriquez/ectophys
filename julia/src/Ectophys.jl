# Julia interface to the ectophys model, the counterpart of the R package (r/R/ectophys.R). A
# Julia package in development mode: added once, it is then read from this folder, so a new
# Julia session always uses the files as they are,
#   ] dev ~/Documents/GitHub/ectophys/julia
# and then:
#   using Ectophys, CSV, DataFrames
#   site = model_environment(CSV.read("madison_year_open.csv", DataFrame))   # the environment
#   newt = model_parameters("newt"; standard_mass_g = 8)                      # the animal
#   settings = model_settings(; on_lethal_dehydration = "rehydrate")          # the run
#   out = run_model(site, newt, settings)        # a DataFrame, one row per hour
#   run_info(out)                                # how the run ended
#
#   model_values()       # every parameter: group, type, topic, hourly, default, allowed, description
#
# The model is compiled (src/apps/ectophys.cpp, the C library of src/apps/ectophys.h) the first
# time it is used, into .julia_cache/, and again only when a file in src/ changes; Julia calls
# it with ccall. As in R, a run is three objects: the environment (a table, or the values of a
# microclimate), the parameters of the animal and the settings of the run, each with what it
# starts from and the changes to it; a value not given takes its built-in default (for the
# animal, Tracy's 1976 leopard frog). Needs DataFrames and a C++17 compiler (g++, or $CXX).

module Ectophys

using DataFrames, Dates, Libdl, SHA

export model_values, model_defaults, model_presets, model_parameters, model_settings, model_environment,
       model_life_cycle, model_period, body_state, run_model, run_models, run_deb, run_info, body_geometry,
       core_from_skin, write_model_input, environment_at, explain_behaviour

const root = normpath(joinpath(@__DIR__, "..", ".."))  # the ectophys folder (this file: julia/src/)

# ---- the library: compiled when the sources change, then loaded ----

const handle = Ref{Ptr{Cvoid}}(C_NULL)

# every source of the library (not the command-line program), named by its path and contents
function source_key()
    files = String[]
    for (dir, _, names) in walkdir(joinpath(root, "src")), name in names
        path = joinpath(dir, name)
        (endswith(name, ".cpp") || endswith(name, ".h")) && !endswith(path, joinpath("apps", "main.cpp")) &&
            push!(files, path)
    end
    context = SHA.SHA1_CTX()
    for path in sort(files)
        SHA.update!(context, Vector{UInt8}(relpath(path, root)))
        SHA.update!(context, read(path))
    end
    return bytes2hex(SHA.digest!(context))[1:16]
end

function library()
    handle[] == C_NULL || return handle[]
    cache = joinpath(root, ".julia_cache")
    mkpath(cache)
    path = joinpath(cache, "libectophys_$(source_key()).$(Libdl.dlext)")
    if !isfile(path)
        @info "compiling ectophys for Julia (only after the C++ code changes) ..."
        foreach(f -> rm(joinpath(cache, f)), readdir(cache))
        building = path * ".part"  # renamed when complete: another process never loads half a build
        compiler = get(ENV, "CXX", "g++")
        static = Sys.iswindows() ? `-static` : `` # MinGW's runtime linked in: the DLL loads alone
        run(`$compiler -std=c++17 -Wall -Wextra -O3 -DNDEBUG -fPIC -shared -fvisibility=hidden $static
             $(joinpath(root, "src", "apps", "ectophys.cpp")) -o $building`)
        mv(building, path)
    end
    handle[] = Libdl.dlopen(path)
    return handle[]
end

# the address of a function of the library (a lookup takes about a microsecond)
c(name::Symbol) = Libdl.dlsym(library(), name)

# ---- a call of the library ----

error_text(call) = unsafe_string(ccall(c(:ectophys_error), Cstring, (Ptr{Cvoid},), call))
check(call, status) = status == 0 || error("ectophys: ", error_text(call))

# a call, ended whatever happens inside
function with_call(f)
    call = ccall(c(:ectophys_begin), Ptr{Cvoid}, ())
    try
        return f(call)
    finally
        ccall(c(:ectophys_end), Cvoid, (Ptr{Cvoid},), call)
    end
end

# what a call is given: the library keeps the first error, which the calculation's check reports
give_parameter(call, key, value) = ccall(c(:ectophys_parameter), Cint, (Ptr{Cvoid}, Cstring, Cstring), call, key, value)

function give_column(call, name, column)
    values = Float64[ismissing(x) ? NaN : Float64(x) for x in column]
    ccall(c(:ectophys_environment_column), Cint, (Ptr{Cvoid}, Cstring, Ptr{Float64}, UInt64), call, name, values,
          length(values))
end

function give_microclimate(call, name, value)
    values = value isa Number ? [Float64(value)] : Float64[ismissing(x) ? NaN : Float64(x) for x in vec(value)]
    rows, columns = value isa AbstractMatrix ? size(value) : (length(values), 1)
    ccall(c(:ectophys_microclimate), Cint, (Ptr{Cvoid}, Cstring, Ptr{Float64}, UInt64, UInt64), call, name, values,
          rows, columns)
end

# the columns of the result, as a data frame (numbers, NaN where a value does not apply; or texts)
function result(call)
    # counts as Int: an unsigned 0 - 1 would wrap around to 2^64 - 1 in the ranges below
    rows = Int(ccall(c(:ectophys_result_rows), UInt64, (Ptr{Cvoid},), call))
    count = Int(ccall(c(:ectophys_result_columns), UInt64, (Ptr{Cvoid},), call))
    table = DataFrame()
    for j in 0:(count - 1)
        name = unsafe_string(ccall(c(:ectophys_result_name), Cstring, (Ptr{Cvoid}, UInt64), call, j))
        if ccall(c(:ectophys_result_is_text), Cint, (Ptr{Cvoid}, UInt64), call, j) != 0
            # a missing text (NULL) is missing
            text(i) = (p = ccall(c(:ectophys_result_text), Ptr{UInt8}, (Ptr{Cvoid}, UInt64, UInt64), call, j, i);
                       p == C_NULL ? missing : unsafe_string(p))
            table[!, name] = [text(i) for i in 0:(rows - 1)]
        else
            values = Vector{Float64}(undef, rows)
            ccall(c(:ectophys_result_numbers), Cvoid, (Ptr{Cvoid}, UInt64, Ptr{Float64}), call, j, values)
            table[!, name] = values
        end
    end
    n = Int(ccall(c(:ectophys_result_info_count), UInt64, (Ptr{Cvoid},), call))
    info = Dict{String,String}()
    for i in 0:(n - 1)
        name = unsafe_string(ccall(c(:ectophys_result_info_name), Cstring, (Ptr{Cvoid}, UInt64), call, i))
        info[name] = unsafe_string(ccall(c(:ectophys_result_info_value), Cstring, (Ptr{Cvoid}, UInt64), call, i))
    end
    isempty(info) || metadata!(table, "info", info)
    return table
end

# ---- the values of the model ----

const value_table = Ref{Union{Nothing,DataFrame}}(nothing)

"""
    model_values(group = nothing)

Every parameter of a run: name, group (`"animal_parameters"`, `"run_settings"` or
`"environment_conditions"`), type, topic, hourly, default (as text), allowed (a number's range, a
keyword's words) and description; of one group only if `group` is given.
"""
function model_values(group = nothing)
    if value_table[] === nothing
        value_table[] = with_call() do call
            check(call, ccall(c(:ectophys_parameter_table), Cint, (Ptr{Cvoid},), call))
            result(call)
        end
    end
    table = value_table[]
    return group === nothing ? copy(table) : table[table.group .== group, :]
end

# a value written as text (a default, or a file's) as a Julia value of its type (model_values())
function parse_value(text::AbstractString, type::AbstractString)
    parts = filter(!isempty, strip.(split(text, ',')))
    type == "flag" && return text == "true" # the library writes a flag true or false
    type == "number" && return parse(Float64, text)
    type == "numbers" && return parse.(Float64, parts)
    type in ("texts", "keywords") && return String.(parts)
    return String(text)
end

"""
    model_defaults(group = nothing)

The built-in defaults, by name, each as a Julia value (of one group if `group` is given).
"""
model_defaults(group = nothing) =
    Dict(String(row.name) => parse_value(row.default, row.type) for row in eachrow(model_values(group)))

"the names of the presets (presets/*.txt), for model_parameters(name)"
model_presets() = [splitext(f)[1] for f in readdir(joinpath(root, "presets")) if endswith(f, ".txt")]

# A value as the model reads it: text, numbers with every digit, lists joined by commas.
text_of(x::AbstractString) = String(x)
text_of(x::Symbol) = String(x)
text_of(x::Bool) = x ? "true" : "false"
text_of(x::Real) = string(Float64(x)) # NaN too: the model refuses it, by name
text_of(::Missing) = "NaN"
text_of(x::AbstractVector) = join(text_of.(x), ", ")

# the values of one group, by name, checked against model_values()
struct Values
    group::String
    values::Vector{Pair{String,String}}
end
# the values to start from, of the group of their constructor (a copy)
function start_values(start::Values, group)
    start.group == group ||
        error("$(constructors[group]): start from $(constructors[group])(), not $(constructors[start.group])()")
    return Values(group, copy(start.values))
end

const constructors = Dict("animal_parameters" => "model_parameters", "run_settings" => "model_settings",
                          "environment_conditions" => "model_environment")

# changes as name => value: a NamedTuple by pairs(); pairs (a vector, a tuple), a Dict or keywords as they are
name_value_pairs(changes) = changes isa NamedTuple ? pairs(changes) : changes

function add_values!(values::Values, changes)
    names = [String(key) for (key, _) in name_value_pairs(changes)]
    with_call() do call # known, of the group, once (the model's check, as every front end's)
        check(call, ccall(c(:ectophys_check_values), Cint, (Ptr{Cvoid}, Cstring, Ptr{Cstring}, UInt64, Cstring), call,
                          values.group, names, length(names), "$(constructors[values.group])() given"))
    end
    for (key, value) in name_value_pairs(changes)
        name = String(key)
        filter!(p -> p.first != name, values.values)
        push!(values.values, name => text_of(value))
    end
    return values
end

Base.show(io::IO, v::Values) = print(io, "ectophys $(v.group): ",
                                     isempty(v.values) ? "the defaults" : join(["$k = $x" for (k, x) in v.values], ", "))

"""
    model_parameters(start = nothing; changes...)

The parameters of the animal: from the defaults (Tracy's leopard frog), a preset
(`"newt"`, see `model_presets()`), a file of `key = value` lines or another `model_parameters()`,
then the changes: `model_parameters("newt"; standard_mass_g = 8)`.
"""
function model_parameters(start = nothing; changes...)
    values = start isa Values ? start_values(start, "animal_parameters") : Values("animal_parameters", Pair{String,String}[])
    if start isa AbstractString
        preset = joinpath(root, "presets", start * ".txt") # a preset first, as in R
        path = isfile(preset) ? preset : start
        isfile(path) || error("model_parameters: no preset or file $start (presets: $(join(model_presets(), ", ")))")
        add_values!(values, read_value_file(path))
    end
    return add_values!(values, changes)
end

"""
    model_settings(start = nothing; changes...)

The settings of the run (mode, processes, solver, what to do at events), from the defaults or
another `model_settings()`: `model_settings(; mode = "steady_state", deb = "std")`.
"""
function model_settings(start = nothing; changes...)
    values = start isa Values ? start_values(start, "run_settings") : Values("run_settings", Pair{String,String}[])
    start isa AbstractString && add_values!(values, read_value_file(start))
    return add_values!(values, changes)
end

# a file read by the library (the command line's reader): its key = value lines (a section
# refused), or a life cycle file's rows (section, key, value, selection); a DataFrame
function value_lines(path)
    with_call() do call
        check(call, ccall(c(:ectophys_value_file), Cint, (Ptr{Cvoid}, Cstring), call, path))
        result(call)
    end
end
function life_cycle_rows(path)
    with_call() do call
        check(call, ccall(c(:ectophys_life_cycle_rows), Cint, (Ptr{Cvoid}, Cstring), call, path))
        result(call)
    end
end
# a period's hours file, read by the library (the command line's reader): its first column
function period_hours(path)
    with_call() do call
        check(call, ccall(c(:ectophys_period_hours_file), Cint, (Ptr{Cvoid}, Cstring), call, path))
        result(call).hours
    end
end
function read_value_file(path)
    lines = value_lines(path)
    return [String(k) => String(v) for (k, v) in zip(lines.key, lines.value)]
end

"""
    model_environment(data; conditions...)

The site: a table (a DataFrame with the columns of an environment, one row per hour: time_s,
temperature_air_C, humidity_air_percent, ...; one place), the path of a microclimate folder
written by write_model_input() (in R or Julia), or the values of a microclimate (a Dict of name =>
number, hourly vector or hours x nodes matrix, the names of struct Microclimate in
src/environment/microhabitats.h: solar_global_W_m2, open_temperature_air_C,
open_soil_temperature_C, ...; with behaviour, the animal chooses its place every hour), and the
conditions it does not give (soil, food, ...). With no data, only conditions: the environment of
run_deb().
"""
function model_environment end

# the site of a run: its data (a table, a microclimate, or the path of a microclimate folder)
# and its conditions
struct Environment
    data::Union{DataFrame,AbstractDict,AbstractString}
    conditions::Values
end
model_environment(data::Union{DataFrame,AbstractDict}; conditions...) =
    Environment(with_hourly(data, conditions)...)
# only conditions (run_deb): a table with no weather, which holds the conditions given hourly
model_environment(; conditions...) = Environment(with_hourly(DataFrame(), conditions)...)
# whether an environment holds only conditions (no weather)
only_conditions(e::Environment) = e.data isa DataFrame && all(in(hourly_names()), names(e.data))
# a microclimate folder written by write_model_input() (in R or Julia): its path, and the
# conditions of its environment.txt
function model_environment(folder::AbstractString; conditions...)
    isfile(joinpath(folder, "climate.csv")) || error("model_environment: $folder is not a microclimate folder (no climate.csv)")
    values = Values("environment_conditions", Pair{String,String}[])
    file = joinpath(folder, "environment.txt")
    isfile(file) && add_values!(values, read_value_file(file))
    Environment(with_hourly(abspath(folder), conditions, values)...)
end
model_environment(e::Environment; conditions...) =
    Environment(with_hourly(e.data, conditions, Values("environment_conditions", copy(e.conditions.values)))...)

# The conditions given hourly (the food deb_X and deb_X_<kind>, the water to drink
# drinking_water_available; a vector, one value per hour or row) go, under their names, with the
# hours of the environment: into the microclimate or the columns of the table; the model chooses
# the food of each place (food_density) and checks the lengths. A folder has them in its
# climate.csv. Returns the data and the other conditions, added to `values`.
is_hourly(name, value) = value isa AbstractVector && length(value) > 1 && name in hourly_names()
const hourly_names_found = String[]
function hourly_names() # the model's rule (model_values), read once
    if isempty(hourly_names_found)
        table = model_values()
        append!(hourly_names_found, table.name[table.hourly .== "true"])
    end
    hourly_names_found
end
function with_hourly(data, conditions, values = Values("environment_conditions", Pair{String,String}[]))
    hourly = [String(key) => value for (key, value) in conditions if is_hourly(String(key), value)]
    if !isempty(hourly)
        data isa AbstractString &&
            error("model_environment: hourly conditions ($(join(first.(hourly), ", "))) of a microclimate folder go into its climate.csv")
        data = data isa DataFrame ? copy(data) : Dict{String,Any}(String(name) => value for (name, value) in data)
        for (name, value) in hourly
            if data isa DataFrame # as given (missing: NaN where the model reads it)
                data[!, name] = collect(value)
            else
                data[name] = collect(value)
            end
        end
    end
    # the values of a microclimate given as conditions (as R moves them from a micro output): into
    # the microclimate's Dict, the diffuse fraction under its name there
    microclimate_names = Dict("solar_diffuse_fraction" => "diffuse_fraction", "temperature_water_profile_C" =>
                              "temperature_water_profile_C", "water_depth_cm" => "water_depth_cm",
                              "water_ice_m" => "water_ice_m")
    given = [String(key) => value for (key, value) in conditions if haskey(microclimate_names, String(key))]
    if !isempty(given) && data isa AbstractDict
        data = Dict{String,Any}(String(name) => value for (name, value) in data)
        for (name, value) in given
            data[microclimate_names[name]] = value
        end
    end
    # (with a table or a folder they go to the model, which refuses them)
    others = [key => value for (key, value) in conditions
              if !is_hourly(String(key), value) && !(data isa AbstractDict && haskey(microclimate_names, String(key)))]
    return data, add_values!(values, others)
end

Base.show(io::IO, e::Environment) =
    print(io, "ectophys environment: ",
          only_conditions(e) ? "only conditions" :
          e.data isa DataFrame ? "a table of $(nrow(e.data)) rows" : e.data isa AbstractString ? "the microclimate folder $(e.data)" : "a microclimate",
          isempty(e.conditions.values) ? "" : ", " * join(["$k = $x" for (k, x) in e.conditions.values], ", "))

function give_values(call, objects...)
    for object in objects, (key, value) in object.values
        give_parameter(call, key, value)
    end
end

function give_environment(call, environment::Environment)
    if environment.data isa AbstractString
        check(call, ccall(c(:ectophys_microclimate_folder), Cint, (Ptr{Cvoid}, Cstring), call, environment.data))
    elseif environment.data isa DataFrame
        for name in names(environment.data)
            column = environment.data[!, name]
            if name == "date" && nonmissingtype(eltype(column)) <: DateTime
                # the dates as the model reads them: seconds since 1970-01-01 on their clock (as R)
                give_column(call, "date_s", [ismissing(d) ? NaN : datetime2unix(d) for d in column])
            elseif nonmissingtype(eltype(column)) <: Real
                give_column(call, name, column)
            else # text: refused by the model where it reads it, skipped elsewhere
                ccall(c(:ectophys_environment_column), Cint, (Ptr{Cvoid}, Cstring, Ptr{Float64}, UInt64), call, name,
                      C_NULL, 0)
            end
        end
    else
        for (name, value) in environment.data
            value === nothing || give_microclimate(call, String(name), value)
        end
    end
end

# ---- life cycles ----

"a period of a life cycle: its changes to the animal and when it holds (model_period)"
struct Period
    changes::Vector{Pair{String,String}}
    stages::Vector{String}
    days::String         # as the model reads them: "80-150, 200" ("" = none)
    hours_of_day::String
    hours::Vector{Float64}
end

"""
    model_period(changes; stages = [], days = [], hours_of_day = [], hours = [])

The changes to the animal (a NamedTuple or pairs) in some hours, for model_life_cycle(): its
days of the year and its hours of the day (0-23), numbers or text as in a life cycle file
("80-150, 200"), or true/false for every hour of the environment
(every one given must hold), and the stages it applies to (none: all; needs deb).
"""
function model_period(changes; stages = String[], days = Float64[], hours_of_day = Float64[], hours = Float64[])
    Period([String(k) => text_of(v) for (k, v) in name_value_pairs(changes)], String.(vcat(stages)), text_of(days),
           text_of(hours_of_day), Float64.(hours))
end

"a life cycle: the animal of each stage (embryo, larva, juvenile, adult), and the periods"
struct LifeCycle
    stages::Vector{Values}
    periods::Vector{Tuple{String,Values,Period}} # name, its animal, when it holds
end

const stage_names = ["embryo", "larva", "juvenile", "adult"]

"""
    model_life_cycle(animal; embryo, larva, juvenile, adult, periods = Pair{String,Period}[])
    model_life_cycle(file)

A life cycle: the animal (model_parameters()) and its changes at each stage (a NamedTuple or
pairs) and in each period (name => model_period()); or a life cycle file, as the command line
reads it (the animal, then [stage ...] and [period ...] sections).
"""
function model_life_cycle(animal::Values; embryo = nothing, larva = nothing, juvenile = nothing, adult = nothing,
                          periods = Pair{String,Period}[])
    start_values(animal, "animal_parameters")
    changed(changes) = changes === nothing ? animal : add_values!(start_values(animal, "animal_parameters"), changes)
    LifeCycle([changed(changes) for changes in (embryo, larva, juvenile, adult)],
              [(String(name), changed(period.changes), period) for (name, period) in periods])
end
function model_life_cycle(file::AbstractString)
    lines = life_cycle_rows(file)
    # the changes of a section, or (selection) the keys of a period that say when it holds
    rows(section, selection = "false") = [String(k) => String(v) for (s, k, v, w) in
                                          zip(lines.section, lines.key, lines.value, lines.selection)
                                          if s == section && w == selection && k != ""] # not a header
    animal = add_values!(Values("animal_parameters", Pair{String,String}[]), rows(""))
    stages = Dict{Symbol,Any}()
    periods = Pair{String,Period}[]
    for section in unique(filter(!=(""), lines.section))
        kind, name = split(section, ' '; limit = 2) # "stage <stage>" or "period <name>"
        changes = rows(section)
        if kind == "stage"
            stages[Symbol(name)] = changes
            continue
        end
        selection = Dict(rows(section, "true"))
        hours = !haskey(selection, "hours") ? Float64[] : period_hours(selection["hours"])
        period = Period(changes, haskey(selection, "stages") ? String.(strip.(split(selection["stages"], ','))) : String[],
                        get(selection, "days", ""), get(selection, "hours_of_day", ""), hours)
        push!(periods, String(name) => period)
    end
    model_life_cycle(animal; stages..., periods = periods)
end

# the life cycle given to a call, each stage and period with the settings and conditions
function give_life_cycle(call, cycle::LifeCycle, shared...)
    ccall(c(:ectophys_life_cycle), Cint, (Ptr{Cvoid},), call)
    for (stage, animal) in zip(stage_names, cycle.stages), object in (animal, shared...), (key, value) in object.values
        ccall(c(:ectophys_stage_parameter), Cint, (Ptr{Cvoid}, Cstring, Cstring, Cstring), call, stage, key, value)
    end
    for (name, animal, period) in cycle.periods
        ccall(c(:ectophys_period), Cint, (Ptr{Cvoid}, Cstring, Cstring, Cstring, Ptr{Float64}, UInt64), call, name,
              period.days, period.hours_of_day, period.hours, length(period.hours))
        for object in (animal, shared...), (key, value) in object.values
            ccall(c(:ectophys_period_parameter), Cint, (Ptr{Cvoid}, Cstring, Cstring), call, key, value)
        end
        for stage in period.stages
            ccall(c(:ectophys_period_stage), Cint, (Ptr{Cvoid}, Cstring), call, stage)
        end
    end
end

# a run's inputs given to a call: the animal (or life cycle), the settings, the environment
function give_run(call, environment::Environment, parameters, settings::Values)
    if parameters isa LifeCycle
        give_life_cycle(call, parameters, settings, environment.conditions)
    else
        parameters.group == "animal_parameters" || error("run_model: the parameters must come from model_parameters()")
        give_values(call, parameters, settings, environment.conditions)
    end
    settings.group == "run_settings" || error("run_model: the settings must come from model_settings()")
    give_environment(call, environment)
end

# ---- the calculations ----

"""
    run_model(environment, parameters = model_parameters(), settings = model_settings())

A run: a DataFrame with one row per output time (the temperatures of the body, its mass,
hydration and water potential, every flux of heat and water); `run_info(out)` says how the run
ended.
"""
function run_model(environment::Environment, parameters::Union{Values,LifeCycle} = model_parameters(),
                   settings::Values = model_settings())
    only_conditions(environment) &&
        error("run_model: the environment has no weather: model_environment(a table) or model_environment(a microclimate)")
    output = with_call() do call
        give_run(call, environment, parameters, settings)
        check(call, ccall(c(:ectophys_run), Cint, (Ptr{Cvoid},), call))
        run_output(call, parameters, settings)
    end
    report_stop(output)
    return output
end

# the result of a run, with its information, parameters and settings (as R's attributes)
function run_output(call, parameters, settings)
    output = result(call)
    metadata!(output, "parameters", parameters)
    metadata!(output, "settings", settings)
    return output
end

# a run that stopped early says so (as R)
function report_stop(output::DataFrame)
    info = run_info(output)
    get(info, "stopped_early", "false") == "true" && @info info["stop_notice"] # the model's
end

"""
    run_models(environment, parameters, settings; threads = Sys.CPU_THREADS)

Many runs, each independent of the others, made by the model at once on `threads` threads (the
same as R's run_models and the command line's batch). Each argument is one object, a vector of
them, or a NamedTuple of them, recycled to the longest; the result is a vector, or a NamedTuple
named as the longest when that is one. A run that fails gives its error in its place, with a
warning that names it.
"""
function run_models(environment, parameters, settings; threads = Sys.CPU_THREADS)
    threads isa Integer && threads >= 1 ||
        error("run_models: threads must be a whole number from 1 (the model uses at most as many as it can)")
    as_vector(x) = x isa NamedTuple ? collect(values(x)) : x isa AbstractVector ? x : [x]
    lists = (as_vector(environment), as_vector(parameters), as_vector(settings))
    any(isempty, lists) && error("run_models: give at least one environment, animal and settings")
    n = maximum(length.(lists))
    all(n % length(list) == 0 for list in lists) || error("run_models: the lengths must divide the longest")
    pick(list, i) = list[(i - 1) % length(list) + 1]
    calls = [ccall(c(:ectophys_begin), Ptr{Cvoid}, ()) for _ in 1:n]
    try
        prepared = Any[nothing for _ in 1:n] # a mistake in a run's inputs is its error
        for i in 1:n
            try
                give_run(calls[i], pick(lists[1], i), pick(lists[2], i), pick(lists[3], i))
            catch problem
                prepared[i] = problem
            end
        end
        ccall(c(:ectophys_run_calls), UInt64, (Ptr{Ptr{Cvoid}}, UInt64, UInt64), calls, n, threads)
        outputs = Any[prepared[i] !== nothing ? prepared[i] :
                      isempty(error_text(calls[i])) ?
                      run_output(calls[i], pick(lists[2], i), pick(lists[3], i)) :
                      ErrorException("ectophys: " * error_text(calls[i])) for i in 1:n]
        longest = (environment, parameters, settings)[argmax(length.(lists))]
        labels = longest isa NamedTuple ? String.(collect(keys(longest))) : string.(1:n)
        failed = findall(output -> output isa Exception, outputs)
        isempty(failed) || @warn "run_models: $(length(failed)) of $n runs failed: $(join(labels[failed], ", "))"
        return longest isa NamedTuple ? NamedTuple{keys(longest)}(Tuple(outputs)) : outputs
    finally
        foreach(call -> ccall(c(:ectophys_end), Cvoid, (Ptr{Cvoid},), call), calls)
    end
end

"""
    write_model_input(environment, dir)

Writes a microclimate to the folder `dir` as the command-line program reads it
(src/environment/microclimate_input.h): its values as CSV files (climate.csv, a column per
hourly value; site.csv, the numbers; depths_cm.csv; a file per hours x nodes table) and the
conditions of the environment in environment.txt ("key = value"). The command line takes the
folder as its environment: `bin/ectophys PARAMETER_FILE DIR OUTPUT.csv [SETTINGS_FILE]`.
"""
function write_model_input(environment::Environment, dir::AbstractString)
    environment.data isa AbstractDict ||
        error("write_model_input: the environment must be a microclimate (a table is given to the command line as a CSV file)")
    mkpath(dir)
    with_call() do call # checked as a run reads it, written as the command line reads it (the library's)
        give_environment(call, environment)
        for (key, value) in environment.conditions.values
            give_parameter(call, key, value)
        end
        check(call, ccall(c(:ectophys_write_microclimate_folder), Cint, (Ptr{Cvoid}, Cstring), call, dir))
    end
    return dir
end

"""
    environment_at(environment, parameters = model_parameters(), settings = model_settings())

The environment table where the animal is when it does not move (its usual place: the parameters
microhabitat, shade_percent and water_depth_fraction; the ground at the surface at the
condition substrate_soil_node), from an environment with a microclimate.
"""
function environment_at(environment::Environment, parameters::Values = model_parameters(),
                        settings::Values = model_settings())
    with_call() do call
        give_values(call, parameters, settings, environment.conditions)
        give_environment(call, environment)
        check(call, ccall(c(:ectophys_place_environment), Cint, (Ptr{Cvoid},), call))
        result(call)
    end
end

"""
    explain_behaviour(environment, parameters, settings; day_of_year, hour, temperature_core_C,
                      hydration, microhabitat, shade_percent, water_depth_fraction, time_since_contact_s,
                      orientation, body_state, recovering, thirsty)

One decision of behaviour at the hour of the microclimate of a day of the year and an hour of
the day, for an animal with a core temperature (and, when given, a hydration and a place; the
defaults are the model's): (options = every option predicted, a DataFrame with chosen, steps =
the steps of the rules in words, place = the place chosen, in words).
"""
function explain_behaviour(environment::Environment, parameters::Values, settings::Values; now...)
    with_call() do call
        give_values(call, parameters, settings, environment.conditions)
        give_environment(call, environment)
        for (name, value) in now # the model reads each by its name (and refuses unknown ones)
            ccall(c(:ectophys_moment), Cint, (Ptr{Cvoid}, Cstring, Cstring), call, String(name), text_of(value))
        end
        check(call, ccall(c(:ectophys_explain_behaviour), Cint, (Ptr{Cvoid},), call))
        steps = [unsafe_string(ccall(c(:ectophys_explanation_step), Cstring, (Ptr{Cvoid}, UInt64), call, i))
                 for i in 0:(Int(ccall(c(:ectophys_explanation_step_count), UInt64, (Ptr{Cvoid},), call)) - 1)]
        place = unsafe_string(ccall(c(:ectophys_explanation_place), Cstring, (Ptr{Cvoid},), call))
        (options = result(call), steps = steps, place = place)
    end
end

"how a run ended (and the solver's steps): name => text"
run_info(out::DataFrame) = metadata(out, "info")

"""
    body_geometry(parameters = model_parameters(), standard_mass_g = nothing)

The body geometry (areas, lengths, volume, internal conductances), one row per standard mass
(the parameters' own when none is given).
"""
function body_geometry(parameters::Values = model_parameters(), standard_mass_g = nothing)
    with_call() do call
        give_values(call, parameters)
        masses = standard_mass_g === nothing ? Float64[] : Float64[m for m in standard_mass_g] # none: the parameters'
        check(call, ccall(c(:ectophys_body_geometry), Cint, (Ptr{Cvoid}, Ptr{Float64}, UInt64),
                          call, masses, length(masses)))
        result(call)
    end
end

"""
    core_from_skin(environment, parameters = model_parameters(), settings = model_settings())

The core temperature from the measured `temperature_skin_C` of every row of the environment
table (Eq. 7 at steady state, as Tracy's Table 3).
"""
function core_from_skin(environment::Environment, parameters::Values = model_parameters(),
                        settings::Values = model_settings())
    with_call() do call
        give_environment(call, environment)
        give_values(call, parameters, settings, environment.conditions)
        check(call, ccall(c(:ectophys_core_from_skin), Cint, (Ptr{Cvoid},), call))
        result(call)
    end
end

"""
    body_state(name; exposed, contact, silhouette, solar_absorptivity, skin_resistance_s_m,
               skin_wet_fraction, when)

One body state of the parameter body_states, as its text (as R's body_state): exposed, contact
and silhouette are factors on the usual body; solar_absorptivity, skin_resistance_s_m and
skin_wet_fraction replace the parameters; `when` ("hot", "cold", "dry") the needs it answers.
"""
function body_state(name::AbstractString; exposed = nothing, contact = nothing, silhouette = nothing,
                    solar_absorptivity = nothing, skin_resistance_s_m = nothing, skin_wet_fraction = nothing,
                    when = nothing)
    # the text of the parameter body_states, read (and checked) by the model
    fields = filter(p -> p.second !== nothing,
                    ["exposed" => exposed, "contact" => contact, "silhouette" => silhouette,
                     "solar_absorptivity" => solar_absorptivity, "skin_resistance_s_m" => skin_resistance_s_m,
                     "skin_wet_fraction" => skin_wet_fraction])
    text = join([name; ["$field=$(text_of(value))" for (field, value) in fields]], " ")
    if when !== nothing
        text *= " when=" * join(unique(when isa AbstractString ? [when] : collect(when)), "+")
    end
    return text
end

"""
    run_deb(temperature_C, parameters, settings; environment = model_environment(), foraging = true,
            step_s = 3600, time_s = nothing, day_of_year = nothing)

The energy budget alone (the DEB model) from a series of body temperatures (C), in mode "given",
with the DEB model of the settings (the standard one when they have deb = "none"), as R's
run_deb: temperature_C[i] and foraging[i] hold from time_s[i] to time_s[i + 1]; the environment
holds only conditions (model_environment(; deb_f = ...)); day_of_year, one per temperature
(recycled), for a breeding season on a day, a solstice or an equinox.
"""
function run_deb(temperature_C, parameters::Values, settings::Values; environment::Environment = model_environment(),
                 foraging = true, step_s = 3600, time_s = nothing, day_of_year = nothing)
    only_conditions(environment) ||
        error("run_deb: the environment holds only conditions: model_environment(; deb_f = ...)")
    n = length(temperature_C)
    times = time_s === nothing ? step_s .* (0:(n - 1)) : time_s
    given = foraging isa AbstractVector ? foraging : [foraging]
    forages = [(f = given[(i - 1) % length(given) + 1]; ismissing(f) ? NaN : Float64(f)) for i in 1:n] # recycled, as in R
    table = hcat(DataFrame(time_s = Float64.(times), temperature_core_C = Float64.(temperature_C), foraging = forages),
                 environment.data)
    day_of_year === nothing ||
        (table.day_of_year = [Float64(day_of_year[(i - 1) % length(day_of_year) + 1]) for i in 1:n]) # recycled, as in R
    # in mode given, with the standard DEB model when the settings have none (the model's run_deb)
    with_call() do call
        give_run(call, Environment(table, environment.conditions), parameters, settings)
        check(call, ccall(c(:ectophys_run_deb), Cint, (Ptr{Cvoid},), call))
        run_output(call, parameters, settings)
    end
end

end # module
