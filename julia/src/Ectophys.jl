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
#   model_values()       # every value: kind, type, group, default, description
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
        run(`$compiler -std=c++17 -Wall -Wextra -O3 -DNDEBUG -fPIC -shared -fvisibility=hidden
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

give_parameter(call, key, value) =
    check(call, ccall(c(:ectophys_parameter), Cint, (Ptr{Cvoid}, Cstring, Cstring), call, key, value))

function give_column(call, name, column)
    values = Float64[ismissing(x) ? NaN : Float64(x) for x in column]
    check(call, ccall(c(:ectophys_environment_column), Cint, (Ptr{Cvoid}, Cstring, Ptr{Float64}, UInt64),
                      call, name, values, length(values)))
end

function give_microclimate(call, name, value)
    values = value isa Number ? [Float64(value)] : Float64.(vec(value))
    rows, columns = value isa AbstractMatrix ? size(value) : (length(values), 1)
    check(call, ccall(c(:ectophys_microclimate), Cint, (Ptr{Cvoid}, Cstring, Ptr{Float64}, UInt64, UInt64),
                      call, name, values, rows, columns))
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
    model_values(kind = nothing)

Every value of the model: name, kind (`"parameters"`, `"settings"` or `"environment"`), type,
group, default (as text) and description; of one kind only if `kind` is given.
"""
function model_values(kind = nothing)
    if value_table[] === nothing
        value_table[] = with_call() do call
            check(call, ccall(c(:ectophys_parameter_table), Cint, (Ptr{Cvoid},), call))
            result(call)
        end
    end
    table = value_table[]
    return kind === nothing ? copy(table) : table[table.kind .== kind, :]
end

# a value written as text (a default, or a file's) as a Julia value of its type (model_values())
function parse_value(text::AbstractString, type::AbstractString)
    parts = filter(!isempty, strip.(split(text, ',')))
    type == "flag" && return text == "true"
    type == "number" && return parse(Float64, text)
    type == "numbers" && return parse.(Float64, parts)
    type == "texts" && return String.(parts)
    return String(text)
end

"""
    model_defaults(kind = nothing)

The built-in defaults, by name, each as a Julia value (of one kind if `kind` is given).
"""
model_defaults(kind = nothing) =
    Dict(String(row.name) => parse_value(row.default, row.type) for row in eachrow(model_values(kind)))

"the names of the presets (presets/*.txt), for model_parameters(name)"
model_presets() = [splitext(f)[1] for f in readdir(joinpath(root, "presets")) if endswith(f, ".txt")]

# A value as the model reads it: text, numbers with every digit, lists joined by commas.
text_of(x::AbstractString) = String(x)
text_of(x::Symbol) = String(x)
text_of(x::Bool) = x ? "true" : "false"
text_of(x::Real) = isnan(x) ? error("a value is not a number (NaN)") : string(Float64(x))
text_of(x::AbstractVector) = join(text_of.(x), ", ")

# the values of one kind, by name, checked against model_values()
struct Values
    kind::String
    values::Vector{Pair{String,String}}
end
# the values to start from, of the kind of their constructor (a copy)
function start_values(start::Values, kind)
    start.kind == kind || error("$(constructors[kind]): start from $(constructors[kind])(), not $(constructors[start.kind])()")
    return Values(kind, copy(start.values))
end

const constructors = Dict("parameters" => "model_parameters", "settings" => "model_settings",
                          "environment" => "model_environment")

function add_values!(values::Values, changes)
    table = model_values()
    for (key, value) in changes
        name = String(key)
        row = findfirst(==(name), table.name)
        row === nothing && error("$(constructors[values.kind]): unknown value $name (see model_values())")
        kind = table.kind[row]
        kind == values.kind || error("$(constructors[values.kind]): $name is of kind $kind; give it to $(constructors[kind])()")
        filter!(p -> p.first != name, values.values)
        push!(values.values, name => text_of(value))
    end
    return values
end

Base.show(io::IO, v::Values) = print(io, "ectophys $(v.kind): ",
                                     isempty(v.values) ? "the defaults" : join(["$k = $x" for (k, x) in v.values], ", "))

"""
    model_parameters(start = nothing; changes...)

The parameters of the animal: from the defaults (Tracy's leopard frog), a preset
(`"newt"`, see `model_presets()`), a file of `key = value` lines or another `model_parameters()`,
then the changes: `model_parameters("newt"; standard_mass_g = 8)`.
"""
function model_parameters(start = nothing; changes...)
    values = start isa Values ? start_values(start, "parameters") : Values("parameters", Pair{String,String}[])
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
    values = start isa Values ? start_values(start, "settings") : Values("settings", Pair{String,String}[])
    start isa AbstractString && add_values!(values, read_value_file(start))
    return add_values!(values, changes)
end

# the lines of a file of "key = value" lines and [section] headers, read by the library (the
# command line's reader): a DataFrame of section, key and value
function value_lines(path)
    with_call() do call
        check(call, ccall(c(:ectophys_value_file), Cint, (Ptr{Cvoid}, Cstring), call, path))
        result(call)
    end
end
function read_value_file(path)
    lines = value_lines(path)
    any(!=(""), lines.section) && error("$path: sections ([...]) belong in a life cycle file (model_life_cycle)")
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
only_conditions(e::Environment) = e.data isa DataFrame && all(name -> is_hourly(name, [0.0]), names(e.data))
# a microclimate folder written by write_model_input() (in R or Julia): its path, and the
# conditions of its environment.txt
function model_environment(folder::AbstractString; conditions...)
    isfile(joinpath(folder, "climate.csv")) || error("model_environment: $folder is not a microclimate folder (no climate.csv)")
    values = Values("environment", Pair{String,String}[])
    file = joinpath(folder, "environment.txt")
    isfile(file) && add_values!(values, read_value_file(file))
    Environment(with_hourly(abspath(folder), conditions, values)...)
end
model_environment(e::Environment; conditions...) =
    Environment(with_hourly(e.data, conditions, Values("environment", copy(e.conditions.values)))...)

# The conditions given hourly (the food deb_X and deb_X_<kind>, the water to drink
# drinking_water_available; a vector, one value per hour or row) go, under their names, with the
# hours of the environment: into the microclimate or the columns of the table; the model chooses
# the food of each place (food_density) and checks the lengths. A folder has them in its
# climate.csv. Returns the data and the other conditions, added to `values`.
is_hourly(name, value) = value isa AbstractVector && (startswith(name, "deb_X") || name == "drinking_water_available")
function with_hourly(data, conditions, values = Values("environment", Pair{String,String}[]))
    hourly = [String(key) => value for (key, value) in conditions if is_hourly(String(key), value)]
    if !isempty(hourly)
        data isa AbstractString &&
            error("model_environment: hourly conditions ($(join(first.(hourly), ", "))) of a microclimate folder go into its climate.csv")
        data = data isa DataFrame ? copy(data) : Dict{String,Any}(String(name) => value for (name, value) in data)
        for (name, value) in hourly
            if data isa DataFrame
                data[!, name] = Float64.(value)
            else
                data[name] = Float64.(value)
            end
        end
    end
    # the values of a microclimate given as conditions (as R moves them from a micro output): into
    # the microclimate's Dict, the diffuse fraction under its name there
    microclimate_names = Dict("solar_diffuse_fraction" => "diffuse_fraction", "temperature_water_profile_C" =>
                              "temperature_water_profile_C", "water_depth_cm" => "water_depth_cm",
                              "water_ice_m" => "water_ice_m")
    given = [String(key) => value for (key, value) in conditions if haskey(microclimate_names, String(key))]
    if !isempty(given)
        data isa AbstractDict || error("model_environment: $(join(first.(given), ", ")) are values of a microclimate " *
                                       "(its Dict, or the files of its folder), not of a table or a folder's conditions")
        data = Dict{String,Any}(String(name) => value for (name, value) in data)
        for (name, value) in given
            data[microclimate_names[name]] = value
        end
    end
    others = [key => value for (key, value) in conditions
              if !is_hourly(String(key), value) && !haskey(microclimate_names, String(key))]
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
                give_column(call, "date_s", datetime2unix.(column))
            elseif nonmissingtype(eltype(column)) <: Real
                give_column(call, name, column)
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
    isempty(days) && isempty(hours_of_day) && isempty(hours) &&
        error("model_period: give its days of the year, its hours of the day or its hours")
    Period([String(k) => text_of(v) for (k, v) in pairs(changes)], String.(stages), text_of(days),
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
    start_values(animal, "parameters")
    changed(changes) = changes === nothing ? animal : add_values!(start_values(animal, "parameters"), changes)
    LifeCycle([changed(changes) for changes in (embryo, larva, juvenile, adult)],
              [(String(name), changed(period.changes), period) for (name, period) in periods])
end
function model_life_cycle(file::AbstractString)
    lines = value_lines(file)
    # the changes of a section, or (selection) the keys of a period that say when it holds
    rows(section, selection = "false") = [String(k) => String(v) for (s, k, v, w) in
                                          zip(lines.section, lines.key, lines.value, lines.selection)
                                          if s == section && w == selection]
    animal = add_values!(Values("parameters", Pair{String,String}[]), rows(""))
    stages = Dict{Symbol,Any}()
    periods = Pair{String,Period}[]
    for section in unique(filter(!=(""), lines.section))
        words = split(section)
        changes = rows(section)
        if words[1] == "stage"
            stages[Symbol(words[2])] = changes
            continue
        end
        selection = Dict(rows(section, "true"))
        hours = !haskey(selection, "hours") ? Float64[] :
                [parse(Float64, strip(split(line, ',')[1])) for line in readlines(joinpath(dirname(file), selection["hours"]))[2:end]]
        period = Period(changes, haskey(selection, "stages") ? String.(strip.(split(selection["stages"], ','))) : String[],
                        get(selection, "days", ""), get(selection, "hours_of_day", ""), hours)
        push!(periods, String(words[2]) => period)
    end
    model_life_cycle(animal; stages..., periods = periods)
end

# the life cycle given to a call, each stage and period with the settings and conditions
function give_life_cycle(call, cycle::LifeCycle, shared...)
    check(call, ccall(c(:ectophys_life_cycle), Cint, (Ptr{Cvoid},), call))
    for (stage, animal) in zip(stage_names, cycle.stages), object in (animal, shared...), (key, value) in object.values
        check(call, ccall(c(:ectophys_stage_parameter), Cint, (Ptr{Cvoid}, Cstring, Cstring, Cstring), call, stage, key,
                          value))
    end
    for (name, animal, period) in cycle.periods
        check(call, ccall(c(:ectophys_period), Cint,
                          (Ptr{Cvoid}, Cstring, Cstring, Cstring, Ptr{Float64}, UInt64), call, name, period.days,
                          period.hours_of_day, period.hours, length(period.hours)))
        for object in (animal, shared...), (key, value) in object.values
            check(call, ccall(c(:ectophys_period_parameter), Cint, (Ptr{Cvoid}, Cstring, Cstring), call, key, value))
        end
        for stage in period.stages
            check(call, ccall(c(:ectophys_period_stage), Cint, (Ptr{Cvoid}, Cstring), call, stage))
        end
    end
end

# a run's inputs given to a call: the animal (or life cycle), the settings, the environment
function give_run(call, environment::Environment, parameters, settings::Values)
    if parameters isa LifeCycle
        give_life_cycle(call, parameters, settings, environment.conditions)
    else
        parameters.kind == "parameters" || error("run_model: the parameters must come from model_parameters()")
        give_values(call, parameters, settings, environment.conditions)
    end
    settings.kind == "settings" || error("run_model: the settings must come from model_settings()")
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
    get(info, "stopped_early", "false") == "true" || return
    hint = info["stop_reason"] == "lethal dehydration" ?
           "; use on_lethal_dehydration = \"rehydrate\" in the settings to continue" : ""
    hours = round(parse(Float64, info["stop_time_s"]) / 3600; digits = 1)
    @info "the run stopped at $(info["stop_reason"]) after $hours h$hint"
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
    as_vector(x) = x isa NamedTuple ? collect(values(x)) : x isa AbstractVector ? x : [x]
    lists = (as_vector(environment), as_vector(parameters), as_vector(settings))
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
    climate = Dict(String(name) => value for (name, value) in environment.data if value !== nothing)
    # numbers as Julia writes a Float64: the shortest text that is read back exactly
    function write_csv(file, names, columns)
        open(joinpath(dir, file), "w") do io
            println(io, join(names, ","))
            for i in eachindex(columns[1])
                println(io, join((string(Float64(column[i])) for column in columns), ","))
            end
        end
    end
    site = filter(name -> haskey(climate, name), ["elevation_m", "ground_reflectivity", "diffuse_fraction"])
    write_csv("site.csv", site, [[climate[name]] for name in site])
    depths = haskey(climate, "depths_cm") ? vec(climate["depths_cm"]) : Float64[]
    # the depths, and the soil's Campbell hydraulics at each
    by_depth = filter(name -> haskey(climate, name), ["depths_cm", "soil_air_entry_J_kg", "soil_campbell_b",
                      "soil_saturated_conductivity_kg_s_per_m3", "soil_bulk_density_Mg_m3", "soil_mineral_density_Mg_m3"])
    write_csv("depths_cm.csv", by_depth, [vec(climate[name]) for name in by_depth])
    tables = sort([name for (name, value) in climate if value isa AbstractMatrix])
    for name in tables
        table = climate[name]
        nodes = size(table, 2) == length(depths) ? ["$(depth)cm" for depth in depths] : ["node_$j" for j in 1:size(table, 2)]
        write_csv(name * ".csv", nodes, [table[:, j] for j in 1:size(table, 2)])
    end
    hourly = sort([name for name in keys(climate) if !(name in tables) && !(name in site) && !(name in by_depth)])
    write_csv("climate.csv", hourly, [vec(climate[name]) for name in hourly])
    open(joinpath(dir, "environment.txt"), "w") do io
        for (key, value) in environment.conditions.values
            println(io, key, " = ", value)
        end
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
    environment.data isa DataFrame && error("environment_at: the environment must have a microclimate")
    with_call() do call
        give_values(call, parameters, settings, environment.conditions)
        give_environment(call, environment)
        check(call, ccall(c(:ectophys_place_environment), Cint, (Ptr{Cvoid},), call))
        result(call)
    end
end

"""
    explain_behaviour(environment, parameters, settings; day_of_year, hour, temperature_core_C,
                      hydration, microhabitat, shade_percent, water_depth_fraction, time_since_contact_s)

One decision of behaviour at the hour of the microclimate of a day of the year and an hour of
the day, for an animal with a core temperature (and, when given, a hydration and a place; the
defaults are the model's): (options = every option predicted, a DataFrame with chosen, steps =
the steps of the rules in words, place = the place chosen, in words).
"""
function explain_behaviour(environment::Environment, parameters::Values, settings::Values; day_of_year, hour,
                           temperature_core_C, hydration = NaN, microhabitat = nothing, shade_percent = NaN,
                           water_depth_fraction = NaN, time_since_contact_s = NaN)
    environment.data isa DataFrame && error("explain_behaviour: the environment must have a microclimate")
    with_call() do call
        give_values(call, parameters, settings, environment.conditions)
        give_environment(call, environment)
        check(call, ccall(c(:ectophys_explain_behaviour), Cint,
                          (Ptr{Cvoid}, Cdouble, Cdouble, Cdouble, Cdouble, Cstring, Cdouble, Cdouble, Cdouble), call,
                          day_of_year, hour, temperature_core_C, hydration,
                          microhabitat === nothing ? C_NULL : microhabitat, shade_percent, water_depth_fraction,
                          time_since_contact_s))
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
        masses = standard_mass_g === nothing ? Float64[] : Float64.(collect(standard_mass_g)) # none: the parameters'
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
    environment.data isa DataFrame || error("core_from_skin: the environment must be a table")
    with_call() do call
        give_environment(call, environment)
        give_values(call, parameters, settings, environment.conditions)
        check(call, ccall(c(:ectophys_core_from_skin), Cint, (Ptr{Cvoid},), call))
        result(call)
    end
end

# the value of a name in values, else its default, as text
function value_text(values::Values, name)
    given = findlast(p -> p.first == name, values.values)
    given === nothing || return values.values[given].second
    table = model_values()
    return table.default[findfirst(==(name), table.name)]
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
    occursin(r"^[A-Za-z][A-Za-z0-9_]*$", name) || error("body_state: the name must be a single word of letters, digits and _")
    fields = filter(p -> p.second !== nothing,
                    ["exposed" => exposed, "contact" => contact, "silhouette" => silhouette,
                     "solar_absorptivity" => solar_absorptivity, "skin_resistance_s_m" => skin_resistance_s_m,
                     "skin_wet_fraction" => skin_wet_fraction])
    for (field, value) in fields
        value isa Real && isfinite(value) || error("body_state: $field must be a single number")
    end
    text = join([name; ["$field=$(text_of(value))" for (field, value) in fields]], " ")
    if when !== nothing
        needs = when isa AbstractString ? [when] : collect(when)
        !isempty(needs) && all(in(("hot", "cold", "dry")), needs) ||
            error("body_state: when must be any of \"hot\", \"cold\" and \"dry\"")
        text *= " when=" * join(unique(needs), "+")
    end
    return text
end

"""
    run_deb(temperature_C, parameters, settings; environment = model_environment(), foraging = true,
            step_s = 3600, time_s = nothing)

The energy budget alone (the DEB model) from a series of body temperatures (C), in mode "given",
with the DEB model of the settings (the standard one when they have deb = "none"), as R's
run_deb: temperature_C[i] and foraging[i] hold from time_s[i] to time_s[i + 1]; the environment
holds only conditions (model_environment(; deb_f = ...)).
"""
function run_deb(temperature_C, parameters::Values, settings::Values; environment::Environment = model_environment(),
                 foraging = true, step_s = 3600, time_s = nothing)
    only_conditions(environment) ||
        error("run_deb: the environment holds only conditions: model_environment(; deb_f = ...)")
    n = length(temperature_C)
    times = time_s === nothing ? step_s .* (0:(n - 1)) : time_s
    given = foraging isa AbstractVector ? foraging : [foraging]
    forages = [Float64(given[(i - 1) % length(given) + 1]) for i in 1:n] # recycled, as in R
    all(in((0.0, 1.0)), forages) || error("run_deb: foraging must be true or false (1 or 0)")
    table = hcat(DataFrame(time_s = Float64.(times), temperature_core_C = Float64.(temperature_C), foraging = forages),
                 environment.data)
    model = value_text(settings, "deb")
    deb_settings = model_settings(settings; mode = "given", deb = model == "none" ? "std" : model)
    with_call() do call
        give_run(call, Environment(table, environment.conditions), parameters, deb_settings)
        check(call, ccall(c(:ectophys_run), Cint, (Ptr{Cvoid},), call))
        run_output(call, parameters, deb_settings)
    end
end

end # module
