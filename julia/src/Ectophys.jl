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

using DataFrames, Libdl, SHA

export model_values, model_presets, model_parameters, model_settings, model_environment, run_model, run_info,
       body_geometry, core_from_skin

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
            table[!, name] = [unsafe_string(ccall(c(:ectophys_result_text), Cstring, (Ptr{Cvoid}, UInt64, UInt64),
                                                  call, j, i)) for i in 0:(rows - 1)]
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

"the names of the presets (presets/*.txt), for model_parameters(name)"
model_presets() = [splitext(f)[1] for f in readdir(joinpath(root, "presets")) if endswith(f, ".txt")]

# A value as the model reads it: text, numbers with every digit, lists joined by commas.
text_of(x::AbstractString) = String(x)
text_of(x::Symbol) = String(x)
text_of(x::Bool) = x ? "true" : "false"
text_of(x::Real) = isnan(x) ? "NA" : string(Float64(x))
text_of(x::AbstractVector) = join(text_of.(x), ", ")

# the values of one kind, by name, checked against model_values()
struct Values
    kind::String
    values::Vector{Pair{String,String}}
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
    values = start isa Values ? Values("parameters", copy(start.values)) : Values("parameters", Pair{String,String}[])
    if start isa AbstractString
        path = isfile(start) ? start : joinpath(root, "presets", start * ".txt")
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
    values = start isa Values ? Values("settings", copy(start.values)) : Values("settings", Pair{String,String}[])
    start isa AbstractString && add_values!(values, read_value_file(start))
    return add_values!(values, changes)
end

# a file of "key = value" lines ("#" starts a comment)
function read_value_file(path)
    pairs = Pair{String,String}[]
    for line in eachline(path)
        line = strip(split(line, '#')[1])
        isempty(line) && continue
        occursin('=', line) || error("$path: every line must be key = value")
        key, value = strip.(split(line, '='; limit = 2))
        push!(pairs, String(key) => String(value))
    end
    return pairs
end

"""
    model_environment(data; conditions...)

The site: a table (a DataFrame with the columns of an environment, one row per hour: time_s,
temperature_air_C, humidity_air_percent, ...), or the values of a microclimate (a Dict of name =>
number, hourly vector or hours x nodes matrix, the names of struct Microclimate in
src/environment/microhabitats.h: solar_global_W_m2, open_temperature_air_C,
open_soil_temperature_C, ...; with behaviour, the animal chooses its place every hour), and the
conditions it does not give (soil, food, ...).
"""
function model_environment end

# the site of a run: its data (a table or a microclimate) and its conditions
struct Environment
    data::Union{DataFrame,AbstractDict}
    conditions::Values
end
model_environment(data::Union{DataFrame,AbstractDict}; conditions...) =
    Environment(data, add_values!(Values("environment", Pair{String,String}[]), conditions))
model_environment(e::Environment; conditions...) =
    Environment(e.data, add_values!(Values("environment", copy(e.conditions.values)), conditions))

Base.show(io::IO, e::Environment) =
    print(io, "ectophys environment: ", e.data isa DataFrame ? "a table of $(nrow(e.data)) rows" : "a microclimate",
          isempty(e.conditions.values) ? "" : ", " * join(["$k = $x" for (k, x) in e.conditions.values], ", "))

function give_values(call, objects...)
    for object in objects, (key, value) in object.values
        give_parameter(call, key, value)
    end
end

function give_environment(call, environment::Environment)
    if environment.data isa DataFrame
        for name in names(environment.data)
            column = environment.data[!, name]
            nonmissingtype(eltype(column)) <: Real && give_column(call, name, column)
        end
    else
        for (name, value) in environment.data
            value === nothing || give_microclimate(call, String(name), value)
        end
    end
end

# ---- the calculations ----

"""
    run_model(environment, parameters = model_parameters(), settings = model_settings())

A run: a DataFrame with one row per output time (the temperatures of the body, its mass,
hydration and water potential, every flux of heat and water); `run_info(out)` says how the run
ended.
"""
function run_model(environment::Environment, parameters::Values = model_parameters(),
                   settings::Values = model_settings())
    parameters.kind == "parameters" || error("run_model: the parameters must come from model_parameters()")
    settings.kind == "settings" || error("run_model: the settings must come from model_settings()")
    with_call() do call
        give_values(call, parameters, settings, environment.conditions)
        give_environment(call, environment)
        check(call, ccall(c(:ectophys_run), Cint, (Ptr{Cvoid},), call))
        result(call)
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
        masses = standard_mass_g === nothing ? [NaN] : Float64.(collect(standard_mass_g))
        if standard_mass_g === nothing  # the mass of the parameters
            mass = findlast(p -> p.first == "standard_mass_g", parameters.values)
            table = model_values()
            masses = [parse(Float64, mass === nothing ? table.default[table.name .== "standard_mass_g"][1] :
                                                 parameters.values[mass].second)]
        end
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

end # module
