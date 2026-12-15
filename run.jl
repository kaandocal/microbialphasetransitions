# run.jl - run a simulation of the plasmid model in a population of fixed size
# Note: this can be *slow*.

using JLD2 
using ArgParse

include("plasmids.jl")

s = ArgParseSettings()

@add_arg_table! s begin
    "--tmax"
        help = "Simulation time"
        arg_type = Float64
	    required = true
    "--save-every"
        arg_type = Float64 
        required = true
    "--id"
        arg_type = Int
        default = 1
    "--N"
        arg_type = Int 
        required = true
    "a"
        arg_type = Float64
        required = true
    "b"
        arg_type = Float64
        required = true
    "part"
        required = true
    "cnc"
        arg_type = String
        default = "strict"
end

args = ArgParse.parse_args(s)

function parse_part(str)
    if str == "binom"
        return (Binomial,)
    elseif startswith(str, "betabinom-")
        return (BetaBinomial, parse(Float64, str[11:end]))
    elseif startswith(str, "bernoulli-")
        return (Bernoulli, parse(Float64, str[11:end]))
    end 

    @error "Unknown partitioning model: $str"
end 

function parse_cnc(str)
    if str == "strict"
        return (Dirac,)
    elseif str == "negbinom"
        return (NegativeBinomial, )
    elseif str == "poisson"
        return (Poisson,)
    elseif startswith(str, "bernoulli-")
        return (Bernoulli, parse(Float64, str[11:end]))
    end 

    @error "Unknown copy number noise model: $str"
end 

tmax = args["tmax"]
α = args["a"]
β = args["b"]
id = args["id"]
N = args["N"]

part_str = args["part"]
cnc_str = args["cnc"]

part_model = parse_part(part_str)
cnc_model = parse_cnc(cnc_str)

@info "part = $part_model, cnc = $cnc_model, N = $N, α = $α, β = $β"
    
pop = Population([ Cell(100) for i in 1:N ])
model = (; α, β, part_model, cnc_model)

fn = "data/$id/part=$(part_str)_cnc=$(cnc_str)_N=$(N)_α=$(α)_β=$(β).jld2"

@info "Running simulations..."
tt = unique([ 0:args["save-every"]:tmax; tmax ])

for t in tt
    @info "Running to time $t"
    simulate!(pop, t, model; save_ancestors=true, trim_every=10.);

    @info "Saving..."
    @save fn pop model
end 

@info "Done!"
