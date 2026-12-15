using Random
using Distributions
using UnPack 
using StatsBase

include("sim.jl")

mutable struct Cell
    k::Int 
    t::Float64 
    t_b::Float64
    t_d::Float64
    k2::Int
end 

Cell(k::Int, t::Float64=0.) = Cell(k, t, t, Inf, -1)

get_type(cell::Cell) = !iszero(cell.k)
get_n_offspring(cell::Cell, model) = 2

function sample_plasmids(::Type{Binomial}, k)
    rand(Binomial(k, 0.5))
end 

function sample_plasmids(::Type{Bernoulli}, w, k)
    k == 0 && return 0
    
    p = rand() 
    ret = if p < w 
        k / 2 - 1
    elseif p < 2w
        k / 2 + 1
    else 
        k / 2
    end

    Int(ret)
end 

function sample_plasmids(::Type{BetaBinomial}, α, k)
    rand(BetaBinomial(k, α, α))
end 

duplicate_plasmids(::Type{Dirac}, k) = 2k 

function duplicate_plasmids(::Type{NegativeBinomial}, k)
    k == 0 && return 0 
    rand(NegativeBinomial(k, 1/3))
end 

function duplicate_plasmids(::Type{Poisson}, k)
    rand(Poisson(2*k))
end 

function sample_offspring(anc::Cell, t, model)
    tot = duplicate_plasmids(model.cnc_model..., anc.k)

    if anc.k2 == -1 
        k1 = sample_plasmids(model.part_model..., tot)
        anc.k2 = tot - k1
        Cell(k1, t)
    elseif anc.k2 >= 0
        Cell(anc.k2, t)
    end 
end 

function get_τ(cell::Cell, model)
    1 + model.β * cell.k + model.α * (cell.k == 0)
end

function simulate_agent!(cell::Cell, tmax, model)
    @assert cell.t <= tmax 

    if !isfinite(cell.t_d)
        cell.t_d = cell.t + get_τ(cell, model)
    end 
    
    cell.t = min(cell.t_d, tmax)
end 

# Utility functions 
""" Simulate a realisation of the population and record its state at regular intervals """
function simulate(N, k0, tmax, model; kwargs...)
    u = [ Cell(k0) for i in 1:N ] 
    pop = Population(u)
        
    simulate!(pop, tmax, model; kwargs...)
    
    pop
end 

### Exact solution for binomial model

function Λp_plasmid_gt(β)
    @assert β > 0
    find_zero(Λ -> exp(-Λ) - exp(-Λ * (2 + β)) - 1/4, (0, log(2) / (1 + β)))
end 

Λp_plasmid_approx(β) = log(2) - sqrt(log(2) * β)
Λ_plasmid_gt(α, β) = max(Λp_plasmid_gt(β), log(2) / (1 + α))

kp_mean_gt(β) = 1 / (2 - exp(Λ_plasmid_gt(β) * (1 + β)))
k_mean_gt(α, β) = plasmids_viable(α, β) ? kp_mean_gt(β) : 0.
kp_mean_approx(β) = 1 / (2 * sqrt(log(2) * β))

function β_crit_gt(α)
    iszero(α) && return 0.

    Λ = log(2) / (1 + α)
    logret = find_zero(logβ -> exp(-Λ) - exp(-Λ * (2 + 10^logβ)) - 1/4, (-10, 2))
    10 ^ logret
end

plasmids_viable(α, β) = β < β_crit_gt(α)