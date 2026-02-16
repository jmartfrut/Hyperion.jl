module PhysicalModels

using UnPack
using Gridap

export Electrolite
export Particles
export Electrode
export Separator

abstract type CellComponent end

struct Electrolite
    κ::Function # conductivity
    t₀::Float64 # transference number
    D::Function # diffusivity
    ϵ::Float64 # permeability
    R::Float64 #  
    F::Float64 #  
    function Electrolite(; κ::Function, t₀::Float64, D::Function, ϵ::Float64, R=8.314462618, F=96485.33212)
        new(κ, t₀, D, ϵ, R, F)
    end
end

struct Particles
    σₛ::Float64
    κₛ::Float64
    cₛmax::Float64
    Dₛ::Function
    Rₛ::Float64
    function Particles(; σₛ::Float64, κₛ::Float64, cₛmax::Float64, Dₛ::Function, Rₛ::Float64)
        new(σₛ, κₛ, cₛmax, Dₛ, Rₛ)
    end
end

struct Electrode{D} <: CellComponent
    electrolite::Electrolite
    particles::Particles
    B::TensorValue{D,D,Float64}
    b::Float64
    Ueq::Function
    function Electrode(; electrolite::Electrolite, particles::Particles, B::TensorValue{D,D,Float64}, b::Float64, Ueq::Function) where {D}
        new{D}(electrolite, particles, B, b, Ueq)
    end

    function (obj::Electrode)()
        @unpack electrolite, particles, B, b, Ueq = obj
        @unpack κ, t₀, D, ϵ, R, F = electrolite
        @unpack σₛ, κₛ, cₛmax, Dₛ, Rₛ = particles

        jₛ(∇Φₛ) = -σₛ * ∇Φₛ
        jₑ(∇c, ∇φₑ, c, T) = -B * (κ ∘ (c)) * (∇φₑ - 2 * R * T / F * (1 - t₀) / c * ∇c)
        N(∇c, ∇φₑ, c, T) = -B * (D ∘ (c)) * ∇c + (t₀ / F) * (jₑ(∇c, ∇φₑ, c, T))
        return (jₛ, jₑ, N)
    end

end

struct Separator{D} <: CellComponent
    electrolite::Electrolite
    B::TensorValue{D,D,Float64}
    function Separator(; electrolite::Electrolite, B::TensorValue{D,D,Float64}) where {D}
        new{D}(electrolite, B)
    end

    function (obj::Separator)()
        @unpack κ, t₀, D, ϵ, R, F = obj.electrolite
        jₑ(∇c, ∇φₑ, c, T) = -obj.B * (κ ∘ (c)) * (∇φₑ - 2 * R * T / F * (1 - t₀) / c * ∇c)
        N(∇c, ∇φₑ, c, T) = -obj.B * (D ∘ (c)) * ∇c + (t₀ / F) * (jₑ(∇c, ∇φₑ, c, T))
        return (jₑ, N)
    end

end


# include("KinematicModels.jl")
 

# ============================================
# Physical models interface
# ============================================

"""
Initialize the state variables for the given constitutive model and discretization.
"""
function initialize_state(::CellComponent, points::Measure)
  return nothing
end


"""
Update the state variables. The state variables must be initialized using the function 'initialize_state'.
"""
function update_state!(::CellComponent, vars...)
end
 

 

 

end
