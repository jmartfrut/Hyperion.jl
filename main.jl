using UnPack, HyperFEM, Gridap, GridapGmsh, DrWatson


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

# Microdomain
function μscale(particles, div)
    Rₐ = particles.Rₛ
    model = CartesianDiscreteModel((0, Rₐ), (div))
    labels = get_face_labeling(model)
    add_tag_from_tags!(labels, "left", [1])
    add_tag_from_tags!(labels, "right", [2])
    refFE = ReferenceFE(lagrangian, Float64, 1)
    Ω = Triangulation(model)
    Γ1 = Boundary(Ω, tags="left")
    Γ2 = Boundary(Ω, tags="right")
    dΩ = Measure(Ω, 4)
    dΓ1 = Measure(Γ1, 4)
    dΓ2 = Measure(Γ2, 4)
    V = TestFESpace(model, refFE)
    U = TrialFESpace(V)
    return (Ω, dΩ, dΓ1, dΓ2, V, U)
end
function update_cₛ(cₛ, jBV, electrodo, micro, Δτ)
    F = electrodo.electrolite.F
    Rₛ = electrodo.particles.Rₛ
    Dₛ = electrodo.particles.Dₛ
    @unpack Ω, dΩ, dΓ1, dΓ2, V, U = micro
    chₛ = FEFunction(U, get_array(cₛ))
    x2(x) = x[1]^2
    a(c, v) = (1 / Δτ) * ∫(v * c * x2)dΩ + ∫(Dₛ ∘ (chₛ) * (∇(v) ⋅ ∇(c)) * x2)dΩ
    l(v) = (-Rₛ^2 / F * jBV) * ∫(v)dΓ2 + (1 / Δτ) * ∫(v * x2 * chₛ)dΩ
    lmod = StaticLinearModel(l, a, U, V)
    solve!(lmod)
    return true, VectorValue(lmod.caches[4])
end
function update_cₛR(cₛR, cₛ)
    return true, cₛ[end]
end
function update_jBV(jBV, cₛR, T, c, Φₛ, φₑ, electrodo)
    F = electrodo.electrolite.F
    R = electrodo.electrolite.R
    cₛmax = electrodo.particles.cₛmax
    kₛ = electrodo.particles.kₛ
    U = electrodo.Ueq
    ηₛ = Φₛ - φₑ - U(cₛR / cₛmax)
    i₀ = 2 * F * kₛ * sqrt(abs(c * cₛR)) * sqrt(max(cₛmax - cₛR, 0.0))
    jBV_ = i₀ * sinh(F * ηₛ / (2 * R * T))
    return true, jBV_
end



κ(c) = (1e-4) * c * (5.2 - 0.002 * c + (2.3e-7) * c^2)^2
D(c) = 5.3 * (1e-10) * exp(-7.1 * (1e-4) * c)
Dₛ(cₛ) = 8e-18
U(y) = y < 0.9 ? 3.43 : (3.4 - 2.85) / 0.1 * (1 - y) + 2.85

electrolito_anodo = Electrolite(κ=κ, t₀=0.26, D=D, ϵ=0.329)
electrolito_catodo = Electrolite(κ=κ, t₀=0.26, D=D, ϵ=0.296)
electrolito_separator = Electrolite(κ=κ, t₀=0.26, D=D, ϵ=0.508)

particles_a = Particles(σₛ=68.1, κₛ=9.53 * 1e-9 * (0.1)^(5 / 2), cₛmax=48.58, Dₛ=Dₛ, Rₛ=13.7e-6)
particles_c = Particles(σₛ=68.1, κₛ=9.53 * 1e-9 * (0.1)^(5 / 2), cₛmax=48.58, Dₛ=Dₛ, Rₛ=6.5e-6)
Anodo = Electrode(electrolite=electrolito_anodo, particles=particles_a, B=TensorValue{2,2,Float64}(0.1526, 0.0, 0.0, 0.1526), b=188.45, Ueq=U)
Catodo = Electrode(electrolite=electrolito_catodo, particles=particles_c, B=TensorValue{2,2,Float64}(0.304, 0.0, 0.0, 0.304), b=188.45, Ueq=U)
sep = Separator(electrolite=electrolito_separator, B=TensorValue{2,2,Float64}(0.1526, 0.0, 0.0, 0.1526))

jₛ_a, jₑ_a, N_a = Anodo()
jₛ_c, jₑ_c, N_c = Catodo()
jₑ_s, N_s = sep()



#*************************************************************
#                     MACRO
#*************************************************************
simdir = datadir("sims", "2DBattery")
setupfolder(simdir)

macromodel = GmshDiscreteModel("./data/models/2DBattery.msh")

labels = get_face_labeling(macromodel)
#------------------------------------------
#Define reference FE 
#------------------------------------------
orderc = 1   #orden de la interpolación en concentration
orderφₑ = 1   #orden de la interpolación en potential electrolite
orderΦₛ = 1   #orden de la interpolación en potential solid phase

reffec = ReferenceFE(lagrangian, Float64, orderc)  #elemento para interpolar desplazamientos
reffeφₑ = ReferenceFE(lagrangian, Float64, orderφₑ)  #elemento para interpolar presión
reffeΦₛ = ReferenceFE(lagrangian, Float64, orderΦₛ)  #elemento para interpolar presión

#------------------------------------------
#Setup integration 
#------------------------------------------
IntDegree = 4 * orderc
Ω = Interior(macromodel)
Ωₑ = Interior(macromodel, tags="Electrode")
Ωan = Interior(macromodel, tags="Anode")
Ωcat = Interior(macromodel, tags="Cathode")
Ωsep = Interior(macromodel, tags="Separator")

dΩ = Measure(Ω, 4 * orderc)
dΩan = Measure(Ωan, 4 * orderc)
dΩcat = Measure(Ωcat, 4 * orderc)
dΩsep = Measure(Ωsep, 4 * orderc)
Γ1 = BoundaryTriangulation(macromodel, tags="Γₗ")
dΓ1 = Measure(Γ1, 4 * orderc)
Γ2 = BoundaryTriangulation(macromodel, tags="Γᵣ")
dΓ2 = Measure(Γ2, 4 * orderc)

#------------------------------------------
#FESpaces
#------------------------------------------
Vc = TestFESpace(Ω, reffec, conformity=:H1)
Vφₑ = TestFESpace(Ω, reffeφₑ, conformity=:H1)
VΦₛ = TestFESpace(Ωₑ, reffeΦₛ, conformity=:H1)
VL2_an = TestFESpace(Ωan, reffec, conformity=:L2)
VL2_cat = TestFESpace(Ωcat, reffec, conformity=:L2)

Uc = TrialFESpace(Vc)
Uφₑ = TrialFESpace(Vφₑ)
UΦₛ = TrialFESpace(VΦₛ)

Vmixed = MultiFieldFESpace([Vc, Vφₑ, VΦₛ])
Umixed = MultiFieldFESpace([Uc, Uφₑ, UΦₛ])

#initialization cellstates
cₛ₀_an = 0.25
cₛ₀_cat = 0.25
micro_an = μscale(particles_a, 5)
micro_cat = μscale(particles_c, 5)
cₛ_an = CellState(VectorValue(fill(cₛ₀_an, num_free_dofs(micro_an[6]))...), dΩan)
cₛ_cat = CellState(VectorValue(fill(cₛ₀_cat, num_free_dofs(micro_cat[6]))...), dΩcat)
cₛR_an = CellState(cₛ₀_an, dΩan)
cₛR_cat = CellState(cₛ₀_cat, dΩcat)
jBV_an = CellState(0.0, dΩan)
jBV_cat = CellState(0.0, dΩcat)


#-----------------------------------------------------
# bilinear and linear forms emanating from c
#-----------------------------------------------------
εan = Anodo.electrolite.ϵ
εcat = Catodo.electrolite.ϵ
εsep = sep.electrolite.ϵ


x⁻ = interpolate_everywhere([0.3, 10.0, 0.0], Vmixed)
cₙ = x⁻[1]



#------------------------------------
# L2 projection of micro variables
#------------------------------------

function L2_Projection_(uh, dΩ, V)
  a(w, v) = ∫(w * v) * dΩ
  l(v)    = ∫(v * uh) * dΩ
  cmodel=StaticLinearModel(l,a,V,V, NothingBC())
  solve!(cmodel)
  get_state(cmodel),cmodel
end
@time jBV_an_h,cmodel = L2_Projection_(jBV_an, dΩan, VL2_an)
@time jBV_an_h = L2_Projection__(jBV_an, dΩan, VL2_an, cmodel)
@time L2_Projection!(jBV_an_h,jBV_an, dΩan, VL2_an,nothing)


 

function L2_Projection__(uh, dΩ, V,cmodel)
  xl    = assemble_vector(v->∫(v * uh) * dΩ, V)
  solve!(cmodel,xl;Assembly=false)
  get_state(cmodel)
end

function L2_Projection!(uh_out, uh, dΩ, V, cache::Nothing)
  x = get_free_dof_values(uh_out)
  a(w, v) = ∫(w * v) * dΩ
  l(v)    = ∫(v * uh) * dΩ
  feop      = AffineFEOperator(a, l, V, V)
  op = get_algebraic_operator(feop)
  solver = LinearFESolver()
  cache = solve!(x,solver.ls,op)
end

function L2_Projection!(uh_out, uh, dΩ, V, cache)
  x = get_free_dof_values(uh_out)
  a(w, v) = ∫(w * v) * dΩ
  l(v)    = ∫(v * uh) * dΩ
  feop      = AffineFEOperator(a, l, V, V)
  op = get_algebraic_operator(feop)
  solver = LinearFESolver()
  cache = solve!(x,solver.ls,op, cache)
end

jBV_an_h = L2_Projection(jBV_an, dΩan, VL2_an)

 cache=L2_Projection!(jBV_an_h, jBV_an, dΩan, VL2_an, nothing)
  L2_Projection!(jBV_an_h, jBV_an, dΩan, VL2_an, cache)

 
  a(w, v) = ∫(w * v) * dΩan
  l(v)    = ∫(v * jBV_an) * dΩan
  op      = AffineFEOperator(a, l, VL2_an, VL2_an)
  solver = LinearFESolver()
  uh_ = zero(op.trial)
  vh, cache = solve!(uh_,solver,op)
  solve(jBV_an_h,solver, op)


jBV_an_h = L2_Projection(jBV_an, dΩan, VL2_an)
jBV_cat_h = L2_Projection(jBV_cat, dΩcat, VL2_cat)

Tₙ = interpolate_everywhere(297, Vc)
Δτ = 1e-4
iₐ = 0.1517
ac((c, φₑ, Φₛ), (vc, vφₑ, vΦ)) = (1 / Δτ) * (∫(εan * vc * c)dΩan +
                                             ∫(εsep * vc * c)dΩsep +
                                             ∫(εcat * vc * c)dΩcat) -
                                 ∫(∇(vc) ⋅ N_a(∇(c), ∇(φₑ), cₙ, Tₙ))dΩan -
                                 ∫(∇(vc) ⋅ N_s(∇(c), ∇(φₑ), cₙ, Tₙ))dΩsep -
                                 ∫(∇(vc) ⋅ N_c(∇(c), ∇(φₑ), cₙ, Tₙ))dΩcat


lc((vc, vφₑ, vΦ)) = (1 / Δτ) * (∫(εan * vc * cₙ)dΩan +
                                ∫(εsep * vc * cₙ)dΩsep +
                                ∫(εcat * vc * cₙ)dΩcat) +
                    (Anodo.b / Anodo.electrolite.F) * ∫(jBV_an_h * vc)dΩan +
                    (Catodo.b / Catodo.electrolite.F) * ∫(jBV_cat_h * vc)dΩcat


#-----------------------------------------------------
# bilinear and linear forms emanating from φₑ
#-----------------------------------------------------   
aφₑ((c, φₑ, Φ), (vc, vφₑ, vΦ)) = (-1) * (∫(∇(vφₑ) ⋅ jₑ_a(∇(c), ∇(φₑ), cₙ, Tₙ))dΩan +
                                         ∫(∇(vφₑ) ⋅ jₑ_s(∇(c), ∇(φₑ), cₙ, Tₙ))dΩsep +
                                         ∫(∇(vφₑ) ⋅ jₑ_c(∇(c), ∇(φₑ), cₙ, Tₙ))dΩcat)

lφₑ((vc, vφₑ, vΦ)) = Anodo.b * ∫(jBV_an_h * vφₑ)dΩan +
                     Catodo.b * ∫(jBV_cat_h * vφₑ)dΩcat

#-----------------------------------------------------
# bilinear and linear forms emanating from Φₛ in anode and cathode regions
#-----------------------------------------------------      
aΦₛ((c, φₑ, Φₛ), (vc, vφₑ, vΦₛ)) = (-1) * (∫(∇(vΦₛ) ⋅ jₛ_a(∇(Φₛ)))dΩan +
                                           ∫(∇(vΦₛ) ⋅ jₛ_c(∇(Φₛ)))dΩcat)
lΦₛ((vc, vφₑ, vΦₛ)) = (-1) * (Anodo.b * ∫(jBV_an_h * vΦₛ)dΩan +
                              Catodo.b * ∫(jBV_cat_h * vΦₛ)dΩcat) +
                      ∫(iₐ * vΦₛ)dΓ1 - ∫(iₐ * vΦₛ)dΓ2

#-----------------------------------------------------
# Complete coupled bilinear and linear forms
#-----------------------------------------------------      
a((c, φₑ, Φₛ), (vc, vφₑ, vΦₛ)) = ac((c, φₑ, Φₛ), (vc, vφₑ, vΦₛ)) +
                                 aφₑ((c, φₑ, Φₛ), (vc, vφₑ, vΦₛ)) +
                                 aΦₛ((c, φₑ, Φₛ), (vc, vφₑ, vΦₛ))
l((vc, vφₑ, vΦₛ)) = lc((vc, vφₑ, vΦₛ)) +
                    lφₑ((vc, vφₑ, vΦₛ)) +
                    lΦₛ((vc, vφₑ, vΦₛ))



Dbc = MultiFieldBC([NothingBC(), NothingBC(), NothingBC()])
compmodel = StaticLinearModel(l, a, Umixed, Vmixed, Dbc)



update_cₛ(cₛ_an, jBV, anodo, micro_an, Δτ)
update_cₛ(cₛ_cat, jBV, catodo, micro_cat, Δτ)
update_cₛR(cₛR_an, cₛ_an)
update_cₛR(cₛR_cat, cₛ_cat)
update_jBV(jBV_an, cₛR_an, T, c, Φₛ, φₑ, anodo)
update_jBV(jBV_cat, cₛR_cat, T, c, Φₛ, φₑ, catodo)
