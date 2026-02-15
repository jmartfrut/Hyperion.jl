function (*)(Ten1::TensorValue,Ten2::TensorValue)
    return (⋅)(Ten1,Ten2)
  end
  function (*)(Ten1::TensorValue,Ten2::VectorValue)
    return (⋅)(Ten1,Ten2)
  end
  
  function Vector2Float(Vec::VectorValue)
    Float64(Vec.data[1])
  end
  

function setupfolder(folder_path::String)
   if !isdir(folder_path)
     mkdir(folder_path)
   else
     rm(folder_path,recursive=true)
     mkdir(folder_path)
   end
 end

#-----------------------------------------------------------
# Function that takes the first component of x in the macro
#-----------------------------------------------------------
xM(x)      =  x[1]
#-----------------------------------------------
# Initialization of macro variables
#-----------------------------------------------
function MacroInitialization(c₀,φₑ₀,Φₛ₀_anode, Φₛ₀_cathode, T₀, xM, FEM, L₁, L₂)
  cₙ           =  interpolate_everywhere(c₀, FEM.Vc)
  c            =  interpolate_everywhere(c₀, FEM.Vc)
  φₑ           =  interpolate_everywhere(φₑ₀, FEM.Vφₑ)
  function Φₛ₀(x)
    if x[1]<=L₁
       return Φₛ₀_anode
    elseif x[1]>L₁  &&  x[1]<L₂
      return 0.0
    elseif x[1]>=L₂
      return Φₛ₀_cathode
    end
  end
  Φₛ           =  interpolate_everywhere(Φₛ₀, FEM.VΦₛ)
  Tₙ           =  interpolate_everywhere(T₀, FEM.Vc)
  xMh          =  interpolate_everywhere(xM,FEM.Vc)
  return cₙ, c, φₑ, Φₛ, Tₙ, xMh
end
#-----------------------------------------------
# Constitutive laws for the 3 physics in the 3 regions of the domain (anode, separator and cathode)
#-----------------------------------------------
 function ConstitutiveLaws(anode_mat, cathode_mat, electrolite_mat, separator_mat, constant_mat)
  jₛ(∇Φₛ,σₛ)                   =  -σₛ*∇Φₛ
  jₛ_anode(∇Φₛ)                =  jₛ(∇Φₛ,anode_mat.σₛ)
  jₛ_cathode(∇Φₛ)              =  jₛ(∇Φₛ,cathode_mat.σₛ)

  
  jₑ(∇c,∇φₑ,cₙ,Tₙ)             =  -B*(κ(cₙ))*(∇φₑ     - 2*constant_mat.R*Tₙ/constant_mat.F*(1-electrolite_mat.t₀)/cₙ*∇c)
  jₑ_anode(∇c,∇φₑ,cₙ,Tₙ)       =  -anode_mat.B*(electrolite_mat.κ∘(cₙ))*(∇φₑ     - 2*constant_mat.R*Tₙ/constant_mat.F*(1-electrolite_mat.t₀)/cₙ*∇c)
  jₑ_cathode(∇c,∇φₑ,cₙ,Tₙ)     =  -cathode_mat.B*(electrolite_mat.κ∘(cₙ))*(∇φₑ   - 2*constant_mat.R*Tₙ/constant_mat.F*(1-electrolite_mat.t₀)/cₙ*∇c)
  jₑ_separator(∇c,∇φₑ,cₙ,Tₙ)   =  -separator_mat.B*(electrolite_mat.κ∘(cₙ))*(∇φₑ - 2*constant_mat.R*Tₙ/constant_mat.F*(1-electrolite_mat.t₀)/cₙ*∇c)
  
  N_anode(∇c,∇φₑ,cₙ,Tₙ)        =  -anode_mat.B*(electrolite_mat.D∘(cₙ))*∇c + (electrolite_mat.t₀/constant_mat.F)*(jₑ_anode(∇c,∇φₑ,cₙ,Tₙ))
  N_cathode(∇c,∇φₑ,cₙ,Tₙ)      =  -cathode_mat.B*(electrolite_mat.D∘(cₙ))*∇c + (electrolite_mat.t₀/constant_mat.F)*(jₑ_cathode(∇c,∇φₑ,cₙ,Tₙ))
  N_separator(∇c,∇φₑ,cₙ,Tₙ)    =  -separator_mat.B*(electrolite_mat.D∘(cₙ))*∇c + (electrolite_mat.t₀/constant_mat.F)*(jₑ_separator(∇c,∇φₑ,cₙ,Tₙ))

  s_anode(j_BV)                =  anode_mat.b/constant_mat.F*j_BV
  s_cathode(j_BV)              =  cathode_mat.b/constant_mat.F*j_BV

  return N_anode, N_cathode, N_separator, jₑ_anode, jₑ_cathode, jₑ_separator, jₛ_anode, jₛ_cathode, s_anode, s_cathode
end

#------------------------------------------
#  Weak form of the problem
#------------------------------------------
function MacroWeakForm(cₙ, Tₙ, cₛRₐₙ_anode, cₛRₐₙ_cathode, Φₛₙ, φₑₙ, jBV_anode, jBV_cathode, iₐ, anode, cathode, separator, TRIANG)

   dΩ₁                        =  TRIANG.dΩₐₙₒ
   dΩ₂                        =  TRIANG.dΩₛₑₚ
   dΩ₃                        =  TRIANG.dΩᵪₐₜ
   dΓₗ                        =  TRIANG.dΓₗ
   dΓᵣ                        =  TRIANG.dΓᵣ
   N_anode_eval(∇c, ∇φₑ)      =  N_anode(∇c, ∇φₑ, cₙ, Tₙ)
   N_cathode_eval(∇c, ∇φₑ)    =  N_cathode(∇c, ∇φₑ, cₙ, Tₙ)
   N_separator_eval(∇c, ∇φₑ)  =  N_separator(∇c, ∇φₑ, cₙ, Tₙ)
   jₑ_anode_eval(∇c,∇φₑ)      =  jₑ_anode(∇c,∇φₑ,cₙ,Tₙ) 
   jₑ_cathode_eval(∇c,∇φₑ)    =  jₑ_cathode(∇c,∇φₑ,cₙ,Tₙ) 
   jₑ_separator_eval(∇c,∇φₑ)  =  jₑ_separator(∇c,∇φₑ,cₙ,Tₙ)       
   #-----------------------------------------------------
   #-----------------------------------------------------
   # bilinear and linear forms emanating from c
   #-----------------------------------------------------
   Mc((c,φₑ,Φₛ),(vc,vφₑ,vΦ))   =  (1/Δτ)*(∫(anode.ε*vc*c)dΩ₁ + ∫(separator.ε*vc*c)dΩ₂ + ∫(cathode.ε*vc*c)dΩ₃)
   ac((c,φₑ,Φₛ),(vc,vφₑ,vΦ))   =  (-1)*(∫((∇(vc))⋅(N_anode_eval(∇(c),∇(φₑ))))dΩ₁ + ∫((∇(vc))⋅(N_separator_eval(∇(c),∇(φₑ))))dΩ₂ + ∫((∇(vc))⋅(N_cathode_eval(∇(c),∇(φₑ))))dΩ₃)
   lc((vc,vφₑ,vΦ))             =   (1/Δτ)*(∫(anode.ε*vc*cₙ)dΩ₁ + ∫(separator.ε*vc*cₙ)dΩ₂ + ∫(cathode.ε*vc*cₙ)dΩ₃) + 
                                    (∫((s_anode∘(jBV_anode))*vc)dΩ₁ + ∫((s_cathode∘(jBV_cathode))*vc)dΩ₃)                                                                                                              
   #-----------------------------------------------------
   # bilinear and linear forms emanating from φₑ
   #-----------------------------------------------------   
   aφₑ((c,φₑ,Φ),(vc,vφₑ,vΦ))  =  (-1)*(∫((∇(vφₑ))⋅(jₑ_anode_eval(∇(c),∇(φₑ))))dΩ₁ + ∫((∇(vφₑ))⋅(jₑ_separator_eval(∇(c),∇(φₑ))))dΩ₂ + ∫((∇(vφₑ))⋅(jₑ_cathode_eval(∇(c),∇(φₑ))))dΩ₃)
   lφₑ((vc,vφₑ,vΦ))           =   (∫(anode.b*((jBV_anode)*vφₑ))dΩ₁ + ∫(cathode.b*((jBV_cathode)*vφₑ))dΩ₃)
   #-----------------------------------------------------
   # bilinear and linear forms emanating from Φₛ in anode and cathode regions
   #-----------------------------------------------------      
   aΦₛ((c,φₑ,Φₛ),(vc,vφₑ,vΦₛ))    =  (-1)*(∫((∇(vΦₛ))⋅(jₛ_anode(∇(Φₛ))))dΩ₁ + ∫((∇(vΦₛ))⋅(jₛ_cathode(∇(Φₛ))))dΩ₃)
   lΦₛ((vc,vφₑ,vΦₛ))              =   (-1)*(∫(anode.b*jBV_anode*vΦₛ)dΩ₁ + ∫(cathode.b*jBV_cathode*vΦₛ)dΩ₃) + ∫(iₐ*vΦₛ)dΓₗ - ∫(iₐ*vΦₛ)dΓᵣ
   #-----------------------------------------------------
   # Complete coupled bilinear and linear forms
   #-----------------------------------------------------      
   a((c,φₑ,Φₛ),(vc,vφₑ,vΦₛ))    =  Mc((c,φₑ,Φₛ),(vc,vφₑ,vΦₛ)) + ac((c,φₑ,Φₛ),(vc,vφₑ,vΦₛ)) +
                                   aφₑ((c,φₑ,Φₛ),(vc,vφₑ,vΦₛ)) + aΦₛ((c,φₑ,Φₛ),(vc,vφₑ,vΦₛ)) 
   l((vc,vφₑ,vΦₛ))              =  lc((vc,vφₑ,vΦₛ)) + lφₑ((vc,vφₑ,vΦₛ)) + lΦₛ((vc,vφₑ,vΦₛ))
   return a, l
end

#--------------------------------------------------------------------------
# L2 projection of micro variables from macro gauss points to the macro nodes
#------------------------------------------------------------------------
function L2projection(q,Ω,dΩ,order)
  reffe     =  ReferenceFE(lagrangian,Float64,order)
  V         =  FESpace(Ω,reffe,conformity=:L2)
  a(u,v)    =  ∫( u*v )*dΩ
  l(v)      =  ∫( v*q )*dΩ
  op        =  AffineFEOperator(a,l,V,V)
  qh        =  solve(op)
  return qh
end

function L2projection(q₁,q₃,Ω,dΩ₁,dΩ₂,dΩ₃,order)
  reffe     =  ReferenceFE(lagrangian,Float64,order)
  V         =  FESpace(Ω,reffe,conformity=:L2)
  a(u,v)    =  ∫( u*v )*dΩ₁ + ∫( u*v )*dΩ₂ + ∫( u*v )*dΩ₃
  l(v)      =  ∫( v*q₁ )*dΩ₁ + ∫( v*q₃ )*dΩ₃
  op        =  AffineFEOperator(a,l,V,V)
  qh        =  solve(op)
  return qh
end


#--------------------------------------------------------------------------
# Solve macro problem
#------------------------------------------------------------------------
function SolveMacroProblem(a, l, Umixed, Vmixed)
  op    =  AffineFEOperator(a, l, Umixed, Vmixed)
  ph    =  solve(op)   
  return ph[1], ph[2], ph[3]
end


function SolveMacroProblem(a, l, Umixed, Vmixed, dΩ)
  problem  = StaticLinearModel(l, a, FEM.Umixed, FEM.Vmixed, MultiFieldBC([NothingBC(), NothingBC(), NothingBC()]), dΩ)  
  solve!(problem)
  return get_state(problem)[1], get_state(problem)[2], get_state(problem)[3]
end

