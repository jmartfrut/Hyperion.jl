

#-----------------------------------------------------------
# Function that takes the first component of x in the micro
#-----------------------------------------------------------
xμ(x)      =  x[1]         
#-----------------------------------------------------------
# Initialization of Cell States (micro-level)
#-----------------------------------------------------------
function MicroInitialization(cₛ₀_anode, cₛ₀_cathode, jₙ₀_anode, jₙ₀_cathode, TRIANG, Ucₛ_anode, Ucₛ_cathode)
  cₛ_ano           =  CellState(VectorValue(fill(cₛ₀_anode, num_free_dofs(Ucₛ_anode))...),TRIANG.dΩₐₙₒ)              
  cₛ_cat           =  CellState(VectorValue(fill(cₛ₀_cathode, num_free_dofs(Ucₛ_cathode))...),TRIANG.dΩᵪₐₜ)              
  cₛRₐ_ano         =  CellState(cₛ₀_anode,TRIANG.dΩₐₙₒ)              
  cₛRₐ_cat         =  CellState(cₛ₀_cathode,TRIANG.dΩᵪₐₜ)              
  jₙ₀_ano          =  CellState(jₙ₀_anode,TRIANG.dΩₐₙₒ)              
  jₙ₀_cat          =  CellState(jₙ₀_cathode,TRIANG.dΩᵪₐₜ)              
  return cₛ_ano, cₛ_cat, cₛRₐ_ano, cₛRₐ_cat, jₙ₀_ano, jₙ₀_cat
end

#-----------------------------------------------------------
# Update for cs (during the problem)
#-----------------------------------------------------------
function cₛUpdate_anode(cₛOld, jₙ, F, dΩμₐ, anode_mat, Δτ, dΓᵣₐ, xμ, Ucₛₐ, Vcₛₐ)
   cₛOldh       =  FEFunction(Ucₛₐ,get_array(cₛOld))
   aμ(cₛ,vₛ)  =  (1/Δτ)*∫(vₛ*cₛ*xμ*xμ)dΩμₐ + ∫(anode_mat.Dₛ∘(cₛOldh)*(∇(vₛ)⋅∇(cₛ))*xμ*xμ)dΩμₐ
   lμ(vₛ)     =  (-anode_mat.Rₐ*anode_mat.Rₐ/F*jₙ)*∫(vₛ)dΓᵣₐ +  (1/Δτ)*∫(vₛ*xμ*xμ*cₛOldh)dΩμₐ
    op         =  AffineFEOperator(aμ,lμ, Ucₛₐ, Vcₛₐ)
    cₛ_         =  VectorValue(get_free_dof_values(solve(op)))
  return true, cₛ_
end


function cₛUpdate_cathode(cₛOld, jₙ, F, dΩμᵪ, cathode_mat, Δτ, dΓᵣᵪ, xμ, Ucₛᵪ, Vcₛᵪ)
   cₛOldh       =  FEFunction(Ucₛᵪ,get_array(cₛOld))
   aμ(cₛ,vₛ)  =  (1/Δτ)*∫(vₛ*cₛ*xμ*xμ)dΩμᵪ + ∫(cathode_mat.Dₛ∘(cₛOldh)*(∇(vₛ)⋅∇(cₛ))*xμ*xμ)dΩμᵪ  
   lμ(vₛ)     =  (-cathode_mat.Rₐ*cathode_mat.Rₐ/F*jₙ)*∫(vₛ)dΓᵣᵪ +  (1/Δτ)*∫(vₛ*xμ*xμ*cₛOldh)dΩμᵪ
  #  lμ(vₛ)     =  (1/Δτ)*∫(vₛ*xμ*xμ*cₛOldh)dΩμᵪ
    op         =  AffineFEOperator(aμ,lμ, Ucₛᵪ, Vcₛᵪ)
    cₛ_        =  VectorValue(get_free_dof_values(solve(op)))
  return true, cₛ_
end

function cₛRₐUpdate(cₛRₐ, cₛ)
 return true, cₛ[end]
end



#-----------------------------------------------------------
# Update of jₙ in the micro-level (during the problem)
#----------------------------------------------------------- 
function jₙUpdate_anode(jₙ, cₛRₐ, Tₙ, c, Φₛ, φₑ, constant_mat, anode_mat)
  ηₛ      =  Φₛ  - φₑ - anode_mat.U(cₛRₐ/anode_mat.cₛmax)
  i₀      =  2*constant_mat.F*anode_mat.kₛ*sqrt(abs(c*cₛRₐ))*sqrt(max(anode_mat.cₛmax - cₛRₐ,0.0))
  jₙ_     =  i₀*sinh(constant_mat.F*ηₛ/(2*constant_mat.R*Tₙ))
  return true, jₙ_ 
end


function jₙUpdate_cathode(jₙ, cₛRₐ, Tₙ, c, Φₛ, φₑ, constant_mat, cathode_mat)
    ηₛ  =  Φₛ  - φₑ - cathode_mat.U(cₛRₐ/cathode_mat.cₛmax)
    i₀  =  2*constant_mat.F*cathode_mat.kₛ*sqrt(abs(c*cₛRₐ))*sqrt(max(cathode_mat.cₛmax - cₛRₐ,0.0))
    jₙ_  =  i₀*sinh(constant_mat.F*ηₛ/(2*constant_mat.R*Tₙ))
  return true, jₙ_ 
end

#-----------------------------------------------------------
# Definition of the Cell States updates
#-----------------------------------------------------------
function CellStatesUpdateRules(dΩμₐ, dΩμᵪ, anode_mat, cathode_mat, F, Δτ, dΓᵣₐ, dΓᵣᵪ, xμ, Ucₛₐ, Vcₛₐ, Ucₛᵪ, Vcₛᵪ)
  cₛUpdate_anode_eval(cₛ,  jₙ)                    =  cₛUpdate_anode(cₛ,   jₙ, F, dΩμₐ, anode_mat,  Δτ, dΓᵣₐ, xμ, Ucₛₐ, Vcₛₐ)
  cₛUpdate_cathode_eval(cₛ, jₙ)                   =  cₛUpdate_cathode(cₛ, jₙ, F, dΩμᵪ, cathode_mat, Δτ, dΓᵣᵪ, xμ, Ucₛᵪ, Vcₛᵪ)
  jₙUpdate_anode_eval(jₙ, cₛRₐ, Tₙ, c, Φₛ, φₑ)    =  jₙUpdate_anode(jₙ, cₛRₐ, Tₙ, c, Φₛ, φₑ, constant_mat, anode_mat)
  jₙUpdate_cathode_eval(jₙ, cₛRₐ, Tₙ, c, Φₛ, φₑ)  =  jₙUpdate_cathode(jₙ, cₛRₐ, Tₙ, c, Φₛ, φₑ, constant_mat, cathode_mat)
    return cₛUpdate_anode_eval, cₛUpdate_cathode_eval, jₙUpdate_anode_eval, jₙUpdate_cathode_eval
end







function Gridap.CellData.evaluate!(cache,f::CellState,x::CellPoint) 
  f.values
end


