
macro publish(mod, name)
  quote
    using Hyperion.$mod: $name
    export $name
  end
end

@publish PhysicalModels  Electrolite
@publish PhysicalModels  Particles
@publish PhysicalModels  Electrode
@publish PhysicalModels  Separator
 