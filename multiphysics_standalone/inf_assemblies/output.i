[Outputs]
  exodus = true
  csv = true
[]


[Postprocessors]
  [heat_flux_integral] # evaluate total heat flux for normalization
    type = SideDiffusiveFluxIntegral
    diffusivity = thermal_conductivity
    variable = T
    boundary = 'fluid_solid_interface'
    execute_on = 'transfer timestep_end'
  []
  [Tmax_fuel]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'fuel'
  []
  [Tmax_graphite]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'graphite'
  []
  [Tmax_poison]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'poison'
  []
  [Tmax_moderator]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'moderator'
  []
  [Tmax_cr]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'cr'
  []
  [Tmax_fecral]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'fecral'
  []
  [power] # evalute the total power
    type = ElementIntegralVariablePostprocessor
    variable = power_density
    block = 'fuel'
    execute_on = 'initial transfer timestep_end'
  []
[]