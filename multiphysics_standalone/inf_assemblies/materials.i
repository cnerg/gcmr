[Functions]
  [k_TRISO]
    type = ParsedFunction
    expression = '${kernel_fraction} * ${k_kernel} + ${buffer_fraction} * ${k_buffer} + ${fparse iPyC_fraction + oPyC_fraction} * ${k_PyC} + ${SiC_fraction} * ${k_SiC}'
  []
  [k_fuel_compact] # volume average
    type = ParsedFunction
    expression = '${triso_pf} * k_TRISO + ${fparse 1.0 - triso_pf} * ${k_graphite_matrix}'
    symbol_names = 'k_TRISO'
    symbol_values = 'k_TRISO'
  []
  [k_poison_particle]
    type = ParsedFunction
    expression = '${Gd2O3_poison_fraction} * ${k_Gd2O3} + ${buffer_poison_fraction} * ${k_buffer} + ${PyC_poison_fraction} * ${k_PyC}'
  []
  [k_poison_compact]
    type = ParsedFunction
    expression = '${poison_pf} * k_poison_particle + ${fparse 1.0 - poison_pf} * ${k_graphite_matrix}'
    symbol_names = 'k_poison_particle'
    symbol_values = 'k_poison_particle'
  []
[]

[Materials]
  [graphite]
    type = HeatConductionMaterial
    thermal_conductivity = '${k_graphite_matrix}'
    block = 'graphite'
  []
  [graphite_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${graphite_density}'
    block = 'graphite'
  []
  [fuel_compacts]
    type = HeatConductionMaterial
    thermal_conductivity_temperature_function = k_fuel_compact
    temp = T
    block = 'fuel'
  []
  [fuel_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${fparse (kernel_fraction * kernel_density + buffer_fraction * buffer_density + (iPyC_fraction + oPyC_fraction) * PyC_density + SiC_fraction * SiC_density) * triso_pf + ( 1 - triso_pf) * graphite_density }'
    block = 'fuel'
  []
  [poison]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity_temperature_function = k_poison_compact
    block = 'poison'
  []
  [poison_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${fparse  (Gd2O3_poison_fraction*Gd2O3_density + buffer_poison_fraction*buffer_density + PyC_poison_fraction*PyC_density) * poison_pf + (1-poison_pf) * graphite_density}'
    block = 'poison'
  []
  [moderator]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_YH2}'
    block = 'moderator'
  []
  [moderator_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${YH2_density}'
    block = 'moderator'
  []
  [chromium]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_Cr}'
    block = 'cr'
  []
  [chromium_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${Cr_density}' 
    block = 'cr'
  []
  [fecral]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_FeCrAl}'
    block = 'fecral'
  []
  [fecral_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${FeCrAl_density}'
    block = 'fecral'
  []
  [reflector]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_BeO}'
    block = 'BeO'
  []
  [reflector_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${BeO_density}'
    block = 'BeO'
  []
  
[]
