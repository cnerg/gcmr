[Materials]
  [solid_He]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_He_stagnant}'
    block = 'rod_He'
  []
  [solid_He_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${control_He_density}'
    block = 'rod_He'
  []
  [control_rod]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_B4C}'
    block = 'B4C'
  []
  [control_rod_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${B4C_density}'
    block = 'B4C'
  []
[]
