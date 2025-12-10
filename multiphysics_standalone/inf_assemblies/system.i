[Variables]
  [T]
  []
[]

[ICs]
  [power_density_IC]
    type = ConstantIC
    variable = power_density
    value = '${fparse assembly_power/(n_fuel_compacts * pi * fuel_compact_radius * fuel_compact_radius * active_height )}'
    block = 'fuel'
  []
  [temp_IC]
    type = ConstantIC
    variable = T
    value = '${inlet_T}'
  []
[]

[BCs]
  [robin_bc_on_fsi]
    type = CoupledConvectiveHeatFluxBC
    variable = T
    boundary = 'fluid_solid_interface'
    htc = 'HTC'
    T_infinity = 'T_inf'
  []
[]

[Kernels]
  [diffusion]
    type = HeatConduction
    variable = T
  []
  [time_T]
    type = HeatConductionTimeDerivative
    variable = T
  []
  [source]
    type = CoupledForce
    variable = T
    v = power_density
    block = 'fuel'
  []
[]

[AuxVariables]
  # receive THM computed fluid temp
  [T_inf]
  []
  # receive THM computed heat transfer coefficient
  [HTC]
    family = MONOMIAL
    order = CONSTANT
  []
  # receive power density from OpenMC
  [power_density]
    family = MONOMIAL
    order = CONSTANT
    block = 'fuel'
  []
[]

[UserObjects] # make UO conformal with mesh
  [T_wall_avg]
    type = NearestPointLayeredSideAverage
    boundary = 'fluid_solid_interface'
    variable = T
    direction = y
    num_layers = ${fparse num_layers_for_THM}
    points_file = coolant_channel_positions.txt
    direction_min = '0.0'
    direction_max = '${total_height}'
    execute_on = 'initial timestep_end'
  []
[]
