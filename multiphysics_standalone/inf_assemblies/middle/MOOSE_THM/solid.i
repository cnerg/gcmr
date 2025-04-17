!include common_input.i
num_layers_for_THM = ${fparse 2*n_refl_layers + n_active_layers} # 1-to-1 conformal
total_height =  ${fparse 2*refl_height + active_height}

# material fractions for homogenization of TRISO
kernel_fraction = ${fparse kernel_radius^3 / PyC2_radius^3}
buffer_fraction = ${fparse (buffer_radius^3 - kernel_radius^3) / PyC2_radius^3}
iPyC_fraction = ${fparse (PyC1_radius^3 - buffer_radius^3) / PyC2_radius^3}
SiC_fraction = ${fparse (SiC_radius^3 - PyC1_radius^3) / PyC2_radius^3}
oPyC_fraction = ${fparse (PyC2_radius^3 - SiC_radius^3) / PyC2_radius^3}

Gd2O3_poison_fraction = ${fparse Gd2O3_poison_radius^3/PyC_poison_radius^3}
buffer_poison_fraction = ${fparse (buffer_poison_radius^3 - Gd2O3_poison_radius^3)/PyC_poison_radius^3}
PyC_poison_fraction = ${fparse (PyC_poison_radius^3 - buffer_poison_radius^3)/PyC_poison_radius^3}

# WARNING YOU MUST OVERWRITE THIS VARIABLE ON THE COMMAND LINE
n_fuel_compacts = 0

[Mesh]
  type = FileMesh
  file = solid_mesh_in.e
[]

[Variables]
  [T]
  []
[]

[ICs]
  [power_density_IC]
    type = ConstantIC
    variable = power_density
    value = '${fparse sys_power/(n_fuel_compacts * pi * fuel_compact_radius * fuel_compact_radius * active_height )}'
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
  # variable to compute heat flux
  [heat_flux_normal]
    family = MONOMIAL
    order = CONSTANT
  []
[]

[AuxKernels]
  [heat_flux_normal] # computes - k ∇ T ⋅ n̂
    type = DiffusionFluxAux
    diffusion_variable = T
    component = normal
    diffusivity = thermal_conductivity
    variable = heat_flux_normal
    boundary = 'fluid_solid_interface'
  []
[]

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
    type = Density
    density = '${graphite_density}'
    block = 'graphite'
  []
  [fuel_compacts]
    type = HeatConductionMaterial
    thermal_conductivity_temperature_function = k_fuel_compact
    temp = T
    block = 'fuel'
  []
  [fuel_dens]
    type = Density
    block = 'fuel'
    density = '${fparse (kernel_fraction * kernel_density + buffer_fraction * buffer_density + (iPyC_fraction + oPyC_fraction) * PyC_density + SiC_fraction * SiC_density) * triso_pf + ( 1 - triso_pf) * graphite_density }'
  []
  [poison]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity_temperature_function = k_poison_compact
    block = 'poison'
  []
  [poison_dens]
    type = Density
    block = 'poison'
    density = '${fparse  (Gd2O3_poison_fraction*Gd2O3_density + buffer_poison_fraction*buffer_density + PyC_poison_fraction*PyC_density) * poison_pf + (1-poison_pf) * graphite_density}'
  []
  [moderator]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_YH2}'
    block = 'moderator'
  []
  [moderator_dens]
    type = Density
    block = 'moderator'
    density = '${YH2_density}'
  []
  [chromium]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_Cr}'
    block = 'cr'
  []
  [chromium_dens]
    type = Density
    block = 'cr'
    density = '${Cr_density}'
  []
  [fecral]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_FeCrAl}'
    block = 'fecral'
  []
  [fecral_dens]
    type = Density
    block = 'fecral'
    density = '${FeCrAl_density}'
  []
  [reflector]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_BeO}'
    block = 'BeO'
  []
  [reflector_dens]
    type = Density
    block = 'BeO'
    density = '${BeO_density}'
  []
  [control_hole_He]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_He_stagnant}'
    block = 'control_hole_he'
  []
  [control_hole_He_dens]
    type = Density
    block = 'control_hole_he'
    density = '${control_He_density}'
  []
  [control_rod]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_B4C}'
    block = 'B4C'
  []
  [control_rod_dens]
    type = Density
    block = 'B4C'
    density = '${B4C_density}'
  []
[]


[MultiApps]
  [thm]
    type = TransientMultiApp
    app_type = CardinalApp
    input_files = 'thm.i'
    execute_on = 'timestep_begin' 
    max_procs_per_app = 1
    bounding_box_padding = '0.01 0.0 0.01'
    positions_file = coolant_channel_positions.txt
    output_in_position = true
  []
[]

[UserObjects] # make UO conformal with mesh
  [q_wall_avg]
    type = NearestPointLayeredSideAverage
    boundary = 'fluid_solid_interface'
    variable = heat_flux_normal
    direction = y
    num_layers = ${fparse num_layers_for_THM}
    points_file = coolant_channel_positions.txt
    direction_min = '0.0'
    direction_max = '${total_height}'
  []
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

[Transfers]
  [T_wall_avg_to_THM]
    type = MultiAppGeneralFieldUserObjectTransfer
    to_multi_app = thm
    source_user_object = T_wall_avg
    variable = T_wall
    error_on_miss = true
    search_value_conflicts = false
  []

  [T_inf_from_THM]
    type = MultiAppGeneralFieldNearestLocationTransfer
    source_variable = T
    variable = T_inf
    from_multi_app = thm
    to_boundaries = 'fluid_solid_interface'
    error_on_miss = true
    search_value_conflicts = false
  []
  [HTC_from_THM]
    type = MultiAppGeneralFieldNearestLocationTransfer
    source_variable = Hw
    variable = HTC
    from_multi_app = thm
    to_boundaries = 'fluid_solid_interface'
    error_on_miss = true
    search_value_conflicts = false
  []
[]


[Executioner]
  type = Transient
  nl_abs_tol = 5e-8
  nl_rel_tol = 5e-8
  petsc_options_value = 'hypre boomeramg'
  petsc_options_iname = '-pc_type -pc_hypre_type'
  dt = 0.1

  line_search = none
  automatic_scaling = true

  steady_state_detection = true
  steady_state_tolerance = 5e-5
[]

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
  [max_fuel_T]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'fuel'
  []
  [max_graphite_T]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'graphite'
  []
  [max_poison_T]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'poison'
  []
  [max_moderator_T]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'moderator'
  []
  [max_cr_T]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'cr'
  []
  [max_fecral_T]
    type = ElementExtremeValue
    variable = T
    value_type = max
    block = 'fecral'
  []
  [power] # evalute the total power
    type = ElementIntegralVariablePostprocessor
    variable = power_density
    block = 'fuel'
    execute_on = 'transfer initial timestep_end'
  []
[]

[VectorPostprocessors]
  [q_wall]
    type = SpatialUserObjectVectorPostprocessor
    userobject = q_wall_avg
  []
  [T_wall]
    type = SpatialUserObjectVectorPostprocessor
    userobject = T_wall_avg
  []
[]
