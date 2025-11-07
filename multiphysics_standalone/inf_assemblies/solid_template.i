### THIS IS A TEMPLATE FILE THAT WILL BE USED BY setup_simulation.py TO GENERATE INPUT FILES ###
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

n_fuel_compacts = @{N_FUEL_COMPACTS}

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
  @{CONTROL}
[]

@{MULTIAPP}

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

@{TRANSFERS}


[Executioner]
  type = Transient
  nl_abs_tol = 5e-6
  nl_rel_tol = 5e-6
  # use a block Jacobi PC for thread invariant behavior
  l_max_its = 50 # prevent unnecessary linear iterations that come with a weaker PC
  petsc_options_value = ''
  petsc_options_iname = ''
  dtmin = 0.003125

  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 0.05
    optimal_iterations = 15
    iteration_window = 2
    linear_iteration_ratio = 100
    growth_factor = 2
    cutback_factor = 0.5
  []

  solve_type=NEWTON
  line_search = none
  automatic_scaling = true
@{SS_DETECT}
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