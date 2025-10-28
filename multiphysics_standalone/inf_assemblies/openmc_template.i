### THIS IS A TEMPLATE FILE THAT WILL BE USED BY setup_simulation.py TO GENERATE INPUT FILES ###

!include common_input.i
num_layers_for_THM = ${fparse 2*n_refl_layers + n_active_layers} # 1-to-1 conformal
total_height =  ${fparse 2*refl_height + active_height}
n_fuel_compacts = @{N_FUEL_COMPACTS} 

[Mesh]
  # mesh mirror for sending and receiving data from other apps
  [solid]
    type = FileMeshGenerator
    file = solid_mesh_in.e
  []
  [fluid]
    type = FileMeshGenerator
    file = fluid_mesh_in.e
  []

  [add] # take the solid only and fluid only meshes and combine them
    type = CombinerGenerator
    inputs = 'solid fluid'
  []
  construct_side_list_from_node_list = true
[]

[AuxVariables]
  [material_id]
    family = MONOMIAL
    order = CONSTANT
  []
  [cell_temperature]
    family = MONOMIAL
    order = CONSTANT
  []
  [cell_density]
    family = MONOMIAL
    order = CONSTANT
  []
  [y]
    family = MONOMIAL
    order = CONSTANT
    block = 'fuel'
  []
  # receive THM computed heat transfer coefficient
  [HTC]
    family = MONOMIAL
    order = CONSTANT
  []
[]

[AuxKernels]
  [material_id]
    type = CellMaterialIDAux
    variable = material_id
  []
  [cell_temperature]
    type = CellTemperatureAux
    variable = cell_temperature
  []
  [cell_density]
    type = CellDensityAux
    variable = cell_density
  []
  [fluid_density]
    type = FluidDensityAux
    variable = density
    p = ${outlet_P}
    T = thm_temp
    fp = He
    execute_on = 'timestep_begin linear'
  []
  [y]
    type = ParsedAux
    variable = y
    use_xyzt = true
    expression = 'y'
  []
[]

[ICs]
  [set_solid_temp_to_inlet]
    type = ConstantIC
    variable = 'solid_temp'
    block = '@{SOLID_BLOCKS}' # graphite (1), fuel (2), poison (3), YH2 moderator (4), Cr (5), FeCrAl (6), @{CONTROL_COMMENT}BeO (8)
    value = ${inlet_T}
  []
  [set_thm_temp_to_inlet]
    type = ConstantIC
    variable = 'thm_temp'
    block = '@{FLUID_BLOCKS}'
    value = ${inlet_T}
  []
  [heat_source]
    type = ConstantIC
    variable = 'heat_source'
    block = 'fuel'
    value = ${fparse assembly_power/(n_fuel_compacts * pi * fuel_compact_radius * fuel_compact_radius * active_height)}
  []
[]

[FluidProperties] # matching Nicolas, compute density in main app and avoid extra transfer
  [He]
    type = IdealGasFluidProperties
    molar_mass = 0.004003 # kg/mol
    mu = 4.2926127588e-05 # dynamic viscosity Pa-s
    k = 0.338475615 # W/m-K
    gamma = 1.66
  []
[]

[MultiApps]
  [solid]
    type = TransientMultiApp
    app_type = CardinalApp
    input_files = 'solid.i'
    execute_on = 'timestep_end'
  []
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

[UserObjects]
  [T_wall_avg] # send to THM (via openmc main app)
    type = NearestPointLayeredSideAverage
    boundary = 'fluid_solid_interface'
    variable = solid_temp
    direction = y
    num_layers = ${fparse num_layers_for_THM}
    points_file = coolant_channel_positions.txt
    direction_min = '0.0'
    direction_max = '${total_height}'
    execute_on = 'initial timestep_end'
  []
[]

[Transfers]
  # send OpenMC heat source to solid
  [openmc_heat_source_to_solid]
    type = MultiAppGeneralFieldShapeEvaluationTransfer
    to_multi_app = solid
    source_variable = heat_source # openmc variable created to represent tallied heat source
    variable = power_density # AuxVariable in solid subapp used in CoupledForce kernel
    from_postprocessors_to_be_preserved = heat_source
    to_postprocessors_to_be_preserved = power
    search_value_conflicts = false
  []

  # receive solid temp in OpenMC
  [solid_temp_to_openmc]
    type = MultiAppGeometricInterpolationTransfer
    source_variable = T # temperature from solid subapp
    variable = solid_temp # receives temp and send to openmc
    from_multi_app = solid
    error_on_miss = true
    search_value_conflicts = false
  []

  # send T_wall UO to THM
  [wall_temp_avg_UO_to_THM]
    type = MultiAppGeneralFieldUserObjectTransfer
    to_multi_app = thm
    source_user_object = T_wall_avg # UserObject averaging wall temperature on fsi
    variable = T_wall # THM variable
    error_on_miss = true
    search_value_conflicts = false
  []

  # receive THM fluid temp in OpenMC
  [thm_temp_to_openmc]
    type = MultiAppGeneralFieldNearestLocationTransfer
    from_multi_app = thm
    source_variable = T # THM computed fluid temperature
    variable = thm_temp # fluid temperature reciever
    error_on_miss = true
    search_value_conflicts = false
  []

  # receive THM Hw in OpenMC
  [thm_HTC_to_openmc]
    type = MultiAppGeneralFieldNearestLocationTransfer
    from_multi_app = thm
    source_variable = Hw # THM computed heat transfer coefficient
    variable = HTC # HTC receiver
    to_boundaries = 'fluid_solid_interface'
    error_on_miss = true
    search_value_conflicts = false
  []

  # the following two transfers are from openmc (main app) to the solid app (sub app) but are sending quantities received from THM
  # send fluid temp to solid
  [thm_temp_to_solid]
    type = MultiAppGeneralFieldNearestLocationTransfer
    to_multi_app = solid
    source_variable = thm_temp # nodal variable created from fluid temp to send to solid for Robin BC
    variable = T_inf # solid variable for Robin BC
    to_boundaries = 'fluid_solid_interface'
    error_on_miss = true
    search_value_conflicts = false
  []

# send HTC to solid
  [thm_HTC_to_solid]
    type = MultiAppGeneralFieldNearestLocationTransfer
    to_multi_app = solid
    source_variable = HTC # THM receiver
    variable = HTC # solid variable for Robin BC
    to_boundaries = 'fluid_solid_interface'
    error_on_miss = true
    search_value_conflicts = false
  []
[]

[Problem]
  type = OpenMCCellAverageProblem
  # check_identical_cell_fills = true # turn on to make sure the below is valid
  identical_cell_fills =  '2' #  fuel blocks filled with identical cells (TRISO lattice)
  
  # neutronics
  particles = '@{N_PARTICLES}'
  inactive_batches = '@{N_INACTIVE}'
  batches = '@{N_TOTAL_BATCHES}'
  power = '${assembly_power}'
  scaling = '100' # conversion ratio of OpenMC units to MOOSE units (cm/m)

  # coupling variables
  temperature_variables = 'solid_temp; thm_temp'
  temperature_blocks = '@{SOLID_BLOCKS}; @{FLUID_BLOCKS}'
  density_blocks = '@{FLUID_BLOCKS}'
  lowest_cell_level = '1' # feedback on first level (level 0 is lattice, so we want cells within)
  source_rate_normalization = 'heating_local' # normalization for flux tally

  relaxation = robbins_monro

  [Filters]
    [simple_groups]
      type = EnergyFilter
      energy_boundaries = '0.0 1.0 1e5 20e6' # 1eV and 0.1 MeV bounds
    []
  []

  [Tallies]
    [heat_source]
      type = CellTally
      block = '@{SOLID_BLOCKS} @{FLUID_BLOCKS}'
      score = 'heating_local'
      name = 'heat_source'
      estimator = 'tracklength'
    []
    [flux]
      type = CellTally
      block = '@{SOLID_BLOCKS} @{FLUID_BLOCKS}'
      score = 'flux'
      name = 'neutron_flux'
      estimator = 'tracklength'
      filters = 'simple_groups'
    []
  []
[]

[Executioner]
  type = Transient
  dt = 0.1
  num_steps = 33

  # TODO SS detection on selected fields, include heat_source, solid_temp, fluid_temp, density
[]

[Outputs]
  exodus = true
  csv = true
  hide = 'y'
  [out]
    type = Checkpoint
    time_step_interval = 5
    num_files = 2
  []
[]

[Postprocessors]
  [heat_source]
    type = ElementIntegralVariablePostprocessor
    variable = heat_source
    block = '@{SOLID_BLOCKS} @{FLUID_BLOCKS}'
    execute_on = 'initial transfer timestep_end'
  []
  [max_tally_rel_err]
    type = TallyRelativeError
    value_type = max
    tally_score = 'heating_local'
  []
  [k]
    type = KEigenvalue
    value_type = 'combined'
    output = 'mean'
  []
  [k_std_dev]
    type = KEigenvalue
    value_type = 'combined'
    output = 'std_dev'
  []
  [k_rel_err]
    type = KEigenvalue
    value_type = 'combined'
    output = 'rel_err'
  []
  [min_power]
    type = ElementExtremeValue
    variable = heat_source
    value_type = min
    block = 'fuel'
  []
  [max_power]
    type = ElementExtremeValue
    variable = heat_source
    value_type = max
    block = 'fuel'
  []
  [y_location_of_max_power]
    type = ElementExtremeValue
    proxy_variable = heat_source
    variable = y
    block = 'fuel'
  []
[]

[VectorPostprocessors]
  [T_wall]
    type = SpatialUserObjectVectorPostprocessor
    userobject = T_wall_avg
  []
[]