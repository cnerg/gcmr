!include common_input.i

channel_diameter = ${fparse 2*coolant_compact_radius}
num_layers_for_THM = ${fparse 2*n_refl_layers + n_active_layers}
total_height =  ${fparse 2*refl_height + active_height}

[GlobalParams]
  initial_p = ${outlet_P}
  initial_T = ${inlet_T}
  initial_vel = ${inlet_velocity} # m/s
  rdg_slope_reconstruction = full
  closures = none
  fp = He
[]

[Closures]
  [none]
    type = Closures1PhaseNone
  []
[]

[FluidProperties] # matching Nicolas
  [He]
    type = IdealGasFluidProperties
    molar_mass = 0.004003 # kg/mol
    mu = 4.2926127588e-05 # dynamic viscosity Pa-s
    k = 0.338475615 # W/m-K
    gamma = 1.66
  []
[]

# define components for THM to solve 1D area-averaged Navier Stokes on
[Components]
  [channel] # inlet at bottom of reactor
    type = FlowChannel1Phase
    position = '0.0 0.0 0.0' # put bottom THM mesh point at y-centroid of lowest conduction mesh element)
    orientation = '0 1 0 ' # flows in positive y-direction
    A = '${fparse pi * channel_diameter * channel_diameter/4}'
    D_h = ${channel_diameter}
    length = ${total_height}
    n_elems = ${num_layers_for_THM}
  []

  [inlet]
    type = InletVelocityTemperature1Phase
    input = 'channel:in'
    vel = ${inlet_velocity}
    T = ${inlet_T}
  []

  [outlet]
    type = Outlet1Phase
    input = 'channel:out'
    p = ${outlet_P}
  []

  [ht_exit]
    type = HeatTransferFromExternalAppTemperature1Phase
    flow_channel = channel
    P_hf = '${fparse channel_diameter * pi}'
    T_ext = T_wall
    var_type = elemental
  []
[]

[Materials]
  # wall friction closure
  [f_mat]
    type = ADWallFrictionChurchillMaterial
    block = channel
    D_h = D_h
    f_D = f_D
    vel = vel
    rho = rho
    mu = mu
  []

  # Wall heat transfer closure (all important is in Nu_mat)
  [Re_mat]
    type = ADReynoldsNumberMaterial
    block = channel
    Re = Re
    D_h = D_h
    mu = mu
    vel = vel
    rho = rho
  []
  [Pr_mat]
    type = ADPrandtlNumberMaterial
    block = channel
    cp = cp
    mu = mu
    k = k
  []
  [Nu_mat]
    type = ADParsedMaterial
    block = channel
    # Dittus-Boelter correlation
    expression = '0.022 * pow(Re, 0.8) * pow(Pr, 0.4)'
    property_name = 'Nu'
    material_property_names = 'Re Pr'
  []
  [Hw_mat] # computes convective heat transfer coefficient from Nusselt number
    type = ADConvectiveHeatTransferCoefficientMaterial
    block = channel
    D_h = D_h
    Nu = Nu
    k = k
  []
[]

# do not need to create a T_wall AuxVar since HeatTransferFromExternalAppTemperature1Phase creates it for you
[AuxVariables]
  [Hw] # materials are defined on elements
    family = MONOMIAL
    order = CONSTANT
  []
  [q_wall]
    family = MONOMIAL
    order = CONSTANT
  []
[]

[AuxKernels]
  [Hw_mat_to_aux]
    type = ADMaterialRealAux
    block = channel
    variable = Hw
    property = Hw
  []
  [compute_q_wall] # TODO make sure consistent with solid
   type = ADConvectiveHeatFlux1PhaseAux
   Hw = Hw
   T = T
   T_wall = T_wall
   variable = q_wall
  []
[]

[Preconditioning]
  [pc]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Transient
  nl_abs_tol = 5e-7
  nl_rel_tol = 5e-7
  dt = 0.1

  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'

  solve_type = NEWTON
  line_search = none
  automatic_scaling = true

  steady_state_detection = true
  steady_state_tolerance = 5e-5
[]

[Outputs]
  exodus = true
  csv = true
  print_linear_residuals = false

  [console]
    type = Console
    outlier_variable_norms = false
  []
[]

[UserObjects]
  [thm_t_of_y]
    type = LayeredAverage
    direction = y
    variable = T
    num_layers = ${num_layers_for_THM}
    direction_min = '0.0'
    direction_max = '${total_height}'
  []
  [thm_t_wall_of_y]
    type = LayeredAverage
    direction = y
    variable = T_wall
    num_layers = ${fparse num_layers_for_THM}
    direction_min = '0.0'
    direction_max = '${total_height}'
  []
  [thm_HTC_of_y]
    type = LayeredAverage
    direction = y
    variable = Hw
    num_layers = ${fparse num_layers_for_THM}
    direction_min = '0.0'
    direction_max = '${total_height}'
  []
  [thm_q_wall_of_y] # elemental q_Wall
    type = LayeredAverage
    direction = y
    variable = q_wall
    num_layers = ${fparse num_layers_for_THM}
    direction_min = '0.0'
    direction_max = '${total_height}'
  []
[]

[Postprocessors]
  [max_fluid_T]
    type = ElementExtremeValue
    variable = T
    value_type = max
  []
  [min_fluid_T]
    type = ElementExtremeValue
    variable = T
    value_type = min
  []
  [max_T_wall]
    type = ElementExtremeValue
    variable = T_wall
    value_type = max
  []
  [min_T_wall]
    type = ElementExtremeValue
    variable = T_wall
    value_type = min
  []
[]

[VectorPostprocessors]
  [T]
    type = SpatialUserObjectVectorPostprocessor
    userobject = thm_t_of_y
  []
  [T_wall]
    type = SpatialUserObjectVectorPostprocessor
    userobject = thm_t_wall_of_y
  []
  [q_wall]
    type = SpatialUserObjectVectorPostprocessor
    userobject = thm_q_wall_of_y
  []
  [HTC]
    type = SpatialUserObjectVectorPostprocessor
    userobject = thm_HTC_of_y
  []
[]