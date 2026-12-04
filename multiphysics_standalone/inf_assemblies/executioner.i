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
  steady_state_detection = true
  steady_state_tolerance = 5e-5
[]
