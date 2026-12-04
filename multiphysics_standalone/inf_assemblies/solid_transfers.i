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
