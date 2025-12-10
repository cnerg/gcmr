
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

