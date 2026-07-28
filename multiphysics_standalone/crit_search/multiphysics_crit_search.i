!include ../sixth_core/openmc.i
tol=0.1
full_core_power :=20000000 # W
sixth_core_power :=  ${fparse full_core_power/6}

[Problem]
  export_properties := false
  xml_directory := '..' # use local XML, which is one level up from the power directory (homogenized TRISO)

  # neutronics parameters we might want to change 
  particles := '50000'
  inactive_batches := '75'
  batches := '200'
  power := '${sixth_core_power}'

  [CriticalitySearch]
    type = RotationSearch
    cell_ids = '1097 1102 1107' # find these cells by looking "rotation=" in XML and confirming dimensions match drum cylinders
    rotation_axis = 'z' # need to update drum cell rotation z-component since drums are rotated later to be physically y-aligned
    minimum = '0.0'
    maximum = '180.0'
    root_tol = '${tol}'
    tally_during_search = false
    run_critical_state = true
  []
[]

[Outputs]
  file_base := '${tol}/openmc' # output files to directory based on tolerance used in search
[]

