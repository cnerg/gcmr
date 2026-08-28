!include ../../multiphysics_standalone/sixth_core/openmc.i
tol=2
sixth_core_power :=  ${fparse full_core_power/6}

[Problem]
  # neutronics parameters we might want to change 
  particles := '50000'
  inactive_batches := '75'
  batches := '200'
  power := '${sixth_core_power}'
  export_properties := true

  # use zoning scheme to update the TRISO materials to correspond with their depletion zones
  [ModelModifiers]
    [fuel_zone]
      type = OpenMCCellMaterialFill
      cell_id = 1
      material_ids_file = 'fuel_material_fill_ids.h5'
    []
    [poison_zone]
      type = OpenMCCellMaterialFill
      cell_id = 125867
      material_ids_file = 'poison_material_fill_ids.h5'
    []
  []

  [CriticalitySearch]
    type = RotationSearch
    cell_ids = '319172 319177 319182' # find these cells by looking "rotation=" in XML and confirming dimensions match drum cylinders, correspond to each control drum
    rotation_axis = 'z' # need to update drum cell rotation z-component since drums are rotated later to be physically y-aligned
    minimum = '0.0'
    maximum = '180.0'
    root_tol = '${tol}'
    tally_during_search = false
    run_critical_state = true
  []
[]

[Outputs]
  file_base := 'mp_crit_tol_${tol}'
[]

