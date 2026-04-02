!include ../sixth_core/openmc.i
tol=0.01

[Problem]
  export_properties := false
  xml_directory := '.' # use local XML (homogenized TRISO)

  # neutronics parameters we might want to change 
  particles := '50000'
  inactive_batches := '50'
  batches := '150'
  power := '${sixth_core_power}'

  [CriticalitySearch]
    type = RotationSearch
    cell_ids = '193308 193313 193318' # find these cells by looking "rotation=" in XML and confirming dimensions match drum cylinders
    rotation_axis = 'z' # need to update drum cell rotation z-component since drums are rotated later to be physically y-aligned
    minimum = '0.0'
    maximum = '180.0'
    tolerance = '${tol}'
  []
[]

[Outputs]
  file_base := '${tol}/openmc' # output files to directory based on tolerance used in search
[]

