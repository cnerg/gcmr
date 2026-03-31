!include ../sixth_core/openmc.i
tol=0.001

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
    rotation_axis = 'y'
    minimum = '0.0'
    maximum = '180.0' # TODO figure out why 180.0 case has so many lost particles/issues
    tolerance = '${tol}'
  []
[]

[Outputs]
  file_base := '${tol}/openmc' # output files to directory based on tolerance used in search
[]

