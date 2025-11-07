### THIS IS A TEMPLATE FILE THAT WILL BE USED BY setup_simulation.py TO GENERATE INPUT FILES ###
!include common_input.i

[Mesh]
  [cmg]
    type = CartesianMeshGenerator
    dx = 1
    dim = 1
  []
[]

[Positions]
  [assembly]
    type = HexagonalGridPositions
    center = '0.0 0.0 0.0'
    nr = 6
    pin_pitch = ${pin_lattice_pitch}
    lattice_flat_to_flat = 10
    pattern =   '0 1 0 0 1 0;
                1 3 0 1 0 3 1;
               0 0 1 0 0 1 0 0;
              0 1 0 2 1 2 0 1 0;
             1 0 0 1 0 0 1 0 0 1;
            0 3 1 2 0 4 0 2 1 3 0;
             1 0 0 1 0 0 1 0 0 1;
              0 1 0 2 1 2 0 1 0;
               0 0 1 0 0 1 0 0;
                1 3 0 1 0 3 1;
                 0 1 0 0 1 0'
    include_in_pattern = '@{INCLUDE}'
    outputs = none
  []
  [rotate_around_z]
    type = TransformedPositions
    base_positions = 'assembly'
    transform = ROTATE_XYZ
    vector_value = '0 0 90' # rotate around z axis 90 degrees
  []
  [rotate_for_horizontal_flow]
    type = TransformedPositions
    base_positions = 'rotate_around_z'
    transform = ROTATE_XYZ
    vector_value = '-90 0 0' # rotate around x axis 90 degrees
    outputs = 'out'
  []
[]

# The following content is adding postprocessor(s) to check sideset areas.
# The reactor module is unfortunately quite brittle in its assignment of sideset
# IDs, so we want to be extra sure that any changes to sideset numbering are detected
# in our test suite.
[Problem]
  solve = false
[]

[Executioner]
  type = Steady
[]

[Outputs]
  [out]
    type = JSON
    execute_on = 'FINAL'
    file_base = 'coolant_channel_positions'
  []
[]