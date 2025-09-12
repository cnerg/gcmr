!include common_input.i
[Mesh]
  [cmg]
    type = CartesianMeshGenerator
    dx = 1
    dim = 1
  []
[]

[Positions]
  [inner_assembly]
    type = HexagonalGridPositions
    center = '0.0 0.0 0.0'
    nr = 6
    pin_pitch = ${pin_lattice_pitch}
    lattice_flat_to_flat = ${lattice_flat_to_flat}
    pattern =   '2 1 0 0 1 2;
                1 3 0 1 0 3 1;
               0 0 1 0 0 1 0 0;
              0 1 0 2 1 2 0 1 0;
             1 0 0 1 0 0 1 0 0 1;
            2 3 1 2 0 1 0 2 1 3 2;
             1 0 0 1 0 0 1 0 0 1;
              0 1 0 2 1 2 0 1 0;
               0 0 1 0 0 1 0 0;
                1 3 0 1 0 3 1;
                 2 1 0 0 1 2'
    include_in_pattern = '1'
    outputs = none
  []
  [ia_up]
    type = TransformedPositions
    base_positions = 'inner_assembly'
    transform = ROTATE_XYZ
    vector_value = '0 0 90' # rotate around z axis 90 degrees
    outputs = none
  []
  [middle_assembly]
    type = HexagonalGridPositions
    center = '0.0 0.0 0.0'
    nr = 6
    pin_pitch = ${pin_lattice_pitch}
    lattice_flat_to_flat = ${lattice_flat_to_flat}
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
    include_in_pattern = '1'
    outputs = none
  []
  [ma_up]
    type = TransformedPositions
    base_positions = 'middle_assembly'
    transform = ROTATE_XYZ
    vector_value = '0 0 90' # rotate around z axis 90 degrees
    outputs = none
  []
  [outer_assembly]
    type = HexagonalGridPositions
    center = '0.0 0.0 0.0'
    nr = 6
    pin_pitch = ${pin_lattice_pitch}
    lattice_flat_to_flat = ${lattice_flat_to_flat}
    pattern =   '0 1 0 0 1 0;
                1 3 0 1 0 3 1;
               0 0 1 0 0 1 0 0;
              0 1 0 2 1 2 0 1 0;
             1 0 0 1 0 0 1 0 0 1;
            0 3 1 2 0 1 0 2 1 3 0;
             1 0 0 1 0 0 1 0 0 1;
              0 1 0 2 1 2 0 1 0;
               0 0 1 0 0 1 0 0;
                1 3 0 1 0 3 1;
                 0 1 0 0 1 0'
    include_in_pattern = '1'
    outputs = none
  []
  [oa_up]
    type = TransformedPositions
    base_positions = 'outer_assembly'
    transform = ROTATE_XYZ
    vector_value = '0 0 90' # rotate around z axis 90 degrees
    outputs = none
  []
  [full_core_pattern]
    type = HexagonalGridPositions
    center = '0.0 0.0 0.0'
    nr = 6
    pin_pitch = 0.208 # pitch between two assemblies is assembly dftf, currently needs to be explicit due MOOSE issue #30609
    lattice_flat_to_flat = 600 # very large number
    positions_pattern_indexing = 'ia_up 0
                                  ma_up 1 
                                  oa_up 2'
    positions_pattern  = '-1 2 2 2 2 -1;
                         2 2 1 1 1 2 2;
                        2 1 1 1 1 1 1 2;
                       2 1 1 0 0 0 1 1 2;
                      2 1 1 0 0 0 0 1 1 2;
                    -1 2 1 0 0 0 0 0 1 2 -1;
                      2 1 1 0 0 0 0 1 1 2;
                       2 1 1 0 0 0 1 1 2;
                        2 1 1 1 1 1 1 2;
                         2 2 1 1 1 2 2;
                         -1 2 2 2 2 -1'
    outputs = none
  []
  [shift_in_plane] # NOTE IF MOOSE FIXES THE INHERENET 30, USE 90 INSTEAD OF 120 (see cnerg/gcmr#53 for details)
    type = TransformedPositions
    base_positions = 'full_core_pattern'
    transform = ROTATE_XYZ
    vector_value = '0 0 120' # rotate 90 + the inherent 30 cw rotation
    outputs = none
  []
  [align_for_y_flow]
    type = TransformedPositions
    base_positions = 'shift_in_plane'
    transform = ROTATE_XYZ
    vector_value = '-90 0 0' # rotate around x axis 90 degrees
    outputs = 'out'
  []
[]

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

[Postprocessors]
  [n1]
    type = NumPositions
    positions = inner_assembly
  []
  [n2]
    type = NumPositions
    positions = middle_assembly
  []
  [n3]
    type = NumPositions
    positions = outer_assembly
  []
  [ntot]
    type = NumPositions
    positions = full_core_pattern
  []
[]
