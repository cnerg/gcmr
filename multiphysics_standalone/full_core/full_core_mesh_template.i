!include common_input.i

[GlobalParams]
  quad_center_elements = true
[]

# block IDs
# 1 = graphite
# 2 = fuel (TRISO homogenized in graphite)
# 3 = poison (particles homogenized in graphite)
# 4 = YH2 moderator
# 5 = Cr layer
# 6 = FeCrAl layer
# 7 = control rod He (treated as a solid)
# 8 = BeO
# 9 = B4C (control rod) (not present in inner)
# 101 = coolant (will be deleted)
# 107 = drum He (treated as a solid)
# 108 = drum Be0 (TRI elements need their own block ID and name)
# 1000 = dummy (will be deleted)
# surface IDs 
# 10000 = outer surface of deleted dummy assemblies/default outer surface
# 6000 = boundary through noon drum for 1/6th core (view xz plane y-axis into page)
# 6001 = boundary through two o'clock drum for 1/6th core (view xz plane y-axis into page)

# override alpha to rotate the drums by that angle
# note this script builds the drums in configuration with no command line override of alpha
alpha = 0 # drum angle to be overridden via command line (if rotating)
[Mesh]
  ### compact definitions
  [fuel_compact]
    type = PolygonConcentricCircleMeshGenerator
    num_sides = 6
    polygon_size = '${fparse pin_lattice_pitch/2}'
    ring_radii = '${fparse 0.7*fuel_compact_radius} ${fuel_compact_radius}'
    ring_intervals = '2 1'
    num_sectors_per_side = '6 6 6 6 6 6'
    ring_block_ids = '2 2'
    ring_block_names = 'fuel fuel'
    background_block_ids = '1'
    background_block_names = 'graphite'
    background_intervals = '3'
  []
  [coolant_compact] # create region with higher radii density near interface
    type = PolygonConcentricCircleMeshGenerator
    num_sides = '6'
    polygon_size = '${fparse pin_lattice_pitch/2}'
    ring_radii = '${coolant_compact_radius} ${fparse 1.25*coolant_compact_radius}'
    ring_intervals = '1 4'
    num_sectors_per_side = '6 6 6 6 6 6'
    ring_block_ids = '101 1'
    ring_block_names = 'coolant graphite'
    background_block_ids = '1'
    background_block_names = 'graphite'
    interface_boundary_id_shift = 100
    create_inward_interface_boundaries = true
    background_intervals = '3'
  []
  [poison_compact]
    type = PolygonConcentricCircleMeshGenerator
    num_sides = 6
    polygon_size = ${fparse pin_lattice_pitch/2}
    ring_radii = '${fparse 0.7*poison_compact_radius} ${poison_compact_radius}'
    ring_intervals = '1 1'
    num_sectors_per_side ='6 6 6 6 6 6'
    ring_block_ids = '3 3'
    ring_block_names = 'poison poison'
    background_block_ids = '1'
    background_block_names = 'graphite'
    background_intervals = '6'
  []
  [moderator_compact]
    type = PolygonConcentricCircleMeshGenerator
    num_sides = '6'
    polygon_size = ${fparse pin_lattice_pitch/2}
    ring_radii = '${fparse 0.6*moderator_compact_radius} ${fparse 0.8*moderator_compact_radius} ${fparse moderator_compact_radius} ${fparse moderator_compact_radius + Cr_thickness} ${fparse moderator_compact_radius + Cr_thickness + FeCrAl_thickness}'
    ring_intervals = '2 1 1 1 1'
    num_sectors_per_side ='6 6 6 6 6 6'
    ring_block_ids = '4 4 4 5 6'
    ring_block_names = 'moderator moderator moderator cr fecral'
    background_block_ids = '1'
    background_block_names = 'graphite'
    background_intervals = '2'
  []
  [control_hole]  # (not present in inner)
    type = PolygonConcentricCircleMeshGenerator
    num_sides = '6'
    polygon_size = '${fparse pin_lattice_pitch/2}'
    ring_radii = '${fparse 0.75*control_compact_radius} ${control_compact_radius}'
    ring_intervals = '1 1'
    num_sectors_per_side ='6 6 6 6 6 6'
    ring_block_ids = '7 7'
    ring_block_names = 'rod_He rod_He'
    background_block_ids = '1'
    background_block_names = 'graphite'
    background_intervals = '2'
  []
%%CONTROL_DRUMS%%  [inner_assembly]
    type = PatternedHexMeshGenerator
    inputs = 'fuel_compact coolant_compact poison_compact moderator_compact control_hole' # fuel 0, coolant 1, poison 2, mod 3, control 4
    hexagon_size = '${fparse lattice_flat_to_flat/2}'
    hexagon_size_style = apothem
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
    rotate_angle = 90 # rotates 90 degrees CCW so rightmost point is at the top
    background_block_id = '1' # corresponds to graphite in model
    background_intervals = '5'
  []
  [middle_assembly]
    type = PatternedHexMeshGenerator
    inputs = 'fuel_compact coolant_compact poison_compact moderator_compact control_hole' # fuel 0, coolant 1, poison 2, mod 3, control 4
    hexagon_size = '${fparse lattice_flat_to_flat/2}'
    hexagon_size_style = apothem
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
    rotate_angle = 90 # rotates 90 degrees CCW so rightmost point is at the top
    background_block_id = '1' # corresponds to graphite in model
    background_intervals = '5'
  []
  [outer_assembly]
    type = PatternedHexMeshGenerator
    inputs = 'fuel_compact coolant_compact poison_compact moderator_compact control_hole' # fuel 0, coolant 1, poison 2, mod 3, control 4
    hexagon_size = '${fparse lattice_flat_to_flat/2}'
    hexagon_size_style = apothem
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
    rotate_angle = 90 # rotates 90 degrees CCW so rightmost point is at the top
    background_block_id = '1' # corresponds to graphite in model
    background_intervals = '5'
  []
  [dummy]
    type = HexagonConcentricCircleAdaptiveBoundaryMeshGenerator
    num_sectors_per_side= '6 6 6 6 6 6'
    hexagon_size = '${fparse lattice_flat_to_flat/2}'
    background_intervals = '1'
    background_block_ids = '1000'
  []
  [full_core]
    type = PatternedHexMeshGenerator
    inputs = 'add_absorber_0 add_absorber_1 add_absorber_2 add_absorber_3 add_absorber_4 add_absorber_5 add_absorber_6 add_absorber_7 add_absorber_8 add_absorber_9 add_absorber_10 add_absorber_11 inner_assembly middle_assembly outer_assembly dummy'
              # 0              1              2              3              4              5              6              7              8              9              10              11              12             13              14             15
    pattern_boundary = 'NONE'
    generate_core_metadata = true
    pattern = '
                  15  15  15  00  15  15  15;
                15  11  14  14  14  14  01  15;
              15  14  14  13  13  13  14  14  15;
            10  14  13  13  13  13  13  13  14  02;
          15  14  13  13  12  12  12  13  13  14  15;
        15  14  13  13  12  12  12  12  13  13  14  15;
      15  09  14  13  12  12  12  12  12  13  14  03  15;
        15  14  13  13  12  12  12  12  13  13  14  15;
          15  14  13  13  12  12  12  13  13  14  15;
            08  14  13  13  13  13  13  13  14  04;
              15  14  14  13  13  13  14  14  15;
                15  07  14   14  14  14  05  15;
                  15  15  15  06  15  15  15'
  []
  [delete_dummy]
    type = BlockDeletionGenerator
    input = 'full_core'
    block = '1000'
    new_boundary = '10000'
  []
  [add_outer_reflector]
    type = PeripheralRingMeshGenerator
    input = 'delete_dummy'
    peripheral_layer_num = 2
    peripheral_ring_radius = '${outer_reflector_radius}'
    input_mesh_external_boundary = '10000'
    peripheral_ring_block_id = 8
    peripheral_ring_block_name = 'BeO'
  []
  [delete_plane_left]
    type = PlaneDeletionGenerator
    point = '0 0 0'
    normal = '-1 0 0'
    input = 'add_outer_reflector'
    new_boundary = '6000'
  []
  [delete_plane_right]
    type = PlaneDeletionGenerator
    point = '0 0 0'
    normal = '1 1.73205080757 0'
    input = 'delete_plane_left'
    new_boundary = '6001'
  []
  [rotate]
    type = TransformGenerator
    input = 'delete_plane_right'
    transform = 'ROTATE'
    vector_value = '0 -90 0' # euler angles of rotation in degrees so that normal = 0 1 0
  []
  [extrude]
    type = AdvancedExtruderGenerator
    input = 'rotate'
    direction = '0 1 0'
    heights = '${refl_height} ${active_height} ${refl_height}'
    num_layers = '${n_refl_layers} ${n_active_layers} ${n_refl_layers}'
    subdomain_swaps = '1 8 2 8 3 8 4 8 5 8 6 8 7 8;
                        ;
                       1 8 2 8 3 8 4 8 5 8 6 8 7 9'
  []
  [add_names]
    type = RenameBlockGenerator
    input = 'extrude'
    old_block = '9'
    new_block = 'B4C'
  []
  [delete_coolant]
    type = BlockDeletionGenerator
    input = 'add_names'
    block = '%%REMOVE_BLOCKS%%'
  []
  [rename_coolant_sideset]
    type = RenameBoundaryGenerator
    input = 'delete_coolant'
    old_boundary = 102 # 102 is what's left after deleting block 101 ?
    new_boundary = 'fluid_solid_interface'
    show_info = true # useful for prining mesh / subdomain ID information
  []

  construct_side_list_from_node_list = true
[]

# The following content is adding postprocessor(s) to check sideset areas.
# The reactor module is unfortunately quite brittle in its assignment of sideset
# IDs, so we want to be extra sure that any changes to sideset numbering are detected
# in our test suite.
[Problem]
  type = FEProblem
  solve = false
[]

[Postprocessors]
  [area_walls]
    type = AreaPostprocessor
    boundary = 'fluid_solid_interface'
  []
[]

[Executioner]
  type = Steady
[]

[Outputs]
  csv = true
  exodus = true
[]