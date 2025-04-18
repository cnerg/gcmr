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
# 7 = control rod He
# 8 = BeO
# 9 = B4C (control rod)
# 101 = coolant
[Mesh]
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
  [control_hole]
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
  [bundle]
    type = PatternedHexMeshGenerator
    inputs = 'fuel_compact coolant_compact poison_compact moderator_compact control_hole' # fuel 0, coolant 1, poison 2, mod 3, control 4
    hexagon_size = ${fparse lattice_flat_to_flat/2}
    hexagon_size_style = apothem
    %%PATTERN%%
    rotate_angle = 90 # rotates 90 degrees CCW so rightmost point is at the top
    background_block_id = '1' # corresponds to graphite in model
    background_intervals = '5'
  []
  [rotate_for_horizontal_flow]
    type = TransformGenerator
    input = 'bundle'
    transform = 'ROTATE'
    vector_value = '0 -90 0' # euler angles of rotation in degrees so that normal = 0 1 0
  []
  [extrude]
    type = AdvancedExtruderGenerator
    input = 'rotate_for_horizontal_flow'
    direction = '0 1 0'
    heights = '${refl_height} ${active_height} ${refl_height}'
    num_layers = '${n_refl_layers} ${n_active_layers} ${n_refl_layers}'
    subdomain_swaps = '1 8 2 8 3 8 4 8 5 8 6 8 7 8;
                        ;
                       %%UR_SUBDOMAIN_SWAPS%%'
  []
  [add_names]
    type = RenameBlockGenerator
    input = 'extrude'
    old_block = '8 9'
    new_block = 'BeO B4C'
  []
  [delete]
    type = BlockDeletionGenerator
    input = 'add_names'
    block = '%%REMOVE_BLOCKS%%'
  []
  %%FINAL_LINES%%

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