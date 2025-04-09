  [control_drum_%%DRUM_NUM%%]
    type = HexagonConcentricCircleAdaptiveBoundaryMeshGenerator
    meshes_to_adapt_to = '%%MESHES_TO_ADAPT_TO%%'
    sides_to_adapt = '%%SIDES_TO_ADAPT%%'
    hexagon_size = '${fparse lattice_flat_to_flat/2}'
    ring_radii = '${control_drum_radius} ${fparse control_drum_radius + absorber_thickness}'
    ring_intervals = '1 1'
    num_sectors_per_side = '6 6 6 6 6 6'
    ring_block_ids = '108 8'
    ring_block_names = 'drum_BeO BeO'
    background_block_ids = '101'
    background_block_names = 'coolant'
    background_intervals = '2'
    is_control_drum = true
  []
  [add_absorber_%%DRUM_NUM%%]
    type = AzimuthalBlockSplitGenerator
    input = 'control_drum_%%DRUM_NUM%%'
    start_angle = '${fparse ( (%%START_ANGLE%% + alpha) % 360 + 360) % 360}'
    angle_range = 90
    old_blocks = '8'
    new_block_ids = '9'
  []
