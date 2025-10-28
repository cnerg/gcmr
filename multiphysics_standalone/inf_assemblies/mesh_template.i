### THIS IS A TEMPLATE FILE THAT WILL BE USED BY setup_simulation.py TO GENERATE INPUT FILES ###
!include @{ASSEMBLY_NAME}_@{SOLID_OR_FLUID}_pattern.i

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
  [rotate_for_horizontal_flow]
    type = TransformGenerator
    input = '@{ASSEMBLY_NAME}_assembly'
    transform = 'ROTATE'
    vector_value = '0 -90 0' # euler angles of rotation in degrees so that normal = 0 1 0
  []
  [extrude]
    type = AdvancedExtruderGenerator
    input = 'rotate_for_horizontal_flow'
    direction = '0 1 0'
    heights = '${refl_height} ${active_height} ${refl_height}'
    num_layers = '${n_refl_layers} ${n_active_layers} ${n_refl_layers}'
    subdomain_swaps = '@{LR_SUBDOMAIN_SWAPS};
                        ;
                       @{UR_SUBDOMAIN_SWAPS}'
  []
  [add_names]
    type = RenameBlockGenerator
    input = 'extrude'
    @{RENAME}
  []
  [delete]
    type = BlockDeletionGenerator
    input = 'add_names'
    block = '@{DELETE_BLOCKS}'@{MESH_FINALIZATION}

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

@{POSTPROCESSOR}

[Executioner]
  type = Steady
[]

[Outputs]
  csv = true
  exodus = true
[]