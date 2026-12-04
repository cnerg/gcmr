# material fractions for homogenization of TRISO
kernel_fraction = ${fparse kernel_radius^3 / PyC2_radius^3}
buffer_fraction = ${fparse (buffer_radius^3 - kernel_radius^3) / PyC2_radius^3}
iPyC_fraction = ${fparse (PyC1_radius^3 - buffer_radius^3) / PyC2_radius^3}
SiC_fraction = ${fparse (SiC_radius^3 - PyC1_radius^3) / PyC2_radius^3}
oPyC_fraction = ${fparse (PyC2_radius^3 - SiC_radius^3) / PyC2_radius^3}

Gd2O3_poison_fraction = ${fparse Gd2O3_poison_radius^3/PyC_poison_radius^3}
buffer_poison_fraction = ${fparse (buffer_poison_radius^3 - Gd2O3_poison_radius^3)/PyC_poison_radius^3}
PyC_poison_fraction = ${fparse (PyC_poison_radius^3 - buffer_poison_radius^3)/PyC_poison_radius^3}

[Functions]
  [k_TRISO]
    type = ParsedFunction
    expression = '${kernel_fraction} * ${k_kernel} + ${buffer_fraction} * ${k_buffer} + ${fparse iPyC_fraction + oPyC_fraction} * ${k_PyC} + ${SiC_fraction} * ${k_SiC}'
  []
  [k_fuel_compact] # volume average
    type = ParsedFunction
    expression = '${triso_pf} * k_TRISO + ${fparse 1.0 - triso_pf} * ${k_graphite_matrix}'
    symbol_names = 'k_TRISO'
    symbol_values = 'k_TRISO'
  []
  [k_poison_particle]
    type = ParsedFunction
    expression = '${Gd2O3_poison_fraction} * ${k_Gd2O3} + ${buffer_poison_fraction} * ${k_buffer} + ${PyC_poison_fraction} * ${k_PyC}'
  []
  [k_poison_compact]
    type = ParsedFunction
    expression = '${poison_pf} * k_poison_particle + ${fparse 1.0 - poison_pf} * ${k_graphite_matrix}'
    symbol_names = 'k_poison_particle'
    symbol_values = 'k_poison_particle'
  []
[]
