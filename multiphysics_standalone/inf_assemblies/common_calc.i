
num_layers_for_THM = ${fparse 2*n_refl_layers + n_active_layers} # 1-to-1 conformal
total_height =  ${fparse 2*refl_height + active_height}

# material fractions for homogenization of TRISO
kernel_fraction = ${fparse kernel_radius^3 / PyC2_radius^3}
buffer_fraction = ${fparse (buffer_radius^3 - kernel_radius^3) / PyC2_radius^3}
iPyC_fraction = ${fparse (PyC1_radius^3 - buffer_radius^3) / PyC2_radius^3}
SiC_fraction = ${fparse (SiC_radius^3 - PyC1_radius^3) / PyC2_radius^3}
oPyC_fraction = ${fparse (PyC2_radius^3 - SiC_radius^3) / PyC2_radius^3}

Gd2O3_poison_fraction = ${fparse Gd2O3_poison_radius^3/PyC_poison_radius^3}
buffer_poison_fraction = ${fparse (buffer_poison_radius^3 - Gd2O3_poison_radius^3)/PyC_poison_radius^3}
PyC_poison_fraction = ${fparse (PyC_poison_radius^3 - buffer_poison_radius^3)/PyC_poison_radius^3}