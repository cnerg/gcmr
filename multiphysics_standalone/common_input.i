# This "input" file has various common parameters to be shared across
# MOOSE input files and OpenMC python scripts. To run any of the MOOSE
# input files, include this file via
#
# !include common_input.i
#
# All parameters in this input file should be in SI units
# Specifications come from https://mooseframework.inl.gov/virtual_test_bed/microreactors/gcmr/GCMR_Core_Neutronics.html

# geometric parameters

fuel_compact_radius = 0.0085 # (m)
moderator_compact_radius = 0.00693 # (m)
Cr_thickness = 0.00007 # (m)
FeCrAl_thickness = 0.0005 # (m)
poison_compact_radius = 0.0025 # (m)
coolant_compact_radius = 0.006 # (m)
control_compact_radius = 0.0095 # (m)
pin_lattice_pitch = 0.02 # (m)
lattice_flat_to_flat = 0.208 # (m)
active_height = 2 # (m)
refl_height = 0.2 # (m)
triso_pf = 0.4 # (-)
poison_pf = 0.25 # (-)
kernel_radius = 212.5e-6 # fissile kernel outer radius (m)
buffer_radius = 312.5e-6 # buffer outer radius (m)
PyC1_radius = 352.5e-6 # inner PyC outer radius (m)
SiC_radius = 387.5e-6 # SiC outer radius (m)
PyC2_radius = 427.5e-6 # outer PyC outer radius (m)
Gd2O3_poison_radius = 100.0e-6 # B4C poison kernel radius (m)
buffer_poison_radius = 118.0e-6 # buffer poison kernel radius (m)
PyC_poison_radius = 141.0e-6 # outer PyC poison kernel radius (m)
control_drum_radius = 0.09 # inner radius of control drum (m)
absorber_thickness = 0.01 # thickness of ring of absorber (m)
absorber_sector = 90 # degrees, the degrees 
outer_reflector_radius = 1.21 # outer radius of reflector (m)

# 1-to-1 feedback between solid conduction mesh and THM elements
n_refl_layers = 3 # (-)
n_active_layers = 30 # (-)

# material properties
kernel_density = 10744 # (kg/m3)
B4C_density = 2470 # (kg/m3)
buffer_density = 1040 # (kg/m3)
PyC_density = 1882 # (kg/m3)
SiC_density = 3171 # (kg/m3)
YH2_density = 4085 # (kg/m3)
Cr_density = 7190 # (kg/m3)
FeCrAl_density = 7055 # (kg/m3)
Gd2O3_density = 7070 # (kg/m3)
graphite_density = 1199.5 # (kg/m3)
BeO_density = 3010 # (kg/m3) at 900K (wolfram)
control_He_density = 3.33 # (kg/m3)
k_kernel = 3.5 # (W/m-K)
k_buffer = 0.5 # (W/m-K)
k_PyC = 4.0 # (W/m-K)
k_SiC = 13.9 # (W/m-K)
k_graphite_matrix = 15.0 # (W/m-K)
k_B4C = 92 # (W/m-K)
k_YH2 = 20 # (W/m-K)
k_Gd2O3 = 1.75 # (W/m-K) TODO confirm source is close to VTB model
k_Cr = 69.3864 # (W/m-K) average of thermal conductivity function on BISON ChromiumThermal from inlet to outlet temp
k_FeCrAl = 23.3666 # (W/m-K) average of 873.15 - 1373.15 values on BISON ThermalFeCrAl
k_He_stagnant = 0.3384755615 # (W/m-K)
k_BeO = 53 # (W/m-K) at 900 K 0% porosity (use this until determined appropriate way to model k(T))

# operating conditions
inlet_T = 873.15 # (K)
outlet_T = 1133.65 # (K) note this is the outlet for the infintie assembly VTB model, the full core has an outlet distribution
outlet_P = 7e6 # (Pa)
inlet_velocity = 15 # (m/s)
assembly_power = 225000 # (W)
full_core_power = 20000000 # (W)