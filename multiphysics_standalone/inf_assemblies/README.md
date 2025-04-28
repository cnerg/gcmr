# How to run an assembly simulation
There are two types of multiphysics simulation for each assembly model, depending on whether or not neutronics is modeled. Navigate to the assembly of choice (inner, middle, or outer). The simulation will either be run from the assembly folder (`openmc.i` is the main app) of the `MOOSE_THM` subdirectory (`solid_main.i` is the main app). **If you are new to MOOSE and Cardinal, start with the MOOSE-THM only simulations**

Since some of the below steps can take a while, consider using `screen -dmS <session_name> -L -Logfile <log_file>.txt <CMD>` for any of the below `<CMD>`.

## OpenMC-MOOSE-THM
This simulation runs coupled OpenMC Monte Carlo neutron transport, MOOSE Heat Transfer Module heat conduction, and THM 1D fluid flow.
<<<<<<< HEAD
1) Navigate to the assembly of choice (`inner`, `middle`, or `outer`) and run the setup script to generate the simulation input files. The command `python setup_simulation.py -fs --main --sub -a <ASSEMBLY>`, where `<ASSEMBLY>` is one of `inner`, `middle`, or `outer` and matches the current directory name, will build the necessary input files to run a simulation. Expect the following files to be created `solid_mesh.i`, `fluid_mesh.i`, `coolant_channel_generator.i`, `solid.i` and `MOOSE_THM/solid_main.i`. 
=======
1) Navigate to the assembly of choice (`inner`, `middle`, or `outer`) and run the setup script to generate the simulation input files. The command `python setup_simulation.py -fs --main_app --sub_app -a <ASSEMBLY>`, where `<ASSEMBLY>` is one of `inner`, `middle`, or `outer` and matches the current directory name, will build the necessary input files to run a simulation. Expect the following files to be created `solid_mesh.i`, `fluid_mesh.i`, `coolant_channel_generator.i`, `solid.i` and `MOOSE_THM/solid_main.i`. 
>>>>>>> gonuke/automate_inf_assemb
2) Generate the actual mesh files via `~/cardinal/cardinal-opt -i <mesh_input_file> --mesh-only --n-threads=<NT>` where `<mesh_input_file>` is either `solid_mesh.i` or `fluid_mesh.i`. Both the `solid_mesh_in.e` and `fluid_mesh_in.e` files are required for this simulation. They can be built in parallel using the `--n-threads=<NT>` flag, where `NT` is the specified number of OpenMP threads. *Be advised that using MPI to **build the meshes** can cause it to take longer*, so generally the `--n-threads` flag is superior.
3) A `coolant_channel_positions.txt` file is stored in the repository for ease of use. *OPTIONAL: If you decide to change the design pattern and move coolant channels around, you will need to regenerate this file*. If the `coolant_channel_generator.i` file represents the coolant channel locations correctly, create a JSON file containing the data of interest via `~/cardinal/cardinal-opt -i coolant_channel_generator.i`. You will need to convert the JSON file to a csv like file and update the entries in `coolant_channel_positions.txt`. Often, the rotations in MOOSE result in values very close to zero coming in as very small numbers due to floating point math, typically, it is better to replace these numbers with `0.0` for readability.
4) Run the simulation `mpiexec -np <NP> ~/cardinal/cardinal-opt -i openmc.i n_fuel_compacts=<NFC> :n_fuel_compacts=<NFC> --n-threads=<NT>` with `NP` MPI processes and `NT` threads per process. Chose $NP*NT$ to be less than or equal the number of available threads on the machine. The most optimum choice depends on your hardware. **You must overwrite the number of fuel compacts** `<NFC>` **to corerspond with the given simulation.** The first overwrite is for the main app and the second one that appears after the `:` overwrites for all sub-apps. See the table below for the corresponding number given the simulation. Note here, `openmc.i` is the main app file.

## MOOSE-THM only
This simulation runs coupled MOOSE Heat Transfer Module heat conduction and THM 1D fluid flow. It assumes a uniform neutron source in each fuel element and is a good sanity check that the coupling without neutronics produces something that makes sense. In general, it is important to make sure the thermal-fluids coupling is working before adding in neutronics. This simulation will run much more quickly than the above and is a good verification step. 

1) Generate the solid mesh, which is identical to the `OpenMC-MOOSE-THM` solid mesh. It can be copied or linked symbollically if the mesh was already generated.
2) As above, if you want to change the coolant channel positions, you need to follow step `3)` from above and use the same file in this directory.
3) Run the simulation `mpiexec -np <NP> ~/cardinal/cardinal-opt -i solid_main.i n_fuel_compacts=<NFC> --n-threads=<NT>` with `NP` MPI processes and `NT` threads per process. **You must overwrite the number of fuel compacts** `<NFC>` **to corrspond with the given simulation.**  See the table below for the corresponding number given the simulation. Note here, `solid.i` is the main app file.

### Table of Fuel Compacts per Assembly
| Assembly    | `n_fuel_compacts` |
| -------- | ------- |
| inner  | 42 |
| middle | 48 |
| outer  | 48 |

If your simulation temperature distribution appears to be the inlet everywhere, **you forgot to specify `<NFC>`**.

### Multiphysics Coupling Diagrams
The diagrams below show which apps compute which quantities and how they are transferred to the other apps