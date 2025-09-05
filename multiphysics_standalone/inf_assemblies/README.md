# How to run an assembly simulation
There are two types of multiphysics simulation for each assembly model, depending on whether or not neutronics is modeled. Navigate to the assembly of choice (inner, middle, or outer). The simulation will either be run from the assembly folder (`openmc.i` is the main app) of the `MOOSE_THM` subdirectory (`solid_main.i` is the main app). **If you are new to MOOSE and Cardinal, start with the MOOSE-THM only simulations**

Since some of the below steps can take a while, consider using `screen -dmS <session_name> -L -Logfile <log_file>.txt <CMD>` for any of the below `<CMD>`.

## OpenMC-MOOSE-THM
This simulation runs coupled OpenMC Monte Carlo neutron transport, MOOSE Heat Transfer Module heat conduction, and THM 1D fluid flow.
1. Navigate to the assembly of choice (`inner`, `middle`, or `outer`) and run the setup script to generate the simulation input files. The command `python setup_simulation.py -fs --main_app --sub_app --assembly <ASSEMBLY>`, where `<ASSEMBLY>` is one of `inner`, `middle`, or `outer` and matches the current directory name, will build the necessary input files to run a simulation. Expect the following files to be created `solid_mesh.i`, `fluid_mesh.i`, `coolant_channel_generator.i`, `openmc.i`, `solid.i` and `MOOSE_THM/solid_main.i`. 
2. Generate the actual mesh files via `~/cardinal/cardinal-opt -i common_input.i <mesh_input_file> --mesh-only --n-threads=<NT>` where `<mesh_input_file>` is either `solid_mesh.i` or `fluid_mesh.i`. Both the `solid_mesh_in.e` and `fluid_mesh_in.e` files are required for this simulation. They can be built in parallel using the `--n-threads=<NT>` flag, where `NT` is the specified number of OpenMP threads. *Be advised that using MPI to **build the meshes** can cause it to take longer*, so generally the `--n-threads` flag is superior.
3. A `coolant_channel_positions.txt` file is stored in the repository for ease of use.
    - *OPTIONAL: If you decide to change the design pattern and move coolant channels around, you will need to regenerate this file*. If the `coolant_channel_generator.i` file represents the coolant channel locations correctly, create a JSON file containing the data of interest via `~/cardinal/cardinal-opt -i coolant_channel_generator.i`. You will need to convert the JSON file to a csv like file and update the entries in `coolant_channel_positions.txt`. Often, the rotations in MOOSE result in values very close to zero coming in as very small numbers due to floating point math, typically, it is better to replace these numbers with `0.0` for readability.
4. Run the simulation `mpiexec -np <NP> ~/cardinal/cardinal-opt -i openmc.i --n-threads=<NT>` with `NP` MPI processes and `NT` threads per process. Chose $NP*NT$ to be less than or equal the number of available threads on the machine. The most optimal choice depends on your hardware.

### Multiphysics Coupling Diagrams
The diagrams below show which apps compute which quantities and how they are transferred to the other apps
<center><img src="../robin_solid_dirichlet_fluid.png" width="536" height="400"></center>

## MOOSE-THM only
This simulation runs coupled MOOSE Heat Transfer Module heat conduction and THM 1D fluid flow. It assumes a uniform neutron source in each fuel element and is a good sanity check that the coupling without neutronics produces something that makes sense. In general, it is important to make sure the thermal-fluids coupling is working before adding in neutronics. This simulation will run much more quickly than the above and is a good verification step. 

1. Generate the solid mesh, which is identical to the `OpenMC-MOOSE-THM` solid mesh. It can be copied or linked symbollically if the mesh was already generated.
2. If you want to change the coolant channel positions, you need to follow step `3)` from above in this directory.
3. Run the simulation `mpiexec -np <NP> ~/cardinal/cardinal-opt -i solid_main.i  --n-threads=<NT>` with `NP` MPI processes and `NT` threads per process. Note here, `solid.i` is the main app file.


### More granulatiry TODO update
The `setup_simulation.py` script actually calls a few other python scripts with the arguments passed along. If you are only concerned with one of the steps, you don't need to run the whole setup script each time. To generate a mesh for full-core multiphysics, use the `python build_mesh_inputs.py` with the `-s` flag to build the solid mesh input file and/or `-f` to build the fluid mesh input file. This builder script uses a template, which can be altered if the desired mesh properties need to chagne. To build the solid heat conduction app script, run `python bulid_solid.py`. It has arguments whether to build the sub-app version (when OpenMC is involved) or the main-app version (when heat conduction is the main app, assuming a uniform heat soruce).