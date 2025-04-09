To generate a mesh for full-core multiphysics, first generate the mesh representing the solid parts of the system
```
~/cardinal/cardinal-opt -i solid_mesh.i --mesh-only
```
it will create a file named `solid_mesh_in.e`. Next, generate the mesh representing the fluid parts of the system.
```
~/cardinal/cardinal-opt -i fluid_mesh.i --mesh-only
```
it will create a file named `fluid_mesh_in.e`. Since these two meshes represent the entire domain, loading them both into a viewer, like paraview, will show that the fluid mesh fits exactly into the solid mesh.

In order to rotate the drums by an angle $\alpha$, overwrite the default value by passing it on the command line, e.g.
```
~/cardinal/cardinal-opt -i solid_mesh.i alpha=45 --mesh-only
```
The default of $\alpha=0$ builds the drums in configuration.

A python script that generates the MOOSE mesh input files is available. This is most useful in the case that a user wants to change aspects of the mesh and guarantee that the changes are reflected in both the solid and fluid meshes. Run `python build_mesh_inputs.py` with either the `-s` flag to build the solid mesh input file or `-f` to build the fluid mesh input file.