# Custom LAMMPS source (`fix bond/react`)

The simulations were run with **LAMMPS `lammps-15Jun2023`** (release of 15 June 2023),
built with MPI and (at least) the packages **MOLECULE** and **REACTION**.

The `fix bond/react` implementation in the REACTION package was modified for this project
(see the contributor list at the top of `fix_bond_react.cpp`: original code by J. Gissinger,
modified by I. Palaia, C. Vanhille Campos, B. Meadowcroft and F. Perez). To reproduce the
simulations, build LAMMPS with these two files instead of the stock ones:

```bash
tar xzf lammps-15Jun2023.tar.gz && cd lammps-15Jun2023
cp /path/to/this/repo/lammps_src/fix_bond_react.{cpp,h} src/REACTION/     # overwrite the stock files
cd src
make yes-molecule yes-reaction
make mpi                                                                  # produces src/lmp_mpi
```

The runscripts written by the `build_*.py` scripts in `model_scripts/` call the executable through
a `LAMMPS_EXE` variable (default `lmp_mpi`). Edit that line in the `build_*.py` file, or put the
executable on your `PATH`.

The generated input decks use, for example, `atom_style molecular`, `bond_style harmonic`, `pair_style lj/cut`
(and `hybrid/overlay` with `zero` in some scripts), a Langevin thermostat and `fix deform` for the stretch.
