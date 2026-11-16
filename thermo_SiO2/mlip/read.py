"""This script contains functions for reading SiO2 configurations."""

import sys
from pathlib import PosixPath
from ase.io import read
from .read_mlip_cfg import read_mlip_cfg_mlippy
from ..util.SiO2_parameter import Atom_order


def read_SiO2(file, atom_symbols, index=':', silent=False):
    """This function reads lammps or mlip SiO2 file generally.
    atom_symbols: ex) "Si O H Al"
    Supported file types: 
        mlip cfg (ex) a.cfg)
            Energy, forces and stress can be read using get_potential_energy(), ....
            (Here usually Energy in the cfg file is actually vasp 'free energy'
            but we use get_potential_energy() to read it.)

            Energy, forces and stress are stored on a SinglePointCalculator:
            get_potential_energy(), get_forces(), get_stress().
            Energy in the cfg is usually the VASP free energy (TOTEN), but it
            is stored as 'energy', so use get_potential_energy();
            get_potential_energy(force_consistent=True) raises an error.
            get_stress() = -virial/volume (eV/Ang^3); only if the cfg has stress.
            (No calculator is attached if the cfg has no forces.)


        lammps dump (a.dump or dump.a),
        lammps data file (a.dataf or a.lammps-data, try charge, then atom style),
        ase db (a.db).

    ex) cfgs = read_SiO2('a.cfg', atom_symbols='Si O H Al', index=':')
    cfgs is a list of ase Atoms objects, cfgs = [atoms_1, atoms_2, ...]

    It alwyas returns a list, even for a single configuration (ex) cfgs = [atoms_1])

    silent: less output
    """

    order = Atom_order(atom_symbols)
    if isinstance(file, PosixPath):
        file = str(file)  # 'in' does not work on PosixPath but only on string.
    if '.cfg' in file:
        # configs: configurations
        atom_symbol_tuple = order.atom_symbol_tuple_mlip()
        configs = read_mlip_cfg_mlippy(file,
                atom_symbol_tuple=atom_symbol_tuple, index=index)
    elif 'dump' in file:
        specorder = atom_symbols.split()
        configs = read(file, index=index, format='lammps-dump-text', specorder=specorder)
    elif ('dataf' in file) or ('lammps-data' in file) or ('.data' in file):  # lammps-data
        # config = read(file, format='lammps-data', atom_style='atomic')
        Z_of_type = order.Z_of_type_lammps()
        try:
            configs = read(file, index=index, format='lammps-data',
                           Z_of_type=Z_of_type, atom_style='atomic')
        except RuntimeError: # Style "atomic" not supported or invalid. Number of fields: 9
            configs = read(file, index=index, format='lammps-data',
                           Z_of_type=Z_of_type, atom_style='charge')
        # print(f'{config = }')
        # configs = [config]
    elif file.endswith('.db'):  # ase db
        print(f'{file = }')
        print(f'{index = }')
        configs = read(file, index=index)
    else:
        print('Error: unknown file format.')
        sys.exit()

    if type(configs).__name__ == 'Atoms':
        configs = [configs]
        # If there is one configuration, convert to a list of configs.
    if not silent:
        print(f'{len(configs)} configuration(s).')
        print(f'{configs[0] = }')
    return configs
