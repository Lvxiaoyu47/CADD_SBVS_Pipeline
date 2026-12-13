from pathlib import Path  
from openbabel import pybel  


def optimize_structure_for_docking(
    pybel_structure_object,
    add_hydrogens=True,
    protonate_for_pH=7.4,
    calculate_partial_charges=True,
    generate_3d_structure=False,
):
    if protonate_for_pH:
        pybel_structure_object.OBMol.CorrectForPH(protonate_for_pH)
    if add_hydrogens:
        pybel_structure_object.addh()
    if generate_3d_structure:
        pybel_structure_object.make3D(forcefield="mmff94s", steps=10000)
    if calculate_partial_charges:
        for atom in pybel_structure_object.atoms:
            atom.OBAtom.GetPartialCharge()
    return


def create_pdbqt_from_pdb_file(pdb_filepath, pdbqt_filepath, pH=7.4):
    molecule = next(pybel.readfile("pdb", str(Path(pdb_filepath).with_suffix(".pdb"))))
    optimize_structure_for_docking(molecule, protonate_for_pH=pH)
    molecule.write("pdbqt", str(Path(pdbqt_filepath).with_suffix(".pdbqt")), overwrite=True)
    return


def create_pdbqt_from_smiles(smiles, pdbqt_path, pH=7.4):
    molecule = pybel.readstring("smi", smiles)
    optimize_structure_for_docking(molecule, protonate_for_pH=pH, generate_3d_structure=True)
    molecule.write("pdbqt", str(Path(pdbqt_path).with_suffix(".pdbqt")), overwrite=True)
    return


def split_multistructure_file(filetype, filepath, output_folder_path=None):
    filepath = Path(filepath)
    filename = filepath.stem
    if output_folder_path is None:
        output_folder_path = filepath.parent
    else:
        output_folder_path = Path(output_folder_path)
        output_folder_path.mkdir(parents=True, exist_ok=True)

    structures = pybel.readfile(filetype, str(filepath))
    output_filepaths = []
    for i, structure in enumerate(structures, 1):
        output_filepath = output_folder_path / f"{filename}_{i}.{filetype}"
        output_filepaths.append(output_filepath)
        structure.write(filetype, str(output_filepath), overwrite=True)
    return output_filepaths


def merge_molecules_to_single_file(
    list_of_pybel_molecule_objects, output_filetype, output_filepath
):
    fullpath = Path(f"{output_filepath}.{output_filetype}")

    merged_molecule_file = pybel.Outputfile(output_filetype, str(fullpath))

    for pybel_molecule_object in list_of_pybel_molecule_objects:
        merged_molecule_file.write(pybel_molecule_object)

    merged_molecule_file.close()
    return fullpath
