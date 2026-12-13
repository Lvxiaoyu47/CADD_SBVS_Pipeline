from enum import Enum
from pathlib import Path
import logging

import plip
from plip.structure.preparation import PDBComplex  
from plip.exchange.report import BindingSiteReport
import pandas as pd

logging.getLogger(plip.__name__).setLevel(logging.WARNING)


class Consts:
    class InteractionTypes(Enum):
        H_BOND = "hbond"
        HYDROPHOBIC = "hydrophobic"
        SALT_BRIDGE = "saltbridge"
        WATER_BRIDGE = "waterbridge"
        PI_STACKING = "pistacking"
        PI_CATION = "pication"
        HALOGEN = "halogen"
        METAL = "metal"


def calculate_interactions(pdb_filepath):
    protein_ligand_complex = PDBComplex()
    protein_ligand_complex.load_pdb(str(Path(pdb_filepath).with_suffix(".pdb")))

    for ligand in protein_ligand_complex.ligands:
        protein_ligand_complex.characterize_complex(ligand)

    all_ligands_interactions = {}

    for ligand, ligand_binding_site in sorted(protein_ligand_complex.interaction_sets.items()):

        interaction_object = BindingSiteReport(
            ligand_binding_site
        )

        interaction_data = {
            interaction_type.value: (
                [getattr(interaction_object, f"{interaction_type.value}_features")]
                + getattr(interaction_object, f"{interaction_type.value}_info")
            )
            for interaction_type in Consts.InteractionTypes
        }

        all_ligands_interactions[ligand] = interaction_data

    return all_ligands_interactions


def create_dataframe_of_ligand_interactions(ligand_interaction_data, interaction_type):
    interaction_df = pd.DataFrame.from_records(
        ligand_interaction_data[interaction_type.value][1:],
        columns=ligand_interaction_data[interaction_type.value][0],
    )

    return interaction_df


def create_protein_ligand_complex(
    protein_pdbqt_filepath, docking_pose_pdbqt_filepath, ligand_id, output_filepath
):
    def pdbqt_to_pdbblock(pdbqt_filepath):
        lines = []
        with open(Path(pdbqt_filepath).with_suffix(".pdbqt")) as file:
            for line in file:
                if line[:4] == "ATOM":
                    lines.append(line[:67].strip())
        return "\n".join(lines)

    protein_pdbblock = pdbqt_to_pdbblock(protein_pdbqt_filepath)

    ligand_pdbblock = pdbqt_to_pdbblock(docking_pose_pdbqt_filepath)

    full_output_filepath = Path(output_filepath).with_suffix(".pdb")
    with open(full_output_filepath, "w") as file:
        file.write(protein_pdbblock)
        file.write(f"\nCOMPND    {ligand_id}\n")
        file.write(ligand_pdbblock)

    return full_output_filepath


def correct_protein_residue_numbers(ligand_interaction_data, protein_first_residue_number):
    for certain_interactions_data in ligand_interaction_data.values():
        for single_interaction_data in range(1, len(certain_interactions_data)):
            list_from_tuple = list(
                certain_interactions_data[single_interaction_data]
            )
            list_from_tuple[0] += protein_first_residue_number - 1
            certain_interactions_data[single_interaction_data] = tuple(
                list_from_tuple
            )
    return ligand_interaction_data
