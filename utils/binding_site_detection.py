from enum import Enum
from pathlib import Path

from .helpers import pdb
from .helpers import dogsitescorer
from .helpers import nglview


class BindingSiteDetection:
    class Consts:
        class DefinitionMethods(Enum):
            DETECTION = "detection"
            LIGAND = "ligand"
            COORDINATES = "coordinates"

    def __init__(self, protein_obj, binding_site_specs_obj, binding_site_output_path):
        self.output_path = Path(binding_site_output_path)
        self.Protein = protein_obj
        definition_method_name = f"compute_by_{binding_site_specs_obj.definition_method.name.lower()}"
        definition_method = getattr(self, definition_method_name)
        definition_method(protein_obj, binding_site_specs_obj, binding_site_output_path)

    def compute_by_coordinates(self, protein_obj, binding_site_specs_obj, binding_site_output_path=None):
        protein_obj.binding_site_coordinates = binding_site_specs_obj.coordinates

    def compute_by_ligand(self, protein_obj, binding_site_specs_obj, binding_site_output_path):
        ligand_object = pdb.extract_molecule_from_pdb_file(
            binding_site_specs_obj.protein_ligand_id,
            protein_obj.pdb_filepath,
            binding_site_output_path / binding_site_specs_obj.protein_ligand_id,
        )
        pocket_center = (
            ligand_object.positions.max(axis=0) + ligand_object.positions.min(axis=0)
        ) / 2
        pocket_size = ligand_object.positions.max(axis=0) - ligand_object.positions.min(axis=0) + 5
        pocket_coordinates = {
            "center": pocket_center.tolist(),
            "size": [pocket_size.tolist()],
        }
        protein_obj.binding_site_coordinates = pocket_coordinates
        return

    def compute_by_detection(self, protein_obj, binding_site_specs_obj, binding_site_output_path):
        detection_method_name = f"detect_by_{binding_site_specs_obj.detection_method.name.lower()}"
        detection_method = getattr(self, detection_method_name)
        detection_method(protein_obj, binding_site_specs_obj, binding_site_output_path)

    def detect_by_dogsitescorer(self, protein_obj, binding_site_specs_obj, binding_site_output_path):
        if hasattr(protein_obj, "pdb_code"):
            self.dogsitescorer_pdb_id = protein_obj.pdb_code
        elif hasattr(protein_obj, "pdb_filepath"):
            self.dogsitescorer_pdb_id = dogsitescorer.upload_pdb_file(protein_obj.pdb_filepath)
        else:
            raise AttributeError(f"Protein has neither `pdb_code` nor `pdb_filepath attributes.")

        if binding_site_specs_obj.protein_chain_id != "":
            if hasattr(protein_obj, "chains") and binding_site_specs_obj.protein_chain_id in protein_obj.chains:
                self.dogsitescorer_chain_id = binding_site_specs_obj.protein_chain_id
            else:
                raise ValueError(
                    f"The input protein chain-ID ({binding_site_specs_obj.protein_chain_id}) "
                    f"does not exist in the input protein. Existing chains are: {protein_obj.chains}"
                )
        elif hasattr(protein_obj, "chains") and len(protein_obj.chains)>0:
            self.dogsitescorer_chain_id = protein_obj.chains[0]
        else:
            self.dogsitescorer_chain_id = ""

        list_dogsitescorer_ligand_ids = []
        list_ligands_heavy_atom_count = []
        for ligand in protein_obj.ligands:
            list_ligands_heavy_atom_count.append(ligand[-1])
            if len(ligand) == 3:
                list_dogsitescorer_ligand_ids.append(
                    ligand[0] + "_" + ligand[1][0] + "_" + ligand[1][1:]
                )
            else:
                list_dogsitescorer_ligand_ids.append(ligand[0] + "_" + ligand[1] + "_" + ligand[2])

        if binding_site_specs_obj.protein_ligand_id != "":
            ligand_id = binding_site_specs_obj.protein_ligand_id
            if "_" in ligand_id:
                if ligand_id in list_dogsitescorer_ligand_ids:
                    self.dogsitescorer_ligand_id = ligand_id
                    self.dogsitescorer_chain_id = ligand_id.split("_")[1][0]
                else:
                    raise ValueError(
                        f"The input ligand-ID ({binding_site_specs_obj.protein_ligand_id}) "
                        f"does not exist in the input protein. Existing ligand-IDs are: "
                        f"{[ligand[0] for ligand in protein_obj.ligands]}"
                    )
            else:
                self.dogsitescorer_ligand_id = None
                for ligand in list_dogsitescorer_ligand_ids:
                    if ligand.split("_")[0] == ligand_id and (
                        ligand.split("_")[1][0] == self.dogsitescorer_chain_id
                    ):
                        self.dogsitescorer_ligand_id = ligand
                        break
                    else:
                        pass

                if self.dogsitescorer_ligand_id is None:
                    raise ValueError(
                        f"The input ligand-ID ({binding_site_specs_obj.protein_ligand_id}) "
                        f"does not exist in the input protein. Existing ligand-IDs are: "
                        f"{[ligand[0] for ligand in protein_obj.ligands]}"
                    )

        else:
            index_of_heaviest_ligand = list_ligands_heavy_atom_count.index(
                max(list_ligands_heavy_atom_count)
            )
            self.dogsitescorer_ligand_id = list_dogsitescorer_ligand_ids[index_of_heaviest_ligand]

        self.dogsitescorer_binding_sites_df = dogsitescorer.submit_job(
            self.dogsitescorer_pdb_id,
            self.dogsitescorer_ligand_id,
            self.dogsitescorer_chain_id,
        )
        dogsitescorer.save_binding_sites_to_file(
            self.dogsitescorer_binding_sites_df, binding_site_output_path
        )

        self.best_binding_site_name = dogsitescorer.select_best_pocket(
            self.dogsitescorer_binding_sites_df,
            binding_site_specs_obj.selection_method.value,
            binding_site_specs_obj.selection_criteria,
        )

        self.best_binding_site_data = self.dogsitescorer_binding_sites_df.loc[
            self.best_binding_site_name
        ]

        self.best_binding_site_coordinates = (
            dogsitescorer.calculate_pocket_coordinates_from_pocket_pdb_file(
                binding_site_output_path / (self.best_binding_site_name)
            )
        )

        protein_obj.binding_site_coordinates = self.best_binding_site_coordinates
        return

    def visualize(self, pocket_name):
        protein_input_type, protein_input_value = ("pdb_code", self.Protein.pdb_code) if hasattr(self.Protein, "pdb_code") else ("pdb", self.Protein.pdb_filepath)
        viewer = nglview.binding_site(
                protein_input_type,
                protein_input_value,
                f"{self.output_path / pocket_name}.ccp4",
            )
        return viewer

    def visualize_best(self):
        return self.visualize(self.best_binding_site_name)
