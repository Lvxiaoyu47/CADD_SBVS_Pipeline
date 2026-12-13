from enum import Enum
from pathlib import Path

import pandas as pd
from rdkit.Chem import PandasTools

from .helpers import pubchem
PandasTools.RenderImagesInAllDataFrames(True)

from .helpers import rdkit


class Ligand:
    class Consts:
        class IdentifierTypes(Enum):
            NAME = "name"
            IUPAC_NAME = "iupac_name"
            SMILES = "smiles"
            CID = "cid"
            INCHI = "inchi"
            INCHIKEY = "inchikey"

    def __init__(self, identifier_type, identifier_value, ligand_output_path):
        self.dataframe = pd.DataFrame(columns=["Value"])
        self.dataframe.index.name = "Property"

        setattr(self, identifier_type.name.lower(), identifier_value)
        for identifier in self.Consts.IdentifierTypes:
            new_id = pubchem.convert_compound_identifier(
                identifier_type.value, identifier_value, identifier.value
            )
            setattr(self, identifier.value, new_id)
            self.dataframe.loc[identifier.value] = new_id

        self.rdkit_obj = rdkit.create_molecule_object("smiles", self.smiles)

        dict_of_properties = rdkit.calculate_druglikeness(self.rdkit_obj)
        for property_ in dict_of_properties:
            setattr(self, property_, dict_of_properties[property_])
            self.dataframe.loc[property_] = dict_of_properties[property_]

        ligand_output_path = Path(ligand_output_path)
        self.save_as_image(ligand_output_path / f"CID_{self.cid}")
        self.dataframe.to_csv(ligand_output_path / f"CID_{self.cid}.csv")

    def __repr__(self):
        return f"<Ligand CID: {self.cid}>"

    def __call__(self):
        df = pd.DataFrame({"Value": [self.rdkit_obj]}, index=[""])
        df.index.name = "Property"
        return pd.concat([df, self.dataframe])

    def remove_counterion(self):
        if "." in self.smiles:  
            ions = self.smiles.split(".")
            length_ions = list(map(len, ions))
            molecule_index = length_ions.index(max(length_ions))  
            molecule_smiles = ions[molecule_index]
        else:
            molecule_smiles = self.smiles
        return molecule_smiles

    def dice_similarity(self, mol_obj):
        return rdkit.calculate_similarity_dice(self.rdkit_obj, mol_obj)

    def save_as_image(self, filepath):
        rdkit.save_molecule_image_to_file(self.rdkit_obj, filepath)

    def save_3D_structure_as_SDF_file(self, filepath):
        rdkit.save_3D_molecule_to_SDfile(self.rdkit_obj, filepath)
