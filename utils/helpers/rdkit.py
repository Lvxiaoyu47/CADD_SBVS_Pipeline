from rdkit import Chem  
from rdkit.Chem import Draw, AllChem, Descriptors
import numpy as np


def create_molecule_object(input_type, input_value):
    functions = {
        #作者将函数保存在了字典中
        "smiles": Chem.MolFromSmiles,
        "inchi": Chem.MolFromInchi,
        "smarts": Chem.MolFromSmarts,
        "pdb_file": Chem.MolFromPDBFile,
    }
    Molobj = functions[input_type](input_value)
    Molobj.smiles = Chem.MolToSmiles(Molobj)
    return Molobj


def draw_molecules(
    list_mol_objs,
    list_legends=None,
    mols_per_row=3,
    sub_img_size=(350, 350),
    filepath=None,
):
    if list_legends is None:
        list_legends = list(map(str, range(1, len(list_mol_objs) + 1)))
    figure = Draw.MolsToGridImage(
        list_mol_objs,
        molsPerRow=mols_per_row,
        subImgSize=sub_img_size,
        legends=list(map(str, list_legends)),
    )
    if filepath is not None:
        with open(f"{filepath}.png", "wb") as f:
            f.write(figure.data)
    return figure


def save_molecule_image_to_file(mol_obj, filepath):
    Draw.MolToFile(mol_obj, f"{filepath}.png")


def save_3D_molecule_to_SDfile(mol_obj, filepath):
    mol = Chem.AddHs(mol_obj)
    embedding = AllChem.EmbedMolecule(mol, maxAttempts=1000, clearConfs=True)
    uffoptim = AllChem.UFFOptimizeMolecule(mol, maxIters=1000)
    if embedding + uffoptim != 0:
        raise ValueError("Embedding/Optimization failed to converge.")
    session = Chem.SDWriter(f"{filepath}.sdf")
    session.write(mol)
    session.close()


def calculate_similarity_dice(mol_obj1, mol_obj2, morgan_radius=2, morgan_nbits=4096):
    morgan_fp_mol1 = AllChem.GetMorganFingerprintAsBitVect(
        mol_obj1, radius=morgan_radius, nBits=morgan_nbits
    )
    morgan_fp_mol2 = AllChem.GetMorganFingerprintAsBitVect(
        mol_obj2, radius=morgan_radius, nBits=morgan_nbits
    )
    dice_similarity = round(
        AllChem.DataStructs.DiceSimilarity(morgan_fp_mol1, morgan_fp_mol2), 2
    )
    return dice_similarity


def calculate_druglikeness(mol_obj):
    properties = {
        "mol_weight": round(Descriptors.MolWt(mol_obj), 3),
        "num_H_acceptors": Descriptors.NumHAcceptors(mol_obj),
        "num_H_donors": Descriptors.NumHDonors(mol_obj),
        "logp": round(Descriptors.MolLogP(mol_obj), 2),
        "tpsa": round(Descriptors.TPSA(mol_obj), 2),
        "num_rot_bonds": Descriptors.NumRotatableBonds(mol_obj),
        "saturation": round(Descriptors.FractionCSP3(mol_obj), 2),
        "drug_score_qed": round(Descriptors.qed(mol_obj), 2),
    }

    l1 = int(properties["mol_weight"] < 500)
    l2 = int(properties["num_H_acceptors"] <= 10)
    l3 = int(properties["num_H_donors"] <= 5)
    l4 = int(properties["logp"] < 5)
    properties["drug_score_lipinski"] = round((l1 + l2 + l3 + l4) / 4, 2)

    def molWt_score(molWt):
        if molWt <= 440:
            return np.exp(-((molWt - 300) ** 2) / 15000)
        else:
            return np.exp(-(molWt - 180) / 190) + 0.01

    def molLogP_score(molLogP):
        return np.exp(-((molLogP - 2.5) ** 2) / 9)

    def numHDonors_score(numHDonors):
        if numHDonors == 0:
            return 0.6
        elif numHDonors < 5:
            return np.exp(-((numHDonors - 1) ** 2) / 5)
        else:
            return np.exp(-((numHDonors - 1) ** 2) / 5) + (0.4 / numHDonors)

    def numHAcceptors_score(numHAcceptors):
        if numHAcceptors < 4:
            return np.exp(-((numHAcceptors - 3) ** 2) / 3)
        else:
            return np.exp(-0.3 * numHAcceptors / 0.8 + 1.4)

    def TPSA_score(TPSA):
        if TPSA < 50:
            return 0.015 * TPSA + 0.25
        else:
            return np.exp(-((TPSA - 50) ** 2) / 8000)

    def numRotBonds_score(numRotBonds):
        if numRotBonds < 10:
            return np.exp(-((numRotBonds - 4) ** 2) / 19)
        else:
            return np.exp(-((numRotBonds - 4) ** 2) / 19) + (1.5 / numRotBonds ** 1.5)

    def saturation_score(saturation):
        return np.exp(-((saturation - 0.625) ** 2) / 0.05)

    d1 = molWt_score(properties["mol_weight"])
    d2 = numHAcceptors_score(properties["num_H_acceptors"])
    d3 = numHDonors_score(properties["num_H_donors"])
    d4 = molLogP_score(properties["logp"])
    d5 = TPSA_score(properties["tpsa"])
    d6 = numRotBonds_score(properties["num_rot_bonds"])
    d7 = saturation_score(properties["saturation"])
    properties["drug_score_custom"] = round((d1 + d2 + d3 + d4 + d5 + d6 + d7) / 7, 2)

    properties["drug_score_total"] = round(
        (
            3 * properties["drug_score_qed"]
            + 2 * properties["drug_score_custom"]
            + properties["drug_score_lipinski"]
        )
        / 6,
        2,
    )
    return properties
