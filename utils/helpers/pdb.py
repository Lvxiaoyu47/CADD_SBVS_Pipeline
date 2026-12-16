from pathlib import Path
import warnings

from biopandas.pdb import PandasPdb
import pypdb
from opencadd.structure.core import Structure


def read_pdb_file_content(input_type, input_value):
    if input_type == "pdb_code":
        pdb_file_content = pypdb.clients.pdb.pdb_client.get_pdb_file(input_value)
    elif input_type == "pdb_filepath":
        with open(input_value) as f:
            pdb_file_content = f.read()
    else:
        raise ValueError(f"Provided input type {input_type} not valid. Accepted values are 'pdb_code' and 'pdb_filepath'.")
    return pdb_file_content


def fetch_and_save_pdb_file(pdb_code, output_filepath):
    #获取 PDB 文件内容
    pdb_file_content = pypdb.clients.pdb.pdb_client.get_pdb_file(pdb_code)
    #添加文件后缀../1_Protein/3W32.pdb
    full_filepath = Path(output_filepath).with_suffix(".pdb")
    #将文件写入硬盘
    with open(full_filepath, "w") as f:
        f.write(pdb_file_content)
    #返回保存路径
    return full_filepath


def extract_molecule_from_pdb_file(molecule_name, input_filepath, output_filepath=None):
    pdb_structure = Structure.from_string(input_filepath)
    molecule_name = f"resname {molecule_name}" if molecule_name != "protein" else molecule_name
    extracted_structure = pdb_structure.select_atoms(molecule_name)
    if output_filepath is not None:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            extracted_structure.write(Path(output_filepath).with_suffix(".pdb"))
    return extracted_structure

#将文本数据转换为表格数据
def load_pdb_file_as_dataframe(pdb_file_text_content):
    ppdb = PandasPdb().read_pdb_from_list(pdb_file_text_content.splitlines(True))
    pdb_df = ppdb.df
    return pdb_df

#提取蛋白质的基本信息
def extract_info_from_pdb_file_content(pdb_file_text_content):
    pdb_content = pdb_file_text_content.strip().splitlines()
    for index, _ in enumerate(pdb_content):
        pdb_content[index] = pdb_content[index].split(maxsplit=1)
        if len(pdb_content[index]) > 1:
            pdb_content[index][1] = pdb_content[index][1].strip()
            if pdb_content[index][1][-1] == ";":
                pdb_content[index][1] = pdb_content[index][1][:-1]
            if (
                pdb_content[index][0] in ["TITLE", "REMARK", "COMPND"]
                and pdb_content[index][1][0].isdigit()
            ):
                temp = pdb_content[index][1].split(maxsplit=1)
                if len(temp) > 1:
                    pdb_content[index][1] = temp[1]

    info = {"Structure Title": [], "Name": [], "Chains": [], "Ligands": []}
    for content in pdb_content:
        if content[0] == "TITLE":
            info["Structure Title"].append(content[1])
        elif content[0] == "COMPND" and len(content) > 1: 
            if content[1].startswith("MOLECULE: "):
                info["Name"].append(content[1].split("MOLECULE: ")[1])
            elif content[1].startswith("CHAIN: "):
                info["Chains"].append(content[1].split("CHAIN: ")[1][0])
        elif content[0] == "HET":
            lig = list(filter(lambda x: x != "", content[1].split(" ")))
            lig[-1] = int(lig[-1])
            info["Ligands"].append(lig)
    info["Structure Title"] = "".join(info["Structure Title"])
    info["Name"] = ", ".join(info["Name"])
    return info
