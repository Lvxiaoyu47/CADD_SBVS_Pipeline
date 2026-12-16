from enum import Enum
from pathlib import Path

import pandas as pd
from rdkit.Chem import PandasTools

from .helpers import pubchem
#这行代码启用了 RDKit 分子对象在 Pandas DataFrame 中的图像渲染功能。
PandasTools.RenderImagesInAllDataFrames(True)

from .helpers import rdkit


class Ligand:
    ## 嵌套类，用于统一管理配体相关的常量
    class Consts:
        #定义配体（Ligand）的六种分子标识方式（Identifier Types）
        # 枚举类，定义六种分子标识方式
        # 方便后续循环遍历并从 PubChem 获取对应的标识信息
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
        
        #从 PubChem 获取分子标识信息
        for identifier in self.Consts.IdentifierTypes:
            #这里会遍历刚才定义的六个枚举成员
            #调用 PubChem 查询函数
            new_id = pubchem.convert_compound_identifier(
                identifier_type.value, identifier_value, identifier.value
            )
            #setattr(self, "cid", "2426")——self.cid = "2426"
            setattr(self, identifier.value, new_id)
            #将查询结果同时保存到 DataFrame
            self.dataframe.loc[identifier.value] = new_id
            #self.cid	方便后续程序直接调用
            #self.dataframe.loc["cid"]	方便集中展示和


        #创建 RDKit 分子对象
        self.rdkit_obj = rdkit.create_molecule_object("smiles", self.smiles)
        #这一行是配体处理过程中非常重要的一步。
        
        #计算分子理化性质和类药性
        #调用理化性质计算函数,返回字典
        dict_of_properties = rdkit.calculate_druglikeness(self.rdkit_obj)
        #遍历字典并保存结果
        for property_ in dict_of_properties:
            #为什么变量名是 property_？
            #因为 Python 自带一个叫作 property 的内置对象，也就是我们前面学习 @property 时接触到的内容。
            setattr(self, property_, dict_of_properties[property_])
            self.dataframe.loc[property_] = dict_of_properties[property_]

        #保存分子结构和数据
        ligand_output_path = Path(ligand_output_path)
        self.save_as_image(ligand_output_path / f"CID_{self.cid}")
        self.dataframe.to_csv(ligand_output_path / f"CID_{self.cid}.csv")
#执行到这里，整个 __init__() 方法就完成了。

    #特殊方法 __repr__()它负责定义对象的字符串表示。
    def __repr__(self):
        return f"<Ligand CID: {self.cid}>"

    #特殊方法 __call__()它负责将分子结构和分子性质放在同一张表格中展示。
    def __call__(self):
        df = pd.DataFrame({"Value": [self.rdkit_obj]}, index=[""])
        df.index.name = "Property"
        return pd.concat([df, self.dataframe])
        #拼接两张表格

    #这个方法的设计目的是尝试去除对离子，保留主要的分子片段。
    def remove_counterion(self):
        if "." in self.smiles:#判断是否包含点号
            ions = self.smiles.split(".")#拆分字符串
            length_ions = list(map(len, ions))#计算每个字符串的长度
            molecule_index = length_ions.index(max(length_ions))  
            molecule_smiles = ions[molecule_index]
        else:
            molecule_smiles = self.smiles
        return molecule_smiles

    #这个方法负责计算两个分子之间的相似性。
    def dice_similarity(self, mol_obj):
        return rdkit.calculate_similarity_dice(self.rdkit_obj, mol_obj)

    def save_as_image(self, filepath):
        rdkit.save_molecule_image_to_file(self.rdkit_obj, filepath)

    def save_3D_structure_as_SDF_file(self, filepath):
        rdkit.save_3D_molecule_to_SDfile(self.rdkit_obj, filepath)
