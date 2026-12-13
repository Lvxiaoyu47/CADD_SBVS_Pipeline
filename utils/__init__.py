#__init__.py 起到了统一管理和对外提供模块接口的作用，方便其他程序调用。
from .consts import Consts
from .specs import Specs
from .protein import Protein
from .ligand import Ligand
from .binding_site_detection import BindingSiteDetection
from .ligand_similarity_search import LigandSimilaritySearch
from .docking import Docking
from .interaction_analysis import InteractionAnalysis
from .optimized_ligands import OptimizedLigands
from .lead_optimization_pipeline import LeadOptimizationPipeline
from .frozen_data import FrozenData
#这里是 Python 中的相对导入（Relative Import）
'''
from	从哪里导入
.	    当前所在的包
consts	模块名称，对应 consts.py 文件
import	导入
Consts	模块中定义的名称，这里很可能是一个类'''
#从当前 utils 包下的 consts.py 文件中，导入 Consts。
# - consts 是文件名（模块名）。- Consts 是文件里面定义的类名。
'''
通过在 __init__.py 中统一导入这些类，其他文件就可以直接从 utils 包中导入它们。
例如，原本需要这样写：
from utils.protein import Protein
from utils.ligand import Ligand
from utils.docking import Docking

现在可以直接写成：from utils import Protein, Ligand, Docking
'''