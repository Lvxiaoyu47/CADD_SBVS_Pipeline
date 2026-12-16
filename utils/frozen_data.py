from pathlib import Path

#自动定位项目中存放预存数据的根目录
#采用这种写法的好处是，即使整个项目移动到其他电脑，只要内部目录结构保持一致，程序依然可以正确定位数据。
FROZEN_DATA_FILEPATH = Path(__file__).resolve().parents[1] / "data" / "FrozenData"

#用于统一管理预先保存的数据路径。
#在你的项目中主要包括两类：
#PubChem 相似性搜索结果。
#分子对接所需的 PDBQT 文件。
class FrozenData:
    def __init__(self, project, is_frozen=True):
        #实例对象拥有两个属性：pubchem_similarity_search和docking_pdbqt_files
        self.pubchem_similarity_search = self._set_pubchem_similarity_search(project, is_frozen)
        self.docking_pdbqt_files = self._set_docking_pdbqt_files(project, is_frozen)

    #属性装饰器 @property：它可以让我们像访问普通属性一样访问一个方法的返回值。
    @property
    def pipeline(self):
        return {
            "pubchem_similarity_search": self.pubchem_similarity_search,
            "docking_pdbqt_files": self.docking_pdbqt_files,
        }

    #设置 PubChem 搜索结果路径
    #方法名称前面的单下划线 _ 是 Python 的命名惯例，表示这个方法主要供类的内部使用。
    def _set_pubchem_similarity_search(self, project, is_frozen):
        if is_frozen:
            return FROZEN_DATA_FILEPATH / project / "FrozenPubchemQuery.csv"
        else:
            return None

    #设置分子对接文件路径
    def _set_docking_pdbqt_files(self, project, is_frozen):
        if is_frozen:
            return FROZEN_DATA_FILEPATH / project / "DockingPdbqt"
        else:
            return None
'''
总结一下，FrozenData 这个类的核心作用就是根据项目名称和预存数据开关，
生成并管理对应的数据路径，再通过 pipeline 属性统一提供给后续流程使用。
''' 