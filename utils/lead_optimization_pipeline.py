from pathlib import Path
#Python 标准库，pathlib 是 Python 自带的路径处理模块，Path 是其中的一个类。

from IPython.display import display, Markdown
#第三方库，display, Markdown这两个工具主要用于 Notebook 中的结果展示。

from .consts import Consts
from .specs import Specs
from .protein import Protein
from .ligand import Ligand
from .binding_site_detection import BindingSiteDetection
from .ligand_similarity_search import LigandSimilaritySearch
from .docking import Docking
from .interaction_analysis import InteractionAnalysis
from .optimized_ligands import OptimizedLigands
#Python 的一个重要概念——命名空间（Namespace）
#每个 .py 文件都有自己独立的模块命名空间，一个文件导入的类，其他文件无法自动使用。
'''
	__init__.py导入一些类方便外部调用，管理包的对外接口。是为了让别人方便地使用我这个包。
    lead_optimization_pipeline.py满足自身运行需求，	组织并执行药物设计流程。是为了让我自己能够使用其他模块的功能。
'''


class LeadOptimizationPipeline:
    #Python 中的初始化方法（Initializer）
    def __init__(self, project_name):#实例方法 self
        self.name = project_name
        
    #定义类方法
#在 Python 中，类里面定义的方法主要分为三种。
#实例方法	Instance Method	无需装饰器	self
#类方法	Class Method	@classmethod	cls
#静态方法	Static Method	@staticmethod	无特殊要求

#类方法 cls？
#@classmethod 是一个装饰器（Decorator），它使下面定义的方法成为类方法。
#调用这个方法时，Python 会自动将调用它的类传递给第一个参数 cls。
#作者希望使用者能够直接通过类名调用整个工作流。LeadOptimizationPipeline.run(...)
    @classmethod
    # 在类方法内部，通过 cls 创建当前类的一个实例
    def run(
        cls,
        project_name,
        input_data_filepath,#输入配置文件路径
        output_data_root_folder_path,#输出根目录路径
        frozen_data_filepath={
            "pubchem_similarity_search": None,
            "docking_pdbqt_files": None
                              },
    ):
        #路径处理
        input_data_filepath = Path(input_data_filepath)
        output_data_root_folder_path = Path(output_data_root_folder_path)
        frozen_data_filepath = {
            key: Path(path) if path is not None else path
            for key, path in frozen_data_filepath.items()
        }
        #两个 Python 语法：
        #字典推导式（Dictionary Comprehension）
        #条件表达式（Conditional Expression）

        #创建项目实例
        project = cls(project_name=project_name)
        project._report_initialized_project("1. Initializing Project")
        #这里调用的是一个实例方法。

        #给对象添加新的属性
        #一个对象的属性还可以是另一个对象
        project.Specs = Specs(
            input_data_filepath=input_data_filepath,
            output_data_root_folder_path=f"{output_data_root_folder_path}/{project.name}",
        )
        project._report_initialized_io("2. Initializing Input/Output")

        #对象之间如何传递数据、相互调用和协同工作。
        #创建 Protein 对象
        project.Protein = Protein(
            identifier_type=project.Specs.Protein.input_type,
            identifier_value=project.Specs.Protein.input_value,
            protein_output_path=project.Specs.OutputPaths.protein,
        )#链式属性访问（Chained Attribute Access）
        #调用项目的报告方法
        project._report_processed_protein("3. Processing Protein")


        #创建 Ligand 对象
        project.Ligand = Ligand(
            identifier_type=project.Specs.Ligand.input_type,
            identifier_value=project.Specs.Ligand.input_value,
            ligand_output_path=project.Specs.OutputPaths.ligand,
        )#关键字参数（Keyword Arguments）
        project._report_processed_ligand("4. Processing Ligand")


        #将一个对象传递给另一个对象
        #两个 Python 编程知识点：
        #1、位置参数与关键字参数
        #2、对象也可以作为参数传递
        project.BindingSiteDetection = BindingSiteDetection(
            project.Protein,#这里传递的是一个完整的 Python 对象
            project.Specs.BindingSite,
            project.Specs.OutputPaths.binding_site_detection,
        )#位置参数（Positional Arguments）
        project._report_detected_binding_site("5. Binding Site Detection")


        #对象之间的进一步协作
        project.LigandSimilaritySearch = LigandSimilaritySearch(
            project.Ligand,
            project.Specs.LigandSimilaritySearch,
            project.Specs.OutputPaths.similarity_search,
            frozen_data_filepath["pubchem_similarity_search"],
        )
        project._report_similar_ligands("6. Ligand Similarity Search")

#对比	第一次创建	第二次创建
#对象保存位置	project.Docking	project.Ligand.Docking
#处理的对象	相似化合物集合	原始配体
#输出目录	OutputPaths.docking	OutputPaths.ligand
#因为这个项目需要分别保存原始配体和候选化合物的计算结果，方便后续进行比较。
        project.Docking = Docking(#候选化合物结果
            project.Protein,
            list(project.Ligand.analogs.values()),#通过 list() 将字典视图转换成列表
            #.keys()	获取所有键
            #.values()	获取所有值
            #.items()	获取所有键值对
            project.Specs.Docking,
            project.Specs.OutputPaths.docking,
            frozen_data_filepath["docking_pdbqt_files"],
        )
        project.Ligand.Docking = Docking(#原始配体结果
            project.Protein,
            [project.Ligand],
            project.Specs.Docking,
            project.Specs.OutputPaths.ligand,
            frozen_data_filepath["docking_pdbqt_files"],
        )
        project._report_docked_poses("7. Docking Experiment")

        #候选化合物的分析结果
        project.InteractionAnalysis = InteractionAnalysis(
            project.Docking.pdbqt_filepath_extracted_protein,
            project.Docking.pdb_filepath_extracted_protein,
            project.Protein.residue_number_first,
            list(project.Ligand.analogs.values()),
            project.Docking.master_df,
            project.Specs.InteractionAnalysis,
            project.Specs.OutputPaths.interaction_analysis,
        )
        #原始配体的分析结果
        project.Ligand.InteractionAnalysis = InteractionAnalysis(
            project.Docking.pdbqt_filepath_extracted_protein,
            project.Docking.pdb_filepath_extracted_protein,
            project.Protein.residue_number_first,
            [project.Ligand],
            project.Ligand.Docking.master_df,
            project.Specs.InteractionAnalysis,
            project.Specs.OutputPaths.ligand,
        )
        project._report_interactions("8. Protein-Ligand Interaction Analysis")

        #将整个项目对象作为参数
        project.OptimizedLigands = OptimizedLigands(project)
        project._report_optimized_ligands("9. Selecting The Optimized Analog")

        project._report_pipeline_status("10. Pipeline Completed")

        #返回整个项目对象
        return project
    
    #静态方法 @staticmethod
    #静态方法是定义在类内部的一个方法，调用时 Python 不会自动传入实例或者类
    #它通常用来实现一些与这个类有关、又不依赖具体实例数据的工具功能。
    @staticmethod
    def _pprint(markdown_list):#这个方法的作用是在 Notebook 中展示带有颜色的文本。
        markdown_command = ""
        for command in markdown_list:
            text, color = command
            markdown_command += f"<span style='color:{color}'>{text}</span>"
        display(Markdown(markdown_command))

    @staticmethod
    def _pprint_header(header):#这个方法专门用于展示每一个阶段的标题。
        display(
            Markdown(
                f"<span style='color:blue'>**{header}:** "
                f"</span><span style='color:green'>Successful</span>"
            )
        )
#系统理解 Python 中的三种方法
#实例方法	类方法	静态方法





    #这个方法负责在 Notebook 中展示项目初始化的信息。
    # 这里还有一个小知识点，方法名称前面的单下划线 _ 通常表示这个方法供类或模块内部使用。
    #展示项目名称
    def _report_initialized_project(self, header):
        #实例方法调用静态方法
        self._pprint_header(header)
        self._pprint([(f"&nbsp;&nbsp;&nbsp;&nbsp;Project name: **{self.name}**", "black")])

    #展示输入输出路径
    def _report_initialized_io(self, header):
        self._pprint_header(header)
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;Input data read from: "
                    f"**{self.Specs.RawData.filepath}**",
                    "black",
                )
            ]
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Output folders created at: "
                    f"**{self.Specs.OutputPaths.root}**",
                    "black",
                )
            ]
        )

    def _report_processed_protein(self, header):
        self._pprint_header(header)
        display(self.Protein())
        #Python 中另外一个重要的特殊方法。__call__() 方法
        #报道蛋白质信息

    def _report_processed_ligand(self, header):
        self._pprint_header(header)
        display(self.Ligand())
        #报道配体信息

    #展示结合位点相关信息
    def _report_detected_binding_site(self, header):
        self._pprint_header(header)
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Binding site definition method: "
                    f"**{self.Specs.BindingSite.definition_method.name}**",
                    "black",
                )
            ]
        )
        if (
            self.Specs.BindingSite.definition_method
            is Consts.BindingSite.DefinitionMethods.DETECTION
        ):
            self._pprint(
                [
                    (
                        f"&nbsp;&nbsp;&nbsp;&nbsp;"
                        f"Binding site detection method: "
                        f"**{self.Specs.BindingSite.detection_method.name}**",
                        "black",
                    )
                ]
            )
            self._pprint(
                [
                    (
                        f"&nbsp;&nbsp;&nbsp;&nbsp;"
                        f"Selection method for best binding site: "
                        f"**{self.Specs.BindingSite.selection_method.name}**",
                        "black",
                    )
                ]
            )
            self._pprint(
                [
                    (
                        f"&nbsp;&nbsp;&nbsp;&nbsp;"
                        f"Selection criteria for best binding site: "
                        f"**{self.Specs.BindingSite.selection_criteria}**",
                        "black",
                    )
                ]
            )
            self._pprint(
                [
                    (
                        f"&nbsp;&nbsp;&nbsp;&nbsp;"
                        f"Name of selected binding site: "
                        f"**{self.BindingSiteDetection.best_binding_site_name}**",
                        "black",
                    )
                ]
            )
        else:
            raise AttributeError(
                f"Binding site definition tool unknown: {self.Specs.BindingSite.definition_method}"
            )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Binding site coordinates - center: "
                    f"**{self.Protein.binding_site_coordinates['center']}**",
                    "black",
                )
            ]
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Binding site coordinates - size: "
                    f"**{self.Protein.binding_site_coordinates['size']}**",
                    "black",
                )
            ]
        )

    #展示相似性搜索统计结果
    def _report_similar_ligands(self, header):
        self._pprint_header(header)
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;Search engine: "
                    f"**{self.Specs.LigandSimilaritySearch.search_engine.name}**",
                    "black",
                )
            ]
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Number of fetched analogs with a similarity higher than "
                    f"**{self.Specs.LigandSimilaritySearch.min_similarity_percent}%**: "
                    f"**{len(self.LigandSimilaritySearch.all_analogs)}**",
                    "black",
                )
            ]
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Dice-similarity range of fetched analogs: "
                    f"**{self.LigandSimilaritySearch.all_analogs['dice_similarity'].min()} - "
                    f"{self.LigandSimilaritySearch.all_analogs['dice_similarity'].max()}**",
                    "black",
                )
            ]
        )
        dice_similarity = (
            self.LigandSimilaritySearch.all_analogs.sort_values(
                by="dice_similarity", ascending=False
            )
            .head(1)
            .index.values[0]
        )#链式调用（Method Chaining）
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"CID of analog with the highest Dice-similarity: "
                    f"**{dice_similarity}**",
                    "black",
                )
            ]
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Number of selected drug-like analogs: "
                    f"**{len(self.Ligand.analogs)}**",
                    "black",
                )
            ]
        )
        sorted_analogs_df = self.LigandSimilaritySearch.all_analogs.sort_values(
            by="drug_score_total", ascending=False
        ).head(len(self.Ligand.analogs))
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Range of drug-likeness score in selected analogs: "
                    f"**{sorted_analogs_df['drug_score_total'].min()} - "
                    f"{sorted_analogs_df['drug_score_total'].max()}**",
                    "black",
                )
            ]
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"CID of analog with the highest drug-likeness score: "
                    f"**{sorted_analogs_df.head(1).index.values[0]}**",
                    "black",
                )
            ]
        )

    #展示对接结果及可视化
    def _report_docked_poses(self, header):
        self._pprint_header(header)
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Highest binding affinity of input ligand: "
                    f"**{self.Ligand.binding_affinity_best}**",
                    "black",
                )
            ]
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Binding affinity range of analogs: "
                    f"**{self.Docking.results_dataframe['affinity[kcal/mol]'].max()} - "
                    f"{self.Docking.results_dataframe['affinity[kcal/mol]'].min()}**",
                    "black",
                )
            ]
        )
        n_analog_poses = len(
            self.Docking.results_dataframe[
                self.Docking.results_dataframe["affinity[kcal/mol]"]
                < self.Ligand.binding_affinity_best
            ].sort_values(by=["affinity[kcal/mol]"])
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Number of analog docking poses with higher affinity than ligand: "
                    f"**{n_analog_poses}**",
                    "black",
                )
            ]
        )
        n_analogs = len(
            set(
                self.Docking.results_dataframe[
                    self.Docking.results_dataframe["affinity[kcal/mol]"]
                    < self.Ligand.binding_affinity_best
                ]
                .sort_values(by=["affinity[kcal/mol]"])
                .index.get_level_values(0)
            )
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Number of analogs with higher affinity than ligand: "
                    f"**{n_analogs}**",
                    "black",
                )
            ]
        )

        highest_aff_cids = set(
            self.Docking.results_dataframe[
                self.Docking.results_dataframe["affinity[kcal/mol]"]
                < self.Ligand.binding_affinity_best
            ]
            .sort_values(by=["affinity[kcal/mol]"])
            .index.get_level_values(0)
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"CIDs of analogs with higher affinity than ligand: "
                    f"**{highest_aff_cids}**",
                    "black",
                )
            ]
        )
        self.Docking.visualize_all_poses()

    #展示相互作用统计与图表
    def _report_interactions(self, header):
        self._pprint_header(header)
        n_interactions = (
            self.Ligand.InteractionAnalysis.results.sort_values(
                by="total_num_interactions", ascending=False
            )
            .head(1)["total_num_interactions"]
            .values[0]
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Highest number of total interactions in a docking pose of input ligand: "
                    f"**{n_interactions}**",
                    "black",
                )
            ]
        )
        self._pprint(
            [
                (
                    f"&nbsp;&nbsp;&nbsp;&nbsp;"
                    f"Range of total number of interactions in docking poses of analogs: "
                    f"**{self.InteractionAnalysis.results['total_num_interactions'].min()} - "
                    f"{self.InteractionAnalysis.results['total_num_interactions'].max()}**",
                    "black",
                )
            ]
        )
        self._pprint(
            [
                (
                    "&nbsp;&nbsp;&nbsp;&nbsp;"
                    "Correlation plot between binding affinity and number of interactions "
                    "in docking poses of analogs:",
                    "black",
                )
            ]
        )
        self.InteractionAnalysis.plot_interaction_affinity_correlation()

        display(self.InteractionAnalysis.visualize_all_interactions())

    #展示候选化合物汇总结果
    def _report_optimized_ligands(self, header):
        self._pprint_header(header)
        self.OptimizedLigands()
        print("\n")
        self._pprint([("**Selected analogs as final output:**", "blue")])
        self.OptimizedLigands.show_final_output()

        cid_pose_nr_list = []
        for final_analog in self.OptimizedLigands.output:
            for docking_pose_nr in range(1, len(final_analog.dataframe_docking) + 1):
                cid_pose_nr_list.append((final_analog.cid, docking_pose_nr))
        display(self.InteractionAnalysis.visualize_docking_poses_interactions(cid_pose_nr_list))

    #展示流程完成状态
    def _report_pipeline_status(self, header):
        self._pprint_header(header)
