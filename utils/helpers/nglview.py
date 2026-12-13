import time
from pathlib import Path

import nglview as nv
from pypdb.clients.pdb.pdb_client import get_pdb_file

from ipywidgets import (
    AppLayout,
    Layout,
    Select,
)
from IPython.display import display
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import (
    colors,
)
import numpy as np
import pandas as pd

mpl.rcParams["figure.dpi"] = 300
mpl.rcParams["agg.path.chunksize"] = 10000


def get_structure(pdb_id):
    pdb_file_content = get_pdb_file(pdb_id) 
    structure = nv.TextStructure(pdb_file_content, ext='pdb')
    return structure
    
def get_pdb_nglviewer(pdb_id, default_representation=True, gui=False):
    structure = get_structure(pdb_id)
    nglviewer = nv.show_file(structure, default_representation=default_representation, gui=gui)
    return nglviewer


def protein(input_type, input_value, output_image_filename=None):
    if input_type == "pdb_code":
        viewer = get_pdb_nglviewer(input_value)
    else:
        with open(input_value) as f:
            viewer = nv.show_file(f, ext=input_type, default_representation=False)
            viewer.add_representation("cartoon", selection="protein")

    viewer.add_representation(repr_type="ball+stick", selection="hetero and not water")
    viewer.center("protein")

    if output_image_filename is not None:
        viewer.render_image(trim=True, factor=2)
        viewer._display_image()
        viewer.download_image(output_image_filename)
    return viewer


def binding_site(protein_input_type, protein_input_value, ccp4_filepath):
    viewer = protein(protein_input_type, protein_input_value)
    with open(Path(ccp4_filepath).with_suffix(".ccp4"), "rb") as f:
        viewer.add_component(f, ext="ccp4")
    viewer.center()

    return viewer


def docking(
    protein_filepath,
    list_docking_poses_filepaths,
    list_docking_poses_labels,
    list_docking_poses_affinities,
):
    _RESIDUES_AROUND = """
    var protein = this.stage.compList[0];
    var ligand_center = this.stage.compList[{index}].structure.atomCenter();
    var around = protein.structure.getAtomSetWithinPoint(ligand_center, {radius});
    var around_complete = protein.structure.getAtomSetWithinGroup(around);
    var last_repr = protein.reprList[protein.reprList.length-1];
    protein.removeRepresentation(last_repr);
    protein.addRepresentation("licorice", {{sele: around_complete.toSeleString()}});
    """
    print("Docking modes")
    print("(CID - mode)")

    viewer = nv.NGLWidget()

    protein_filepath = Path(protein_filepath)
    with open(protein_filepath) as f:
        viewer.add_component(f, ext=protein_filepath.suffix.strip("."))
    label_kwargs = dict(
        labelType="text",
        sele="@0",
        showBackground=True,
        backgroundColor="black",
    )
    list_docking_poses_affinities = list(
        map(lambda x: f"{x} kcal/mol", list_docking_poses_affinities)
    )
    for docking_pose_filepath, ligand_label in zip(
        list_docking_poses_filepaths, list_docking_poses_affinities
    ):
        docking_pose_filepath = Path(docking_pose_filepath)
        with open(docking_pose_filepath) as f:
            ngl_ligand = viewer.add_component(f, ext=docking_pose_filepath.suffix.strip("."))
        ngl_ligand.add_label(labelText=[str(ligand_label)], **label_kwargs)

    selector = Select(
        options=[(label, i) for (i, label) in enumerate(list_docking_poses_labels, 1)],
        description="",
        rows=len(list_docking_poses_filepaths) if len(list_docking_poses_filepaths) <= 52 else 52,
        layout=Layout(flex="flex-grow", width="auto"),
    )

    display(AppLayout(left_sidebar=selector, center=viewer, pane_widths=[1, 6, 1]))

    def _on_selection_change(change):
        if change["name"] == "value" and (change["new"] != change["old"]):
            viewer.hide(
                list(range(1, len(list_docking_poses_filepaths) + 1))
            )
            component = getattr(viewer, f"component_{change['new']}")
            component.show()
            component.center(500)
            viewer._execute_js_code(_RESIDUES_AROUND.format(index=change["new"], radius=6))

    selector.observe(_on_selection_change)
    _on_selection_change({"name": "value", "new": 1, "old": None})
    return viewer


def interactions(
    protein_filepath,
    list_docking_poses_filepaths,
    list_docking_poses_labels,
    list_docking_poses_affinities,
    list_docking_poses_plip_dicts,
):
    color_map = {
        "hydrophobic": [0.90, 0.10, 0.29],
        "hbond": [0.26, 0.83, 0.96],
        "waterbridge": [1.00, 0.88, 0.10],
        "saltbridge": [0.67, 1.00, 0.76],
        "pistacking": [0.75, 0.94, 0.27],
        "pication": [0.27, 0.60, 0.56],
        "halogen": [0.94, 0.20, 0.90],
        "metal": [0.90, 0.75, 1.00],
    }

    selector = Select(
        options=[(label, i) for (i, label) in enumerate(list_docking_poses_labels, 1)],
        description="",
        rows=len(list_docking_poses_filepaths) if len(list_docking_poses_filepaths) <= 52 else 52,
        layout=Layout(flex="flex-grow", width="auto"),
    )

    app = AppLayout(
        left_sidebar=selector,
        center=None,
        pane_widths=[1, 6, 1],
    )

    fig, axs = plt.subplots(nrows=2, ncols=4, figsize=(12, 1))
    plt.subplots_adjust(hspace=1)
    fig.suptitle("Color-map of interactions", size=10, y=1.3)
    for ax, (interaction, color) in zip(fig.axes, color_map.items()):
        ax.imshow(np.zeros((1, 5)), cmap=colors.ListedColormap(color_map[interaction]))
        ax.set_title(interaction, loc="center", fontsize=10)
        ax.set_axis_off()
    plt.show()

    list_docking_poses_affinities = list(
        map(lambda x: f"{x} kcal/mol", list_docking_poses_affinities)
    )

    protein_filepath = Path(protein_filepath)

    def _on_selection_change(change):
        if change["name"] == "value" and (change["new"] != change["old"]):
            if app.center is not None:
                app.center.close()

            app.center = viewer = nv.NGLWidget()

            with open(protein_filepath) as f:
                prot_component = viewer.add_component(
                    f, ext=protein_filepath.suffix.strip("."), default_representation=False
                )
            prot_component.add_representation("cartoon")
            time.sleep(1)

            label_kwargs = dict(
                labelType="text",
                sele="@0",
                showBackground=True,
                backgroundColor="black",
            )

            list_docking_poses_filepaths[change["new"]] = Path(
                list_docking_poses_filepaths[change["new"]]
            )
            with open(list_docking_poses_filepaths[change["new"]]) as f:
                lig_component = viewer.add_component(
                    f, ext=list_docking_poses_filepaths[change["new"]].suffix.strip(".")
                )
            lig_component.add_label(
                labelText=[str(list_docking_poses_affinities[change["new"]])], **label_kwargs
            )
            time.sleep(1)
            lig_component.center(duration=500)

            interactions = list_docking_poses_plip_dicts[change["new"]]
            if isinstance(interactions, list):
                if len(interactions) == 1:
                    interactions = interactions[0]
                else:
                    raise ValueError(
                        f"Contact TeachOpenCADD maintainers "
                        f"to check the temporary workaround on the interactions dict/list."
                    )

            interacting_residues = []

            for interaction_type, interaction_list in interactions.items():
                color = color_map[interaction_type]

                if len(interaction_list) == 1:
                    continue
                df_interactions = pd.DataFrame.from_records(
                    interaction_list[1:], columns=interaction_list[0]
                )
                for _, interaction in df_interactions.iterrows():
                    name = interaction_type
                    viewer.shape.add_cylinder(
                        interaction["LIGCOO"],
                        interaction["PROTCOO"],
                        color,
                        [0.1],
                        name,
                    )
                    interacting_residues.append(interaction["RESNR"])
            res_sele = " or ".join([f"({r} and not _H)" for r in interacting_residues])
            res_sele_nc = " or ".join(
                [f"({r} and ((_O) or (_N) or (_S)))" for r in interacting_residues]
            )

            prot_component.add_ball_and_stick(
                sele=res_sele, colorScheme="chainindex", aspectRatio=1.5
            )
            prot_component.add_ball_and_stick(
                sele=res_sele_nc, colorScheme="element", aspectRatio=1.5
            )

    selector.observe(_on_selection_change)
    _on_selection_change({"name": "value", "new": 0, "old": None})
    return app
