import subprocess

import pandas as pd


def dock(
    ligand_path,
    protein_path,
    pocket_center,
    pocket_size,
    output_path,
    output_format="pdbqt",
    num_poses=10,
    exhaustiveness=10,
    random_seed=None,
    log=True,
):
    smina_command = (
        [
            "smina",
            "--ligand",
            str(ligand_path),
            "--receptor",
            str(protein_path),
            "--out",
            str(output_path) + "." + output_format,
            "--center_x",
            str(pocket_center[0]),
            "--center_y",
            str(pocket_center[1]),
            "--center_z",
            str(pocket_center[2]),
            "--size_x",
            str(pocket_size[0]),
            "--size_y",
            str(pocket_size[1]),
            "--size_z",
            str(pocket_size[2]),
            "--num_modes",
            str(num_poses),
            "--exhaustiveness",
            str(exhaustiveness),
        ]
        + (["--log", str(output_path) + "_log.txt"] if log else [])
        + (["--seed", str(random_seed)] if random_seed is not None else [])
    )

    output_text = subprocess.check_output(
        smina_command,
        universal_newlines=True,
    )
    return output_text


def convert_log_to_dataframe(raw_log):
    log = (
        raw_log.split("-----+------------+----------+----------")[1]
        .split("Refine")[0]
        .strip()
        .split("\n")
    )

    for index in range(len(log)):
        log[index] = log[index].strip().split(" ")
        log[index] = [int(log[index][0])] + [
            float(value) for value in log[index][1:] if value != ""
        ]

    df = pd.DataFrame(
        log,
        columns=[
            "mode",
            "affinity[kcal/mol]",
            "dist from best mode_rmsd_l.b",
            "dist from best mode_rmsd_u.b",
        ],
    )
    df.index = df["mode"]
    df.drop("mode", axis=1, inplace=True)
    return df
