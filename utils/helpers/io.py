from pathlib import Path

import pandas as pd


def create_dataframe_from_csv_input_file(
    input_data_filepath, list_of_index_column_names, list_of_columns_to_keep
):
    input_data_filepath = Path(input_data_filepath)

    input_df = pd.read_csv(input_data_filepath)
    input_df.set_index(list_of_index_column_names, inplace=True)
    input_df.drop(input_df.columns.difference(list_of_columns_to_keep), axis=1, inplace=True)
    return input_df


def copy_series_from_dataframe(input_df, index_name, column_name):
    subject_data = input_df.xs(index_name, level=0, axis=0)[column_name].copy()
    return subject_data


def create_folder(folder_name, folder_path=""):
    path = Path(folder_path) / folder_name
    path.mkdir(parents=True, exist_ok=True)
    return path
