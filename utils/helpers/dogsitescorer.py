import io
import gzip
import time
from pathlib import Path
import re

import requests
import pandas as pd
from biopandas.pdb import PandasPdb
import redo

from . import pdb


class APIConsts:
    class FileUpload:
        URL = "https://proteins.plus/api/pdb_files_rest"
        REQUEST_MSG = "pdb_file[pathvar]"
        RESPONSE_MSG = {
            "status": "status_code",
            "status_codes": {"accepted": "accepted", "denied": "bad_request"},
            "message": "message",
            "url_of_id": "location",
        }
        RESPONSE_MSG_FETCH_ID = {"message": "message", "id": "id"}

    class SubmitJob:
        URL = "https://proteins.plus/api/dogsite_rest"
        QUERY_HEADERS = {
            "Content-type": "application/json",
            "Accept": "application/json",
        }

        RESPONSE_MSG = {"url_of_job": "location"}

        RESPONSE_MSG_FETCH_BINDING_SITES = {
            "result_table": "result_table",
            "pockets_pdb_files": "residues",
            "pockets_ccp4_files": "pockets",
        }

@redo.retriable(attempts=30, sleeptime=1, sleepscale=1.1, max_sleeptime=20)
def _send_request_get_results(
    request_type, 
    keys_list, 
    url, 
    task="Fetching results from DoGSiteScorer API", 
    **kwargs
):
    request_function = getattr(requests, request_type)
    response = request_function(url, **kwargs)
    response.raise_for_status()
    response_values = response.json()
    results=[]
    for key in keys_list:
        try:
            results.append(response_values[key])
        except KeyError:
            raise ValueError(
                f"{task} failed.\n"
                +f"Expected key {key} not found in the response.\n"
                +f"The response message is as follows: {response_values}"
            )
    return results
    
def upload_pdb_file(filepath):
    with open(Path(filepath).with_suffix(".pdb"), "rb") as f:
        url_of_id = _send_request_get_results(
            "post",
            [APIConsts.FileUpload.RESPONSE_MSG["url_of_id"]],
            APIConsts.FileUpload.URL, 
            files={APIConsts.FileUpload.REQUEST_MSG: f}
        )[0]
    
    protein_id = _send_request_get_results(
        "get",
        [APIConsts.FileUpload.RESPONSE_MSG_FETCH_ID["id"]],
        url_of_id
    )[0]
    return protein_id

def submit_job(pdb_id, ligand_id="", chain_id=""):
    url_of_job = _send_request_get_results(
        "post",
        [APIConsts.SubmitJob.RESPONSE_MSG["url_of_job"]],
        APIConsts.SubmitJob.URL, 
        json={
            "dogsite": {
                "pdbCode": pdb_id,
                "analysisDetail": "1",
                "bindingSitePredictionGranularity": "1",
                "ligand": ligand_id,
                "chain": chain_id,
            }
        },
        headers=APIConsts.SubmitJob.QUERY_HEADERS
    )[0]

    (binding_site_data_url, 
     binding_sites_pdb_files_urls, 
     binding_sites_ccp4_files_urls) = _send_request_get_results(
        "get",
        [APIConsts.SubmitJob.RESPONSE_MSG_FETCH_BINDING_SITES["result_table"],
         APIConsts.SubmitJob.RESPONSE_MSG_FETCH_BINDING_SITES["pockets_pdb_files"],
         APIConsts.SubmitJob.RESPONSE_MSG_FETCH_BINDING_SITES["pockets_ccp4_files"]
        ],
        url_of_job)
    
    response = requests.get(binding_site_data_url)
    response.raise_for_status()
    binding_site_data_file = io.StringIO(response.text)
    binding_site_df = pd.read_csv(binding_site_data_file, sep="\t").set_index("name")
    binding_site_df["pdb_file_url"] = binding_sites_pdb_files_urls
    binding_site_df["ccp4_file_url"] = binding_sites_ccp4_files_urls
    return binding_site_df


def save_binding_sites_to_file(binding_site_df, output_path):
    for binding_site in binding_site_df.index:
        for column in ["pdb_file_url", "ccp4_file_url"]:
            response = requests.get(binding_site_df.loc[binding_site, column])
            response.raise_for_status()
            if column == "pdb_file_url":
                response_file_content = response.content
                file_extension = ".pdb"
            else:
                response_file_content = gzip.decompress(response.content)
                file_extension = ".ccp4"

            file_name = binding_site + file_extension
            with open(Path(output_path) / file_name, "wb") as f:
                f.write(response_file_content)
    return


def select_best_pocket(binding_site_df, selection_method, selection_criteria, ascending=False):
    df = binding_site_df

    if selection_method == "sorting":
        sorted_df = df.sort_values(by=selection_criteria, ascending=ascending)
    elif selection_method == "function":
        df["function_score"] = eval(selection_criteria)
        sorted_df = df.sort_values(by="function_score", ascending=ascending)
    else:
        raise ValueError(f"Binding site selection method unknown: {selection_method}")

    selected_pocket_name = sorted_df.iloc[0].name
    return selected_pocket_name


def calculate_pocket_coordinates_from_pocket_pdb_file(filepath):
    with open(Path(filepath).with_suffix(".pdb")) as f:
        pdb_file_text_content = f.read()
    pdb_file_df = pdb.load_pdb_file_as_dataframe(pdb_file_text_content)
    pocket_coordinates_data = pdb_file_df["OTHERS"].loc[5, "entry"]
    coordinates_data_as_list = pocket_coordinates_data.split()
    coordinates = [float(element) for element in coordinates_data_as_list if re.compile(r'\d+(?:\.\d*)').match(element)]
    pocket_coordinates = {
        "center": coordinates[:3],
        "size": [coordinates[-1] * 2 for dim in range(3)],
    }
    return pocket_coordinates


def get_pocket_residues(pocket_pdb_filepath):
    with open(Path(pocket_pdb_filepath).with_suffix(".pdb")) as f:
        pdb_content = f.read()
    atom_info = pdb.load_pdb_file_as_dataframe(pdb_content)["ATOM"]
    atom_info.sort_values("residue_number", inplace=True)
    atom_info.drop_duplicates(subset="residue_number", keep="first", inplace=True)
    atom_info.reset_index(drop=True, inplace=True)
    atom_info.index += 1
    return atom_info[["residue_number", "residue_name"]]
