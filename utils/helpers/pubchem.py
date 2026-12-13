from urllib.parse import quote
import time
from enum import Enum

import requests
import redo


class APIConsts:
    class URLs:
        PROLOG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/"

        class Inputs(Enum):
            CID = "compound/cid/"
            NAME = "compound/name/"
            SMILES = "compound/smiles/"
            INCHI = "compound/inchi/"
            INCHIKEY = "compound/inchikey/"
            SIMILARITY_FROM_SMILES = "compound/similarity/smiles/"
            SIMILARITY_RESULTS = "compound/listkey/"

        class Operations(Enum):
            GET_CID = "/cids/"
            GET_NAME = "/property/title/"
            GET_SMILES = "/property/CanonicalSMILES/"
            GET_INCHI = "/property/InChI/"
            GET_INCHIKEY = "/property/InChIKey/"
            GET_IUPAC_NAME = "/property/IUPACName/"
            GET_DESCRIPTION = "/description/"
            GET_RECORD = "/record/"

        class Outputs(Enum):
            TXT = "TXT"
            JSON = "JSON"
            PNG = "PNG"
            CSV = "CSV"
            SDF = "SDF"
            XML = "XML"

    class ResponseMsgs:
        class SimilaritySearch(Enum):
            JOBKEY_KEY1 = "Waiting"
            JOBKEY_KEY2 = "ListKey"
            RESULT_KEY1 = "PropertyTable"
            RESULT_KEY2 = "Properties"

        class GetRecords(Enum):
            RESPONSE_KEY = "PC_Compounds"

        class GetDescription(Enum):
            RESPONSE_KEY1 = "InformationList"
            RESPONSE_KEY2 = "Information"
            TITLE_KEY = "Title"
            CID_KEY = "CID"
            DESCRIPTION_KEY = "Description"
            DESCRIPTION_SOURCE_NAME_KEY = "DescriptionSourceName"
            DESCRIPTION_SOURCE_URL = "DescriptionURL"
            

@redo.retriable(attempts=20, sleeptime=30)
def send_request(partial_url, response_type="txt", optional_params=""):
    full_url = (
        APIConsts.URLs.PROLOG
        + partial_url
        + getattr(APIConsts.URLs.Outputs, response_type.upper()).value
        + f"?{optional_params}"
    )
    response = requests.get(full_url)
    response.raise_for_status()
    if response_type == "txt":
        response_data = response.text
    elif response_type == "json":
        response_data = response.json()
    else:
        response_data = response.content
    return response_data


def convert_compound_identifier(
    input_id_type, input_id_value, output_id_type, output_data_type="txt"
):
    if isinstance(input_id_value, list):
        if input_id_type == "cid":
            input_id_value = ",".join(map(str, input_id_value))
        else:
            raise ValueError("Only CIDs can be entered as a list.")
    else:
        escaped_input_id_value = quote(str(input_id_value)).replace("/", ".")

    url = (
        getattr(APIConsts.URLs.Inputs, input_id_type.upper()).value
        + str(escaped_input_id_value)
        + getattr(APIConsts.URLs.Operations, f"GET_{output_id_type}".upper()).value
    )
    response_data = send_request(url, output_data_type)

    if isinstance(input_id_value, list):
        response_data = response_data.strip().split("\n")
    else:
        response_data = response_data.strip()
    return response_data


def get_compound_record(input_id_type, input_id_value, output_data_type="json"):
    escaped_input_id_value = quote(input_id_value).replace("/", ".")
    url = (
        getattr(APIConsts.URLs.Inputs, input_id_type.upper()).value
        + str(escaped_input_id_value)
        + getattr(APIConsts.URLs.Operations, "GET_RECORD").value
    )
    response_data = send_request(url, output_data_type)[
        APIConsts.ResponseMsgs.GetRecords.RESPONSE_KEY.value
    ][0]

    return response_data


def get_description_from_smiles(smiles, output_data_type="json", printout=False):
    escaped_smiles = quote(smiles).replace("/", ".")
    url = (
        APIConsts.URLs.Inputs.SMILES.value
        + escaped_smiles
        + APIConsts.URLs.Operations.GET_DESCRIPTION.value
    )
    response_data = send_request(url, output_data_type)[
        APIConsts.ResponseMsgs.GetDescription.RESPONSE_KEY1.value
    ][APIConsts.ResponseMsgs.GetDescription.RESPONSE_KEY2.value]

    if printout:
        print(
            f"Name: {response_data[0][APIConsts.ResponseMsgs.GetDescription.TITLE_KEY.value]}\n"
            f"CID: {response_data[0][APIConsts.ResponseMsgs.GetDescription.CID_KEY.value]}\n"
        )
        if len(response_data) == 1:
            print("No description available.")
        else:
            for entry in response_data[1:]:
                print(
                    f"{entry[APIConsts.ResponseMsgs.GetDescription.DESCRIPTION_KEY.value]}\n"
                    f"Source: {entry[APIConsts.ResponseMsgs.GetDescription.DESCRIPTION_SOURCE_NAME_KEY.value]}, {entry[APIConsts.ResponseMsgs.GetDescription.DESCRIPTION_SOURCE_URL.value]}\n\n"
                )
    else:
        return response_data


def similarity_search(
    smiles,
    min_similarity=80,
    max_num_results=100,
    output_data_type="json",
    max_num_attempts=30,
):
    escaped_smiles = quote(smiles).replace("/", ".")
    url = APIConsts.URLs.Inputs.SIMILARITY_FROM_SMILES.value + escaped_smiles + "/"
    response_data = send_request(
        url,
        output_data_type,
        f"Threshold={min_similarity}&MaxRecords={max_num_results}",
    )
    job_key = response_data[APIConsts.ResponseMsgs.SimilaritySearch.JOBKEY_KEY1.value][
        APIConsts.ResponseMsgs.SimilaritySearch.JOBKEY_KEY2.value
    ]

    url = (
        APIConsts.URLs.Inputs.SIMILARITY_RESULTS.value
        + job_key
        + APIConsts.URLs.Operations.GET_SMILES.value
    )

    num_attempts = 0
    while num_attempts < max_num_attempts:
        response_data = send_request(url, output_data_type)
        if APIConsts.ResponseMsgs.SimilaritySearch.RESULT_KEY1.value in response_data:
            similar_compounds = response_data[
                APIConsts.ResponseMsgs.SimilaritySearch.RESULT_KEY1.value
            ][APIConsts.ResponseMsgs.SimilaritySearch.RESULT_KEY2.value]
            break
        time.sleep(30)
        num_attempts += 1
    else:
        raise ValueError(f"Could not find matches in the response URL: {url}")

    return similar_compounds
