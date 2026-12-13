from pathlib import Path

FROZEN_DATA_FILEPATH = Path(__file__).resolve().parents[1] / "data" / "FrozenData"


class FrozenData:
    def __init__(self, project, is_frozen=True):
        self.pubchem_similarity_search = self._set_pubchem_similarity_search(project, is_frozen)
        self.docking_pdbqt_files = self._set_docking_pdbqt_files(project, is_frozen)

    @property
    def pipeline(self):
        return {
            "pubchem_similarity_search": self.pubchem_similarity_search,
            "docking_pdbqt_files": self.docking_pdbqt_files,
        }

    def _set_pubchem_similarity_search(self, project, is_frozen):
        if is_frozen:
            return FROZEN_DATA_FILEPATH / project / "FrozenPubchemQuery.csv"
        else:
            return None

    def _set_docking_pdbqt_files(self, project, is_frozen):
        if is_frozen:
            return FROZEN_DATA_FILEPATH / project / "DockingPdbqt"
        else:
            return None
