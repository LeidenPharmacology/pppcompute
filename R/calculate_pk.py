
from qsprpred.models.scikit_learn import SklearnModel
from rdkit import Chem
from rdkit.Chem import Mol
from typing import Callable
import numpy as np
from qsprpred.data.tables.qspr import QSPRDataset
from qsprpred.data.tables.mol import MoleculeTable
import os
import pandas as pd

class MyQSPRModel(SklearnModel):
    """Custom wrapper for SklearnModel to mark molecules with missing descriptor values as invalid"""

    @classmethod
    def cast(cls, obj: SklearnModel) -> "MyQSPRModel":
        """Cast an SklearnModel object to this class."""
        assert isinstance(obj, SklearnModel)
        obj.__class__ = cls
        assert isinstance(obj, cls)
        return obj

    def createPredictionDatasetFromMols(
        self,
        mols: list[str | Mol],
        smiles_standardizer: str | Callable[[str], str] = "chembl",
        n_jobs: int = 1,
        fill_value: float = np.nan,
    ) -> tuple[QSPRDataset, np.ndarray]:
        """Create a `QSPRDataset` instance from a list of SMILES strings.

        Args:
            mols (list[str | Mol]): list of SMILES strings
            smiles_standardizer (str, callable): smiles standardizer to use
            n_jobs (int): number of parallel jobs to use
            fill_value (float): value to fill for missing features

        Returns:
            tuple:
                a tuple containing the `QSPRDataset` instance and a boolean mask
                indicating which molecules failed to be processed
        """
        # make a molecule table first and add the target properties
        if isinstance(mols[0], Mol):
            mols = [Chem.MolToSmiles(mol) for mol in mols]
        dataset = MoleculeTable.fromSMILES(
            f"{self.__class__.__name__}_{hash(self)}",
            mols,
            drop_invalids=False,
            n_jobs=n_jobs,
        )
        for target_property in self.targetProperties:
            target_property.imputer = None
            dataset.addProperty(target_property.name, np.nan)
        # create the dataset and get failed molecules
        dataset = QSPRDataset.fromMolTable(
            dataset,
            self.targetProperties,
            drop_empty=False,
            drop_invalids=False,
            n_jobs=n_jobs,
        )
        dataset.standardizeSmiles(smiles_standardizer, drop_invalid=False)
        failed_mask = dataset.dropInvalids() # returns pd series
        # prepare dataset and return it
        dataset.prepareDataset(
            smiles_standardizer=smiles_standardizer,
            feature_calculators=self.featureCalculators,
            feature_standardizer=self.featureStandardizer,
            feature_fill_value=fill_value,
            shuffle=False,
        )
        features = dataset.getFeatures(
            concat=True, ordered=True, refit_standardizer=False
        )
        # Mask out molecules with nan values in the features
        nan_rows = np.isnan(features).any(axis=1)
        if np.any(nan_rows):
            # print smiles of molecules with nan values
            for mol in dataset.df[dataset.smilesCol].values[nan_rows]:
                print(f"Warning: Some features could not be calculated for: {mol}")
                
        nan_indices = dataset.df.index[nan_rows]
        dataset.df.drop(nan_indices, inplace=True)
        dataset.restoreTrainingData()

        # set indexes in the failed_mask to true where nan_rows is true
        failed_mask.loc[nan_indices] = True

        return dataset, failed_mask.values

def calculate_pk(
    smiles: list[str],
    N_CPU: int = 1,
) -> pd.DataFrame:
    """Calculate pharmacokinetic properties for a list of molecules.

    Args:
        smiles (list[str]): list of SMILES strings
        N_CPU (int): number of parallel jobs to use

    Returns:
        pd.DataFrame: DataFrame containing the calculated properties and applicability domain
    """
    dirname = os.path.abspath(os.path.dirname(__file__))

    FU_model = "SVR_FU_MorganFP_RDkit_B_80_HC_0.99"
    predictor_fu = MyQSPRModel.cast(
        SklearnModel.fromFile(f"{dirname}/models/{FU_model}/{FU_model}_meta.json")
    )
    FU, FU_applicability = predictor_fu.predictMols(
        smiles, use_applicability_domain=True, n_jobs=N_CPU
    )
    
    VDSS_model = "SVR_VDSS_MorganFP_RDkit_B_80_HC_0.99"
    predictor_vdss = MyQSPRModel.cast(
        SklearnModel.fromFile(f"{dirname}/models/{VDSS_model}/{VDSS_model}_meta.json")
    )
    VDSS, VDSS_applicability = predictor_vdss.predictMols(
        smiles, use_applicability_domain=True, n_jobs=N_CPU
    )
    
    CL_model = "SVR_CL_MorganFP_RDkit_B_80_HC_0.95"
    predictor_cl = MyQSPRModel.cast(
        SklearnModel.fromFile(f"{dirname}/models/{CL_model}/{CL_model}_meta.json")
    )
    CL, CL_applicability = predictor_cl.predictMols(
        smiles, use_applicability_domain=True, n_jobs=int(N_CPU)
    )
    

    result = pd.DataFrame({
            "FU": FU.flatten(),
            "FU_applicability": FU_applicability.flatten(),
            "VDSS": VDSS.flatten(),
            "VDSS_applicability": VDSS_applicability.flatten(),
            "CL": CL.flatten(),
            "CL_applicability": CL_applicability.flatten(),
        })
    result.index = smiles
    result = result.round(3)
    result = result.fillna("invalid")
    
    return result
    
    

if __name__ == "__main__":
    # Example usage
    smiles_list = [
        "[H][C@](N)(C[SeH](=O)=O)C(O)=O",
        "CCO",  # Ethanol
        "CC(=O)O",  # Acetic acid
        "C1=CC=CC=C1",  # Benzene
    ]
    scores, applicability = calculate_pk(smiles_list, N_CPU=1)
    print("Scores:", scores)
    print("Applicability Domain:", applicability)