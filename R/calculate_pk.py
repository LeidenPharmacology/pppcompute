"""Script for predicting CL, FU and VDSS values with models from: 
    van den Maagdenberg, et al., Journal of Chemical Information and Modeling. 2025
    DOI: 10.1021/acs.jcim.5c00107
"""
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
    """Custom wrapper for SklearnModel to mark molecules with missing descriptor values as invalid.
       This is the same wrapper as used in https://github.com/CDDLeiden/PK-in-generative-drug-design
       04_DNDD/_drugex_environment.py with two minor changes.
       1. in this wrapper SMILES are converted to non-isomeric SMILES. This was not
       necessary in the DrugEx environment, as DrugEx does not use isomeric SMILES.
       2. log statement for nan values in descriptors was converted to a print statement.
       These changes are indicated with `NOTE` below.
       
       Also there is a known issue with this model that if all molecules passed to 
       predictMols result in NaN values in the features, a ValueError will be thrown.
    """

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
        # NOTE: isomeric SMILES are not used here, as the model was not trained on
        # isomeric SMILES.
        mols = [Chem.MolToSmiles(Chem.MolFromSmiles(mol), isomericSmiles=False) for mol in mols]   
        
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
                # NOTE: print instead of log message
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
    # Back-transform FU to the original scale
    FU = [fu**2 if not pd.isna(fu) else None for fu in FU.flatten()]
    
    VDSS_model = "SVR_VDSS_MorganFP_RDkit_B_80_HC_0.99"
    predictor_vdss = MyQSPRModel.cast(
        SklearnModel.fromFile(f"{dirname}/models/{VDSS_model}/{VDSS_model}_meta.json")
    )
    VDSS, VDSS_applicability = predictor_vdss.predictMols(
        smiles, use_applicability_domain=True, n_jobs=N_CPU
    )
    # Back-transform VDSS to the original
    VDSS = [10 ** vdss if not pd.isna(vdss) else None for vdss in VDSS.flatten()]
    
    CL_model = "SVR_CL_MorganFP_RDkit_B_80_HC_0.95"
    predictor_cl = MyQSPRModel.cast(
        SklearnModel.fromFile(f"{dirname}/models/{CL_model}/{CL_model}_meta.json")
    )
    CL, CL_applicability = predictor_cl.predictMols(
        smiles, use_applicability_domain=True, n_jobs=int(N_CPU)
    )
    # Back-transform CL to the original scale
    CL = [10 ** cl if not pd.isna(cl) else None for cl in CL.flatten()]
    

    result = pd.DataFrame({
            "FU": FU,
            "FU_applicability": FU_applicability.flatten(),
            "VDSS": VDSS,
            "VDSS_applicability": VDSS_applicability.flatten(),
            "CL": CL,
            "CL_applicability": CL_applicability.flatten(),
        })
    result.index = smiles
    result = result.round(3)

    return result
    
    

if __name__ == "__main__":
    # Example usage
    smiles_list = [
        "[H][C@](N)(C[SeH](=O)=O)C(O)=O", # gives missing descriptor value
        "CCO",  # Ethanol
        "CC(=O)O",  # Acetic acid
        "C1=CC=CC=C1",  # Benzene
    ]
    print(calculate_pk(smiles_list, N_CPU=1))