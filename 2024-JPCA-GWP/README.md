# GWP-project

* Website for predicting GWP and AL :point_right: [click](https://gwp-web-mtap-pnu.streamlit.app/)        
* Prof. Chung: drygchung@gmail.com             
  Yang Changwon: sht_ycw79@pusan.ac.kr (DFT)                  
  Guobin Zhao: sxmzhaogb@gmail.com (machine learning)           
  Kim, Haewon: haewon0673@naver.com (make figure,machine learning, DFT)                     
* cite as: G. Zhao, H. Kim, C. Ynag, Y. G. Chung. Leveraging Machine Learning to Predict the Atmospheric Lifetime and the Global Warming Potential (GWP) of SF6 Replacement Gases. DOI: 10.1021/acs.jpca.3c07339 :point_right: [click](https://pubs.acs.org/doi/10.1021/acs.jpca.3c07339)                                    

### Machine learning                          
:star: trainer: codes, notebook, dataset, models used for machine learning training                                             
:star: predicter: codes, notebook, example dataset, models used for predicting                                              
:star: pre-trainer: codes, notebook, dataset for pretarin and get top 10 features from 214 features (211 from RDKit,3 from DFT)                                 
:star: final-predicter: codes, notebook, example dataset, models used for predicting  using final best models.                                         

download from [zenodo](https://zenodo.org/records/10799634)                        

**Group:**   [Molecular Thermodynamics & Advance Processes Laboratory](https://sites.google.com/view/mtap-lab/home?authuser=0)                                 

### Notes on the deposited files (January 2027)

1. **Feature selection.** The scripts in `pre-trainer/` select the top 10 descriptors for each model. They use a random 80/20 split of all 196 entries (`random_state=1220`). The scripts in `tuning-trainer/` and `trainer/` train the final models on a different 80/20 split (`split_*.txt`, in which the training set is selected for diversity). As a result, about 81% of the molecules in each final test set are also in the training part of the feature-selection split.
2. **Loss history.** In `tuning-trainer/mlp_GWP.xlsx`, the sheet `loss_his` has five columns (`fold0` to `fold4`) that contain the same 620 values. The script version that wrote this sheet is not in this repository. The sheet `loss` gives the training loss and the validation loss of each fold.
3. **Duplicate entries.** `ipcc_dataset.csv` contains two molecules twice (zero-based data rows 21 and 22, and rows 112 and 113). The two SMILES strings of each pair differ only by trailing non-breaking spaces. Rows 21 and 22 have different GWP values. The 196 entries are 194 unique molecules.
