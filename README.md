# G2DG_MathModel - Quantitative assessment of early and late cell death induced by radiotherapy and temozolomide in grade 2 diffuse gliomas and its clinical relevance

This repository contains the MATLAB code and anonymized clinical data associated with the original publication. This model is designed to analyze the response dynamics of adult-type diffuse gliomas grade 2 (G2DG) to radiotherapy (RT) and temozolomide (TMZ).

## 📌 Main Features

* **Survival Fraction Model for TMZ:** Unlike previous models, TMZ was modeled using a survival fraction approach, which allowed, for the first time, a direct comparison of the tumor damage induced by both RT and TMZ.
* **Clinical Calibration:** Model parameters were estimated using routine Magnetic Resonance Imaging (MRI) data from a large cohort of 68 patients (51 treated with RT and 17 with TMZ).
* **Relevant Findings:** The model mathematically demonstrates why a 1.8 Gy RT fraction has a higher tumor cytotoxicity than a 150-200 mg/m² TMZ dose, and it explains the success of adjuvant TMZ versus the failure of concurrent TMZ based on tumor cell dynamics.

## 📁 Repository Structure

```text
├── LICENSE                        # MIT License
├── README.md                      # This file
├── main.m                         # Main script to reproduce figures
├── functions/                     # ODEs and support functions
│   ├── analyse_minimum.m
│   ├── build_tmz_adjuvant_vector.m
│   ├── build_treatment_vector.m
│   ├── load_data.m
│   ├── load_parameters.m
│   ├── plot_patient.m
│   ├── sistema.m
│   ├── sistema_sinD.m
│   ├── solEDO.m
│   ├── solEDO_Adj.m
│   ├── solEDO_Adj_Con.m
│   ├── solEDO_CatMit.m
│   ├── solEDO_EarlyDeath.m
│   └── solve_patient.m
└── data/                    # Anonymized patient data
    ├── Dataset.csv          # Patient data
    ├── Param_Model.csv      # Model parameters for patient
    ├── Delta_t_A.m          # 'RT+TMZ_C+TMZ_A' vs 'RT+TMZ_C'
    └── Delta_t_B.m          # 'RT+TMZ_C+TMZ_A' vs 'RT+TMZ_A'
```

## ⚙️ System Requirements

To run the code in this repository, you will need:

    MATLAB (Tested on version R2025b)


## 🚀 Usage Instructions

1. Clone the repository:
    Download this repository to your local machine

2. Open in MATLAB:
    Open MATLAB and navigate to the root folder of the cloned repository.

3. Run main simulations:
    Open the main.m script and click Run. This script will automatically load the data from the data/ folder, solve the model for both RT and TMZ cohorts, and save the resulting plots in the figures/ folder.

**Note**: Ensure that the functions/ and data/ folders are added to your MATLAB path when running the main script.

## 📖 How to Cite

If you use this code or the provided clinical data for your own research, please cite our original publication:

@article{Carmona-Moreno2026,
  title={Quantitative assessment of early and late cell death induced by radiotherapy and temozolomide in grade 2 diffuse gliomas and its clinical relevance},
  author={Carmona-Moreno, F. J. and Gallegos, A. and Hernández-Estrada, Raúl A. and Osorio-Chávez, Miguel A. and Ayala-Hernández, Luis E.},
  journal={Bulletin of Mathematical Biology},
  volume={X},
  number={X},
  year={2026},
  publisher={Springer Nature},
  doi={10.XXXX/XXXXX}
}

## 📄 License

This project is licensed under the MIT License - see the LICENSE file for details.
