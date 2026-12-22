# Mtb-MTAP MIC and Target Activity

Predicts whole-cell potency against Mycobacterium tuberculosis and the probability of activity, below a 10 uM cutoff, on eight of its proteins (DNA gyrase, DprE1, DXR, InhA, MptpA, MptpB, PknB and TMPK). Mtb-MTAP blends a multitask graph attention network with random forest or XGBoost models; Ersilia averages the five released folds. Training used about 22000 MIC values and 3300 target labels from ChEMBL, PubChem, BindingDB and the literature. Accuracy falls on new scaffolds and on recent external compounds (R2 0.43). Data for MptpA and DXR are scarce. No prediction was tested in the lab.

This model was incorporated on 2026-12-22.
Last packaged on 2026-12-22.

## Information
### Identifiers
- **Ersilia Identifier:** `eos8iaw`
- **Slug:** `mtb-mic-targets`

### Domain
- **Task:** `Annotation`
- **Subtask:** `Activity prediction`
- **Biomedical Area:** `Tuberculosis`
- **Target Organism:** `Mycobacterium tuberculosis`
- **Tags:** `Antimicrobial activity`, `ChEMBL`

### Input
- **Input:** `Compound`
- **Input Dimension:** `1`

### Output
- **Output Dimension:** `9`
- **Output Consistency:** `Fixed`
- **Interpretation:** Predicted pMIC (-log10 molar) against M. tuberculosis, and probabilities of activity below 10 uM on eight mycobacterial targets.

Below are the **Output Columns** of the model:
| Name | Type | Direction | Description |
|------|------|-----------|-------------|
| pmic | float | high | Predicted whole-cell pMIC (-log10 of the molar MIC) against Mycobacterium tuberculosis |
| dxr_proba | float | high | Probability of activity below 10 uM against M. tuberculosis DXR (1-deoxy-D-xylulose 5-phosphate reductoisomerase) |
| dna_gyrase_proba | float | high | Probability of activity below 10 uM against M. tuberculosis DNA gyrase |
| inha_proba | float | high | Probability of activity below 10 uM against M. tuberculosis InhA (enoyl-ACP reductase) |
| mptpa_proba | float | high | Probability of activity below 10 uM against M. tuberculosis MptpA (protein tyrosine phosphatase A) |
| mptpb_proba | float | high | Probability of activity below 10 uM against M. tuberculosis MptpB (protein tyrosine phosphatase B) |
| pknb_proba | float | high | Probability of activity below 10 uM against M. tuberculosis PknB (serine/threonine protein kinase B) |
| tmpk_proba | float | high | Probability of activity below 10 uM against M. tuberculosis TMPK (thymidylate kinase) |
| dpre1_proba | float | high | Probability of activity below 10 uM against M. tuberculosis DprE1 (decaprenylphosphoryl-beta-D-ribose oxidase) |


### Source and Deployment
- **Source:** `Local`
- **Source Type:** `External`
- **DockerHub**: [https://hub.docker.com/r/ersiliaos/eos8iaw](https://hub.docker.com/r/ersiliaos/eos8iaw)
- **Docker Architecture:** `AMD64`, `ARM64`
- **S3 Storage**: [https://ersilia-models-zipped.s3.eu-central-1.amazonaws.com/eos8iaw.zip](https://ersilia-models-zipped.s3.eu-central-1.amazonaws.com/eos8iaw.zip)
- **Apptainer**: [https://models-sif.s3.eu-north-1.amazonaws.com/eos8iaw_v1.sif](https://models-sif.s3.eu-north-1.amazonaws.com/eos8iaw_v1.sif)

### Resource Consumption
- **Model Size (Mb):** `2170`
- **Environment Size (Mb):** `2193`
- **Image Size (Mb):** `1964.15`

**Computational Performance (seconds):**
- 10 inputs: `30.4`
- 100 inputs: `21.62`
- 10000 inputs: `127.02`

### References
- **Source Code**: [https://github.com/YunTang789/Mtb-MTAP-model-code](https://github.com/YunTang789/Mtb-MTAP-model-code)
- **Publication**: [https://doi.org/10.1021/acs.jcim.6c02906](https://doi.org/10.1021/acs.jcim.6c02906)
- **Publication Type:** `Peer reviewed`
- **Publication Year:** `2026`
- **Ersilia Contributor:** [TiagoJanela](https://github.com/TiagoJanela)

### License
This package is licensed under a [GPL-3.0](https://github.com/ersilia-os/ersilia/blob/master/LICENSE) license. The model contained within this package is licensed under a [None](LICENSE) license.

**Notice**: Ersilia grants access to models _as is_, directly from the original authors, please refer to the original code repository and/or publication if you use the model in your research.


## Use
To use this model locally, you need to have the [Ersilia CLI](https://github.com/ersilia-os/ersilia) installed.
The model can be **fetched** using the following command:
```bash
# fetch model from the Ersilia Model Hub
ersilia fetch eos8iaw
```
Then, you can **serve**, **run** and **close** the model as follows:
```bash
# serve the model
ersilia serve eos8iaw
# generate an example file
ersilia example -n 3 -f my_input.csv
# run the model
ersilia run -i my_input.csv -o my_output.csv
# close the model
ersilia close
```

## About Ersilia
The [Ersilia Open Source Initiative](https://ersilia.io) is a tech non-profit organization fueling sustainable research in the Global South.
Please [cite](https://github.com/ersilia-os/ersilia/blob/master/CITATION.cff) the Ersilia Model Hub if you've found this model to be useful. Always [let us know](https://github.com/ersilia-os/ersilia/issues) if you experience any issues while trying to run it.
If you want to contribute to our mission, consider [donating](https://www.ersilia.io/donate) to Ersilia!
