# q-eAON carcinogenicity model

Reference implementation of the minimal three-state **quantitative evolutionary
adverse outcome pathway network (q-eAON)** used in the manuscript:

> Sarigiannis D.A. & Pienta K.J. *Evolutionary adverse outcome pathway networks
> for somatic-selection-based carcinogenicity risk assessment.*

This repository reproduces **Figure 5** and **Supplementary Table 2** (the
illustrative initiation / promotion / mixture / exposure-order worked example).

## Model

States: normal `x0` -> initiated `x1` -> malignant attractor `a`. The initiated-
clone field `phi1(t)` follows the manuscript's Eq. (1):

```
dphi1/dt   = nu01 (1 - phi1) + s1 phi1 (1 - phi1)
Lambda(t)  = N * nu1a * p_est * integral_0^t phi1 dt
P_AO(t)    = 1 - exp(-Lambda(t))
```

A genotoxic **initiator (I)** multiplies the mutational rates `nu01`, `nu1a`; a
non-genotoxic **promoter (P)** raises the selection coefficient `s1` and the
malignant establishment probability `p_est`. The **static AOP/AON** comparator
freezes the selection layer (`s1`, `p_est` at baseline), so only the genotoxic
channel can respond to exposure. Parameters are listed in Supplementary Table 1
and in `qeaon_model.py`.

## Reproduce the results

```bash
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python reproduce.py
```

This writes to `output/`:
- `figure5.png` — (a) `phi1(t)` trajectories; (b) lifetime-risk bars (static vs q-eAON)
- `supplementary_table_2.csv` — the six-scenario lifetime probabilities
- `shapley.txt` — order-independent Shapley apportionment of the mixture

Expected Supplementary Table 2 (lifetime malignant-transformation probability):

| scenario | static AOP/AON | q-eAON |
|----------|---------------:|-------:|
| baseline | 0.4% | 0.4% |
| I        | 4.3% | 4.3% |
| P        | 0.4% | 8.9% |
| I+P      | 4.3% | 64.6% |
| I->P     | 1.7% | 7.9% |
| P->I     | 1.7% | 4.6% |

The Shapley decomposition assigns ~54% of the joint above-background risk to the
non-genotoxic promoter.

## Files
- `qeaon_model.py` — the model (Eq. 1), the six scenarios, and Shapley apportionment
- `reproduce.py` — regenerates Figure 5 and Supplementary Table 2
- `requirements.txt`, `LICENSE` (MIT), `CITATION.cff`

## Archiving / citation
For a citable DOI, create a GitHub Release of this repository and enable Zenodo
archiving (https://zenodo.org). Cite the resulting DOI in the manuscript's
"Code availability" statement.
