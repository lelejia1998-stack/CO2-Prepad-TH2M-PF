# CO2-Prepad-TH2M-PF

Non-isothermal two-phase $\mathrm{CO_2}$–water thermo-hydro-mechanical phase-field fracturing (TH²M-PF) MATLAB codebase and numerical results for **$\mathrm{CO_2}$ pre-pad hydraulic fracturing** in tight/naturally fractured reservoirs.

## Key Features
- **Coupled Non-Isothermal Two-Phase TH²M-PF Formulation**: Spectral-split AT2 phase-field mechanics coupled with two-phase Darcy flow ($\mathrm{CO_2}$ + water, Span–Wagner/table EOS for $\rho_{\mathrm{CO_2}}(p,T)$ and $\mu_{\mathrm{CO_2}}(p,T)$), SUPG thermal energy transport, and anisotropic fracture permeability.
- **Fracture–Matrix Dual Capillary Contrast & Hysteresis (`DualCap-Hyst`)**: Distinguishes intact tight matrix ($p_{b,m}$) from open hydraulic fractures ($p_{b,f}$) and unpropped natural micro-fractures ($p_{b,\mathrm{NF}}$) with Brooks–Corey drainage–imbibition hysteresis and Land trapping.
- **Standalone Multi-Attribute Natural Fracture Module (`paper1_TH2M_PF/NF_model/`)**: 1/2-symmetric 45° inclined natural fracture model coupling Hansen–Dörr flat-top effective toughness compensation ($G_{c,\mathrm{NF}}$), cubic-law anisotropic tangential permeability ($k_{\mathrm{NF}}$), Young–Laplace capillary entry pressure ($p_{b,\mathrm{NF}}$), and CVFE nodal mass lumping for oscillation-free saturation fronts.

## Repository Structure
- `paper1_TH2M_PF/` — Main SCI manuscript code, verified analytical benchmarks (McWhorter 1D & KGD toughness-dominated), 3-model comparison, two-stage pre-pad parametric sensitivities ($t_{\mathrm{sw}}, Q_{\mathrm{CO_2}}, \Delta T, C_L$), multi-physics decoupling, figures, `.mat` datasets, and Chinese manuscript draft (`manuscript_zh.md`).
  - `paper1_TH2M_PF/NF_model/` — Standalone natural fracture solver (`TH2M_solver_NF.m`), 1/2-symmetric graded mesh (`mesh_graded_half_NF.m`), 4-case 45° NF process & model comparison scripts (`run_NF_half45_batchA.m`, `run_NF_half45_batchB.m`, `plot_NF_half45_compare.m`), and publication figures (`fig_NF_half45_curves.png`, `fig_NF_half45_contours.png`).
- `stage1/` – `stage4/` — Stepwise solver development and validation stages (mechanics, single-phase HM, two-phase TH²M, pre-pad prototype).
- `exp_BC_vs_Hyst/` — Brooks–Corey vs. Land capillary hysteresis constitutive tests.
- `CO2前置压裂汇报.pptx` — Project progress presentation slides.

## Requirements
- MATLAB (tested on MATLAB R2026a / R2023b+; standard base MATLAB, no extra toolboxes required).
