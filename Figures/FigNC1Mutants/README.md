# FigNC1Mutants: workflow for the data (mirrors Fig7sMutants)

NC1 mutants = a fraction of NC1 ends cannot bond. "Fraction" in folder names is the fraction of **mutated (inert)** ends, as in Fig7sMutants:
simulation `frac` 0.44 (ends that CAN bond) -> `Fraction0.56`; `frac` 0.25 -> `Fraction0.75`.

## 1. Cluster: Gaussian-spread images of the inert NC1 ends
Files live in `GaussianSpread_Analysis/` (copy `NC1_GaussianImages.py`, `GaussianNC1.sh`, `NC1_CollectData.py` into `NC1Perturbations/`).

    ./GaussianNC1.sh                         # images -> <run folder>/GaussianNC1_inert/*.tif  (equilibrated + stretched runs)
    python NC1_CollectData.py --seeds 1 2 3 --fracs 0.25 0.44

`NC1_GaussianImages.py` defaults: sigma 3.5, 2 px per length unit (so AFT's 54 px window = same physical size as for the 7s images), vmax = auto (1.8 x mean intensity).
`NC1_CollectData.py` writes `FigNC1Mutants_Data/` in the Fig7sMutants/Data layout:

    <Equilibration|XStretch85>_Fraction<0.56|0.75>/
        thermo_seed<k>.dat          MolAlignrun_seed<k>.txt          Images_seed<k>/*.tif

Copy it here:

    rsync -av <cluster>:.../NC1Perturbations/FigNC1Mutants_Data/ Data/

## 2. Laptop: AFT (MATLAB), same parameters as the 7s mutants
Window 54 px, overlap 50 %, neighbourhood radius 4, no masks/filters, no figures.
In MATLAB, from `AFT-Alignment_by_Fourier_Transform-master/MATLAB_implementation`:

    run_AFT_NC1_Data        % edit dataDir at the top if needed

This needs no toolboxes (the `fspecial` / `im2double` / `nanmean` calls were replaced; originals are in `ORIGINAL_before_toolbox_patch/`).
It writes `Data/<condition>/median_order_parameterWtNames_54_4_seed<k>.csv` (columns `file_name, median_order_parameter`).

## 3. Plots
Adapt `../Fig7sMutants/Alignment.ipynb` (AFT order parameter vs time), `Mechanics7S.ipynb` (stress and molecule alignment) to these folders.
Differences to remember: the stretch restarts from step **2325000** (7s runs: 2635000), strain is **0.85** (7s: 1.0), stretch dumps every 101000 steps, equilibration dumps every 31000.

### Notebooks (all fractions found in `FigNC1Mutants_Data/` are plotted: 0.10, 0.20, 0.56, 0.75)
* `Mechanics_NC1.ipynb` (stress, molecule alignment), `Alignment_NC1.ipynb` (AFT order parameter): time is relative to the start of the stretch, which is **detected automatically per frac and seed** from the first thermo step of the stretch run (the restart multiple of 155000 just below it; `stretch_start_seed<k>.txt` overrides). Equilibration data after that step is dropped. Seeds missing a required file are skipped with a message.
* `Connectivity_NC1_vs_7s.ipynb`: NC1 mutants, corrected 7s mutants and (optionally) the old 7s runs from `Connectivity/Old7s/`. Summary numbers use the last 1e6 steps before the end of the usable equilibration of each run; runs shorter than 1.5e6 steps are listed and left out.

### All-NC1-tagged AFT (second readout)
Tagging only the mutated ends is too sparse at low mutated fractions (10 % = ~1,570 points: no AFT rise even though the molecules align). Tagging all NC1 ends gives a clear rise (pooled, 10 % mutated: 0.10 -> 0.29). Cropping the images to the old 164 x 164 field of view does not help (it lowers the OP), so full images are used.

    # cluster, from NC1Perturbations/ (images only; RUNS default 0.25:1,2,3 0.44:3,5,8 0.80:1,4,6 0.90:1,2,6)
    MODES=nc1 ./GaussianNC1.sh
    python NC1_CollectData.py --runs 0.25:1,2,3 0.44:3,5,8 0.80:1,4,6 0.90:1,2,6 --mode nc1      # -> FigNC1Mutants_Data/<cond>/Images_nc1_seed<k>/
    # laptop: copy FigNC1Mutants_Data/ here, then in MATLAB:  run_AFT_NC1_Data   (writes ..._54_4_nc1_seed<k>.csv)

`Alignment_NC1.ipynb` then makes both plots: `NC1MutantAFT_OPVsTime` (mutated ends only) and `NC1MutantAFT_OPVsTime_AllNC1Tagged`.
