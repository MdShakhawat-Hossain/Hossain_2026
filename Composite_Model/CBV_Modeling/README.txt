FINAL CBV MODELING — ORIGINAL 72 SESSIONS

1. Keep the original D:\NEACh and D:\CaMKIIa source folders.
2. Put all .m files from this folder together in a MATLAB folder.
3. Open RunFinalCBV.m and set parentFolder and the three switches.
4. Run RunFinalCBV.

rebuildData=true,  runModel=true,  makeFigures=true  : full fresh run
rebuildData=false, runModel=true,  makeFigures=true  : fit using saved input cache
rebuildData=false, runModel=false, makeFigures=true  : figures only
rebuildData=true,  runModel=false, makeFigures=false : rebuild input cache only

The source exports (population means and trial caches) are not regenerated.
rebuildData rebuilds the combined modeling input cache FROM those exports.

Model: original FitCombinedCBVZeroDelay.m, sequential residual,
15-second gamma kernels, zero delay, 15 subset models,
priority CaMKIIa -> NE -> ACh -> Pupil.

Model results:
  D:\CombinedModel\Results\Sequential_K15_residual_ZeroDelay

Figures:
  D:\CombinedModel\Results\Sequential_K15_residual_ZeroDelay\Final_Figures

Main: CaMKIIa+NE and CaMKIIa+Pupil, independent model decompositions.
S1: All 15 model performance comparisons.
S2: One 2x2 figure: NE, ACh, CaMKIIa, Pupil; eight model-colored kernels per predictor.
S3: 3x3 fitting + eight transfers for selected two models.
S4: Four standalone model 3x3 pages.
S5: NE+ACh and NE+ACh+CaMKIIa 3x3 pages.
All15_Prediction_Pages: One 3x3 page per model.
Source_Data: Training and transfer metrics and time courses for all models.

Existing fitting functions are preserved. No QC66 filtering is included.
All lines are solid and all axes are square.

Figure labels use "fitting" rather than "training".
Main kernel panels A and B use identical y-limits.
Prediction legends explicitly say "predicted"; observed traces say "Observed CBV".
