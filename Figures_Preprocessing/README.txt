SIGNAL PROCESSING — CONSOLIDATED MANUSCRIPT PACKAGE
=================================================
Extract this directory to the MATLAB code location; keep Helpers with it.
Add only this directory to the MATLAB path (the config adds Helpers first).
Requires MATLAB, Signal Processing Toolbox and Statistics and Machine Learning Toolbox.

RUN
---
Run_Preprocessing_Analyses                 % auto, all six
Run_Preprocessing_Analyses('auto',[5 6])   % selected analyses
Run_Preprocessing_Analyses('cached')       % no raw recording reads
Run_Preprocessing_Analyses('raw')          % rebuild from original MAT sources
Run_Preprocessing_Analyses('figures')      % open saved final FIGs, export PDF/FIG only

The six MainScript_* functions can also be invoked with no argument (auto), or
with O=Preprocessing_Config(); O.mode='cached'; MainScript_...(O).
Edit Preprocessing_Config.m for data paths and output location. Auto imports
existing required cache files from the legacy tree and rebuilds missing inputs
from sources where supported. Invalid caches fail validation rather than silently
changing methodology. Cached mode never rebuilds raw recordings. First clock run
requires original RawData/FiberData because the old clock code did not save a
plot-data cache; use auto or raw for analysis 6 once. Figures mode re-exports saved
FIGs; to change plotting code and regenerate, use cached mode. For fully independent
cached runs after migration, the native arrays must be copied successfully. GFP
native caches and held-out results can occupy substantial disk space. No source
recordings or legacy output files are changed or deleted. The old folder can be
archived manually after verifying the new outputs. Do not delete it before then.

OUTPUT (exactly six analysis folders at the new root)
---------------------------------------------------
D:\SignalProcessing_Analysis_Final\
  PhotobleachingCorrection\       [1] GFP raw/decay correction
  HemodynamicCorrection\         [2] original slow-fast correction and diagnostics
  GFP_FourModel_Comparison\       [3] GFP four-model comparison
  CaMKIIa_FourModel_Comparison\   [4] application to selected GCaMP recordings
  Normalization_Comparison\       [5] percent vs z-score, sleep only
  ClockSynchronization\           [6] initial offset and drift correction

Each has Figures (final PDF and FIG pairs). Caches, result tables and optional
CandidateSearch outputs are inside the corresponding analysis, never additional
analysis folders. SelectedGFP holds original template FIGs and native caches for
analyses 1/2. Source/validation tables are kept alongside their associated data.
Historical slow-fast decomposition requires analysis 1 cache plus model; cached
legacy diagnostic files are imported when regeneration is unavailable. Main
statistical figure from GFP model comparison is omitted, CSVs retained.

FINAL SETTINGS
--------------
1/2: NEACh088 LH, 260720_11_37_45 (stim) and 260720_15_00_48 (sleep).
Original figure-local spike clipping retained (2-s moving median, factor 4),
5-Hz and 0.001-Hz baseline method; matched 0.5-Hz trace display. This is distinct
from the exact saved-decay replay used in analysis 5. The first two analyses
retain the original cached figure templates, native quantitative values and audit
logic; historical reconstruction is not silently identified with saved correction.
3: final four-model version, 0.5-Hz display, same GFP examples and held-out tables.
Raw mode rebuilds native caches, fits and evaluates models. Cached mode uses the
final four-model index/model files, copying the native cache from its saved path
(which may point to the earlier five-model native cache). No obsolete five-model
figures or extra model-comparison scripts included.
4: NEACh077 RH, 260310_12_36_44 stim (15–25 min) and 260310_15_54_27 sleep
(27–37 min). Uses final GFP population coefficients from analysis 3 when present,
otherwise exact bundled coefficients. Cached CaMKIIa coefficients are checked.
5: NEACh013 RH 240205_12_13_18, NEACh088 LH 260720_15_00_48, NEACh077 RH
260310_15_54_27. Exact decay replay audit, no hemodynamic correction, 1-Hz
matched analysis bandwidth, robust display axes for D–I. Original final plots.
6: NEACh077 260310_12_36_44. Saved NI/TDT model, 60-s overlays, final correction
last in Fig1, 30-s holdout validation at 200 Hz. No model refit. New cache stores
only common-grid validation arrays, coarse XCorr and the relevant model scalars.

OPTIONAL CANDIDATE SEARCHES (not called by master)
-------------------------------------------------
CandidateSearch_GFP_Photobleaching
CandidateSearch_GFP_Hemodynamics
CandidateSearch_CaMKIIa_Recordings
CandidateSearch_Autofluorescence_Sleep
CandidateSearch_ClockSynchronization
These retain the original screening criteria and plots, including original
ProcData-based candidate fields (the final normalization analysis uses native
FiberData instead). CaMKIIa/autofluorescence screening now also saves PDF/FIG
pages. Existing candidates remain independent from the fixed final examples.
Optional original decay audit: cfg=SignalProcessing_Config();
SP_ValidateOriginalDecay(cfg,true); % after analyses 1/2; reads source FiberData

NOTES
-----
No MATLAB execution was possible in the authoring environment; code was statically
reviewed against the supplied source ZIP. Check output CSVs, especially failed
source/annotation or reconstruction checks. Saved FIGs are visible when opened;
original helpers may close their figure windows after export to conserve memory.
The first two analysis cache template FIGs are required for their cached replot;
raw mode builds those templates. Figure re-export is intentionally not equivalent
to rerunning numerical analysis. The source roots refer to existing MAT files,
not a new TDT binary conversion or acquisition reprocessing pipeline.
