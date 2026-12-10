FINAL CONTROL COMPARISON (biological comparisons only)
Use the same configuration and outputRoot as the completed analysis.
MainScript_ControlComparison('all',cfg) reuses existing caches when present,
regenerates figures and publishes them in outputRoot/FinalComparison.
MainScript_ControlComparison('figures',cfg) requires the existing numerical caches.
MainScript_ControlComparison('finalxcorr',cfg) only revises cross-correlation and
publishes its figures from the completed matched checkpoint.

Legacy Phase folders are retained as working/cache directories for compatibility.
FinalComparison contains descriptive folders, final figures and CSVs; no source
recordings or old results are deleted or modified by the publishing step.
Existing behavior and matched caches are assumed to correspond to the same source
recordings/configuration. Event plot signatures and matched parameter checks are
retained. To change analysis settings, use individual calculation modes explicitly.
Representative figure generation reads saved ProcData. No original preprocessing.

Cross-correlation: Awake/NREM combined full and zoom plots, shared axes, both
weightings; REM and pairwise/control-only figures supplementary. Both extrema and
lags retained; open circles indicate search boundaries, diamonds denote extrema
of population curves, not averages of individual lags. Pooled-window CIs are
 descriptive, not independent-animal inference. Zero-lag R saved but not plotted.
Absolute PSD and magnitude coherence supplementary; normalized PSD archived.
No new formal significance tests or processing-method figures are included.
MATLAB execution not tested in the authoring environment.

Minor final revisions:
  finalstim: only Stim_Percent and Stim_ZScore, republished in final folder.
  finalrepresentatives: all representative figures only.
  finalxcorr: primary +/-10 s extrema plus +/-5 s sensitivity, separate folder.
  finalspectral: saved spectra only; PSD (a.u.) labels and coherence target bands.
  finalminorfixes: finalstim + finalxcorr + finalspectral, no new source processing.
Stim markers retain the nominal 1-s stimulus duration. Taller rectangles in separate
rows use non-sleep colors. cfg.plot.stimMarkerHeight controls vertical height.
Search boundaries are flagged, resolved-lag columns contain NaN at boundaries.
NarrowSearch (+/-5 s) is a sensitivity analysis; +/-10 s is primary.
PSD display units changed only; numbers remain original percentage PSD (%^2/Hz).
Coherence target bands: 0.01-0.03, 0.065-0.135, 0.365-0.435 Hz. At 60 s,
TW=2 full bandwidth is 0.0667 Hz; 0.02-Hz band is exploratory only.
All-window animal means/SEM plotted, counts-matched summaries also saved.
Welch tests only for resolved bands and matched counts >=5 per hemisphere,
with >=2 animals per group; BH across eligible tests. No pooled-event tests.

Absolute peak figures: maximum |R| and the lag at the same sample, for Awake/NREM,
in both animal and pooled-window versions. Signed R is saved in AbsolutePeakR.
Triangles show sign; diamonds mark extrema of population curves; open lag markers
flag boundary hits. AbsolutePeakResolvedLagSec is NaN at search boundaries.
All states including REM are retained in the CSV tables. Run finalxcorr to replot.
