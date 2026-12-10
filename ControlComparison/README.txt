CONTROL COMPARISON — PHASE 3 (time-domain figures)
=================================================
MATLAB: Statistics and Machine Learning Toolbox, Signal Processing Toolbox.
Existing project dependencies: ConvertDate_FP, GetFileInfo_FP, original
AnalyzeEventFeatures_GRABNE_SingleBaseline.m (only for missing feature calculations),
and the existing dependencies of the Phase 2 transition calculator.
No changes are made to original recordings or original saved analysis files.

RUN
  cfg = ControlComparison_Config();
  MainScript_ControlComparison('phase2replot',cfg);  % reuse current plot cache
  MainScript_ControlComparison('behavior',cfg);      % read/reuse features
  MainScript_ControlComparison('representatives',cfg);
  MainScript_ControlComparison('behaviorreplot',cfg); % only read EventMeans.csv
  MainScript_ControlComparison('phase3',cfg);        % behavior + representatives

Use 'phase2figures' only if pooled event plot cache is missing; 'phase2calculate'
and 'phase2' are retained for reproducibility. Prior inventory/QC/test files are
not included in this active package. Keep the old ZIP and candidate CSV privately.

BEHAVIORAL MEAN
Reads AnalysisResults.(animal).EventFeatures or full CaMKIIa BlockResults.
Uses existing BoutBL.GFP.P_NE/P_ACh.mean (alias of SingleBaseline in supplied
calculator). Existing values are reused only if saved parameters, baseline
metadata and row counts permit it. Search locations include root AnalysisResults.mat,
animal CombinedImaging/AnalysisResults.mat and CaMKIIa_Analysis/features_full.mat.
If your MAT file is elsewhere, use cfg.featureFiles.<cohort> = 'full path'.
Missing conditions can be generated via the original manuscript feature calculator
with saveToDisk=false and condition flags (REM also requires NREM baseline).
Set cfg.calculateMissingBehavior=false to inspect saved features without computing.
Missing-feature results are cached in the new output folder. Missing or incompatible
features are recorded in Issues.csv rather than silently replaced with other metrics.

Features: Rest [-7 -3], Whisk/Movement [0 5] with durations 2–5 s,
StimContra [0 3], NREM 15 s ending 5 s before episode end. REM uses original
LH early (5–20 s) and RH late (last 15 s excluding last 5 s), including CaMKIIa/GFP
by default to maximize reuse. To use the same REM window for both calcium/GFP
hemispheres, select cfg.behaviorREMPolicy='late' or 'early' (requires corresponding
feature calculation). Existing ACh/NE-specific REM windows remain unchanged.
Z-score means are obtained by dividing each compatible single-baseline percentage
mean by that feature row's saved daily SD, avoiding the previous sleep z-score
unit inconsistency. Each dot and SEM are animal-level; included bilateral means
are averaged with equal hemisphere weighting within animal. Paired vs Rest tests
use BH-FDR within sensor, separate from Welch sensor-control tests (BH per mode).
The wide grouped plot shows only actual significant adjacent sensor-control
comparisons. All statistical values and paired tests are in GroupStats.csv.
Whole recordings containing opto stimulation, or unknown stimulus metadata, are
excluded as in Phase 2. No CBV or pupil behavioral plots.

REPRESENTATIVE SELECTION
The eight final selections are already in ControlComparison_Config.m.
Run MainScript_ControlComparison('representatives',cfg) without editing them.
Window length: 600 seconds (10 minutes). Both simultaneous channels for NEACh
and NEAChM; LH only for the selected CaMKIIa and GFP examples. This does not
change population-analysis hemisphere inclusion.
Expected pages: Stim_Percent, Sleep_Percent, Stim_ZScore, Sleep_ZScore.
Raw pages are not enabled until independent native-clock windows and paths
are supplied. Check Issues.csv if any selected recording is unavailable.

Processed P and Z are stored ProcData values; same window and display filter
(1 Hz by default, off via cfg.exampleLowpassHz=0). No new baseline normalization.
Sleep and sensory markings are only applied to the processed time axis.

RAW NATIVE CLOCK
  cfg.rawExamples = {
      'NEACh','NEACh009','ACTUAL_PROCESSED_FILE_ID',2,'Both','Stim', ...
          'D:\ACTUAL_PATH\ACTUAL_FIBERDATA.mat';
      % Add each cohort/context with independently selected RAW start minute.
  };
The raw MAT file must contain FiberData.RawData.Raw_LH, Raw_RH (samples x channels)
and FiberData.params.DataFs. Column 2 (F465) is displayed by default. It is not
re-z-scored, filtered or transformed. Within simultaneous bilateral recordings,
raw channels use identical native sample indices and timestamps, including the
union of extrema indices if display reduction is enabled (Inf disables reduction).
The processed file ID links recording identity for eligibility only. The user
must provide the correct corresponding FiberData file; no timing mapping is
assumed. Raw windows are not aligned to percent/Z and have no processed-clock
sleep/stim marks; 'Stim'/'Sleep' is the selected recording context, not proof of
state or stimulus timing within that raw window. No alignment sidecar required.
All output pages are US Letter portrait. Wide behavioral and representative
plots are intentionally not square. Phase 2 retains square axes. All lines solid.

OUTPUT: D:\ControlComparison_Analysis\Phase3\Behavior and Representatives.
Original Phase 2 caches are reused; Phase 2 replot uses the final olive/teal/slate
palette and exact Figure 4 sleep-state RGB values. Cross-correlation and spectra
are intentionally not included in Phase 3. This package was statically reviewed,
not run on the experimental MATLAB data. Verify Issues.csv and representative
selections, feature reuse, native file field names, and final rendered PDFs.

DAILY SCREENING (new)
  MainScript_ControlComparison('screening',cfg);
One US Letter portrait page per animal/date with up to four independent file blocks; no concatenation. Each block has native processed file minutes, separate RH/LH percent traces, manual sleep and sensory marks. No additional filtering or normalization. Files containing opto are flagged for screening only, not used in final representative selection. Default cohorts NEACh and NEAChM; set cfg.screeningCohorts to include CaMKIIa/GFP if desired. Output Phase3/DailyScreening/<cohort>/<animal>.
  MainScript_ControlComparison('behaviorreplot',cfg);
Reuses cached behavioral statistics; removes xlabel and CSV note, colors tick labels using original behavior palette.

SPECTRAL ADD-ON (Phase4/Spectral)
Run MainScript_ControlComparison('spectral',cfg) with Chronux on MATLAB path.
Run 'spectralreplot' to reuse AnimalSpectra.mat. Source recordings read only.
This is a new implementation, not an exact reproduction of the unavailable
legacy CalculateSpectral_CaMKIIa source. Rest uses strict 10-s quiet awake
ProcData windows, zero whisk/force flags, and >10-s distance from sensory
onsets; disable cfg.spectral.includeRest if legacy RestData is required.
NREM/REM use first 30/60 s of complete scored bouts within a file. Long
windows are nonoverlapping 900 s; All is nonstim, Stim contains sensory
onsets, Alert >=720 s awake, Asleep >=480 s sleep; latter two are nonstim.
Spectra use Chronux positive-frequency convention, constant detrend, no
additional filtering. Coherence magnitude from averaged complex cross and
autospectra per hemisphere, then equal hemisphere and animal weighting.
Z PSD uses stored ProcData Z, not daily-baseline event Z. Z availability
may differ; SegmentCounts records both counts. No phase or lag interpretation.
Original and reduced tapers share identical P/CBV segment selection. Bands
are reported only when nominal full bandwidth <= band width and >=2 bins.
Band plots are descriptive, animal mean +/- SEM; log10 PSD values plotted.
No inferential tests or spectrograms included in this module. No MATLAB
runtime available for testing; verify Issues.csv and counts before use.

BEHAVIOR-MATCHED AVAILABILITY (new, independent of spectral cache)
Run MainScript_ControlComparison('availability',cfg).
No PSD/coherence calculation. Candidate windows are nonoverlapping within
an uninterrupted state run and duration, starting at the first eligible 5-s
bin; different durations are independent alternatives, not independent data.
Sensory guard: 10 s before onset to 10 s after nominal 1-s stimulus.
QuietAwake requires both observed binary behavior signals inactive throughout.
Awake is 100% manually scored awake, with continuous whisk/movement fractions
reported separately; missing behavior is NaN, not quiet. Occupancy is fraction
of 30-Hz samples >0.5; values outside [0,1] are treated as unknown.
Confirmed opto, missing opto metadata and missing sensory metadata are separately
reported and excluded pending verification. No fluorescence amplitude selection.
CandidateSegments.csv records finite signal availability, not spectral validity.
GroupCoverage.csv counts animals and distinct animal/file/start windows; bilateral
windows are counted once for each sensor, not twice. Hemisphere counts separately
reported. AwakeOccupancyCoverage.csv is a joint whisk/movement bin inventory, not
final matched sampling. FileAudit.csv records data and metadata coverage.
Existing spectral outputs are not overwritten.

BEHAVIOR OCCUPANCY REFRESH (recommended after original availability run)
  cfg = ControlComparison_Config();
  MainScript_ControlComparison('availabilityrefresh',cfg);
Reads original Phase4/SegmentAvailability/Availability.mat, reloads eligible
ProcData files, keeps original Awake/NREM/REM candidate windows and spectral
availability flags, refreshes occupancy and independently tiles quiet-awake
runs. Outputs to Phase4/SegmentAvailability_Refreshed, leaving original intact.
Assumes sample 1 of binary behavior vectors corresponds to processed sample 1,
consistent with supplied legacy event/transition indexing. Up to two endpoint
samples may be missing; incomplete 5-s bins and nonfinite/out-of-range bins
remain unknown. No padding, interpolation, shifting or clock reconstruction.
If raw preprocessing has changed, rebuild availability instead of refreshing.
The full 'availability' mode also uses the corrected occupancy helper.
Review BehaviorClockAudit.csv, CommonAwakeStrata.csv, AwakeMatchingByAnimal.csv,
GroupCoverage.csv, AwakeOccupancyCoverage.csv and CandidateSegments.csv.
Common strata are an availability diagnostic only, not a finalized matched
sample. Counts for a given duration are unique animal/file/time windows;
occupancy bins are lower-inclusive upper-exclusive except 100% is included.
No PSD/coherence calculations are triggered by the refresh.

BEHAVIOR-MATCHED 60-SECOND ANALYSIS
Run MainScript_ControlComparison('matched',cfg). Requires refreshed CandidateSegments.csv,
Chronux and Signal Processing Toolbox. Run 'matchedreplot' to regenerate plots from cache.
No source recordings or old caches are overwritten. Output Phase4/Matched60s.
Awake: 100% manual awake, whisk [1,5)%, movement [0,1)%; NREM: 100% NREM.
Uses cached exact windows, rechecks states, stim guard and awake occupancy. All available
valid PSD windows, even without CBV. Stored Z only for supplemental PSD. Coherence uses
percentage fluorescence and ipsilateral CBV; averaged complex cross/auto spectra before
magnitude coherence, not mean segment coherence or squared coherence. Equal hemisphere
means within animal, then equal animal means, SEM. Matched count sensitivity repeats
100 draws, fixed seed, with full-cohort minimum and separate five-window subset. The
NREM full-cohort minimum of one window is a bias diagnostic, not robust inference.
XCorr: SG order 3 frame 31 on both signals and on correlation output, constant mean
removal, xcorr(fluorescence,CBV,30*Fs,'coeff'), negative lag means fluorescence leads CBV.
Peak extrema within +/-5 seconds on animal-averaged curve; sign-preserving absolute peak
and zero lag also saved. No significance claims; all plots descriptive. Correlation
normalization uses full segment energy, not lag-specific overlap. Broad bands are means
of PSD density or magnitude coherence (not integrated power). Shared edges assigned once.
Primary TW=2 K=3; sensitivity [1.5 2] and [3 5]. PSD log plots omit SEM intervals crossing
zero. No SEM for n=1. MATLAB execution not tested by developer of this package.

FIX: Matched coherence sensitivity uses an empty typed hemisphere structure.
Window-level checkpoint is saved before aggregation. If a later error occurs,
run matchedresume to reuse it; settings and selected inventory must match.
Only resume if the underlying recordings are unchanged. The earlier version
did not save this checkpoint, so its failed run must be recalculated.

XCORR REVISION: MainScript_ControlComparison('xcorrrevision',cfg)
Reads MatchedWindowCheckpoint.mat only. Outputs Phase4/Matched60s/XCorr_Revised.
Animal mean +/- SEM and pooled hemisphere-window mean +/- pointwise Student t 95% CI.
Pooled CIs are descriptive, ignore within-animal dependence; no event-level hypothesis tests.
Extrema calculated per animal averaged curve or per individual hemisphere-window respectively.
All lag metrics saved; only max/min R plotted. Shared curve limits across versions.
Requires Statistics and Machine Learning Toolbox for tinv. No PSD/coherence or recording reread.

FINAL MATCHED SPECTRAL / CROSS-CORRELATION ANALYSIS
Run MainScript_ControlComparison('matchedfinal',cfg).
Output: Phase4/Matched60s_Final (previous Matched60s is unchanged).
Exact refreshed candidate windows: matched awake 60 s (1 <= whisking % < 5,
0 <= movement % < 1), continuous NREM 60 s, continuous REM 60 s.
Expected candidate hemisphere-windows: 1627 awake, 694 NREM, 249 REM.
GFP REM: two animals, 10 unique recording windows, 11 hemisphere-windows.
Actual counts are written after signal validation. No animal is excluded solely
because REM coverage is incomplete. Full-cohort coherence sensitivity refers to
all available animals/hemispheres in that state, not necessarily all 17 animals.
Old checkpoint reused only if exact configuration and awake/NREM inventory match;
assumes underlying recordings unchanged. Otherwise computes all selected windows.
matchedfinalresume resumes from new checkpoint; matchedfinalreplot reads saved
population results and window checkpoint, without opening source recordings.
Primary PSD: absolute percent^2/Hz and animal-normalized PSD (1/Hz).
Normalization integrates from 0.05 Hz to last FFT frequency <= 1 Hz, with linear
interpolation at lower/band boundaries. Relative band powers sum to one over
that analyzed range with no extrapolation beyond last measured FFT frequency.
Magnitude coherence unchanged; count matching and taper sensitivity diagnostic.
Animal xcorr mean +/- SEM, pooled hemisphere-window mean +/- pointwise t 95% CI.
Pooled windows not independent animals; descriptive only, no significance tests.
Only maximum/minimum R plots; all lag and peak measurements saved numerically.
All new plots use shared scales across comparable states; xcorr trace scale shared
across both averaging versions. Previous outputs and source files not overwritten.

FINAL MANUSCRIPT REVISION
NE/ACh simultaneous stimulation example: NEAChGi002, 231018_13_55_01,
processed minutes 4–14 (previously 15–25). Stim_EventAudit.csv lists source
channel and hemisphere-relative stimulus labels for every onset in the window.
Primary manuscript xcorr extrema search is +/-10 s; original +/-5 s sensitivity
is in NarrowSearch. Display zoom remains +/-5 s, full curves +/-30 s.
The legacy matched.peakLag=5 is retained for checkpoint compatibility only.
FinalComparison/06_CrossCorrelation/Data and primary figures use +/-10 s.
Old WideSearch folders from earlier versions are not removed automatically.
Run all to regenerate all final figures with compatible caches, or finalstim,
finalxcorr and finalspectral for individual revisions. No changes to source data.
