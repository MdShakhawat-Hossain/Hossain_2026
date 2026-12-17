# NE/ACh to pupil — QC38 data rebuild

This package reuses the original MATLAB event analyzer, export functions and condition-specific pupil gamma fitter. It does not run CBV modeling.

## Required source data

- `D:\NEACh\PupilTracking_ManualQC.csv`: all original 72 sessions reviewed, 38 Good.
- Original six animal folders under `D:\NEACh` with per-animal `*_EventData.mat`, `*_SingleBaseline.mat`, and accepted-session `*_ProcData.mat`, `*_ModelData.mat`, `*_TrainingData.mat`, `*_SpecDataB.mat` files.
- The transition extractor is included in this patched package.
- MATLAB's Statistics and Machine Learning Toolbox, Signal Processing Toolbox and Optimization Toolbox for the full fitting pathway.

## Run

Put this package on the MATLAB path and edit `RunPupilExplanationQC38.m`.

Initial rebuild:

```matlab
rebuildData = true;
resumeEvents = true; % reuse existing completed event-stage files
runModel    = false;
makeFigures = false;
```

Run `RunPupilExplanationQC38` and inspect `D:\NEACh\PupilExplanation_QC38\Data\ConditionEventCounts.csv`. The builder stops if any required event export, signal, time grid or transition extractor is missing.

After inspection, fit without rebuilding:

```matlab
rebuildData = false;
runModel    = true;
makeFigures = true;
```

For figures only, set `rebuildData = false; runModel = false; makeFigures = true;`.

## How the rebuild works

1. Imports the completed QC CSV using explicit comma delimiter. Requires exactly 72 distinct rows and 38 Good decisions.
2. Creates an independent `Working` directory. The 38 accepted `ProcData` files are **hard-linked** on the same Windows `D:` volume, avoiding data duplication. No source is edited or deleted.
3. Loads the six original `EventData` caches, removes all event columns belonging to rejected recordings, and writes filtered copies only in `Working`.
4. Runs the project's original stimulation/whisking/movement analyzer and exports new Good-only population averages.
5. Recomputes sleep transitions from the Good-only working recordings, using the project's original transition extractor and exporter.
6. Builds a nine-condition R adapter for the existing `FitPupilByCondition.m` and writes a per-condition trial audit.

The output lives at `D:\NEACh\PupilExplanation_QC38`. Nothing under the six original animal directories is overwritten. **Do not remove the Working directory while using the linked files.** Hard links do not change the source files, but editing a linked file would edit that same underlying file. The rebuild code only reads the links.

**Scientific scope:** All three signals originate from the same *Good recording set*. Existing exports can pool different numbers of events by modality; event-by-event exact matching cannot be certified from population exports alone. The audit explicitly marks `IdenticalEventsProven=false`. The fitter runs on population response curves, not independent held-out mice or events.

## Files

- `RunPupilExplanationQC38.m`: three-switch master runner.
- `BuildPupilQC38Data.m`: source filtering, event and transition export.
- `QC38_FilterEventData.m`: exact session-key pruning of EventData.
- `BuildPupilQC38Inputs.m`: nine-condition means and event-count audit.
- The original project event analyzers, population exporters, pupil fitter, figure functions and figure utility with visible US-Letter landscape canvases.

## Resume after the reported NEACh009 transition failure

Keep the existing `D:\NEACh\PupilExplanation_QC38\Working` and its completed event exports. Replace the MATLAB files with this package, put its folder at the **start** of MATLAB path, set `rebuildData=true`, `resumeEvents=true`, `runModel=false`, `makeFigures=false`, then run `RunPupilExplanationQC38`. Only transition inputs that match the 38 Good sessions are linked into Working. The completed event analysis is not rerun. If MATLAB reports a stale transition file, inspect/remove the named file **from Working only**, never from the original animal source folder.

Note: This patch fixes missing file dependencies and per-recording alignment; it cannot verify MATLAB behavior without the source MAT files and a MATLAB runtime.
