# QC66 integrated rebuild: 9 conditions, 15 sequential models

Run `RunNEAChQC66Complete` from a folder containing the supplied MATLAB files. It first runs the patched QC66 event pipeline (stim, whisk, movement), then calls **your installed** `AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline` from an empty AnalysisResults struct on the working 66-session data, exports transition population means with a patched graphics-free Fig4 export mode, and refits the 15 zero-delay 15-s gamma CBV models, sequential residual CaMKIIa→NE→ACh→Pupil.

Inputs: `D:\NEACh_SixSessionSensitivity`, original `D:\CaMKIIa`. Final isolated model outputs: `D:\NEACh_QC66_Model\CombinedModel\Results\Sequential_K15_residual_ZeroDelay`. Original `D:\NEACh` and original `D:\CombinedModel` are untouched. The fitter was copied from the supplied original but renamed and its NEACh/CaMKIIa paths explicitly pinned.

**IMPORTANT provenance limitation:** We did not receive the implementation of `AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline`, only its call site. This runner forces a new AnalysisResults struct and checks present 66 ProcData files, transition raw-trial widths and populated conditions, but cannot mathematically certify that the original transition analyzer does not reuse an animal-level RestData cache internally or reference excluded sessions. If it does, its transitions must be rebuilt from filtered session-level sources before the final comparison is interpreted. The code fails on empty/missing transitions, but this is not a full session-provenance audit.

The QC66 event analyzer retains original single-day baseline statistics and uses strict file-ID-plus-time event matching, which is another methodological difference from historical original exports. This is a sensitivity analysis, not yet a publication-grade matched reprocessing comparison. No MATLAB runtime or experimental MAT data were available for execution tests.

Full export set: stim Ipsi/Contra/Auditory; whisk 2–5s; movement >10s; AWAKEtoNREM, NREMtoAWAKE, NREMtoREM, REMtoAWAKE. Complete 9-condition dataset = Contra training plus eight transfer panels if all source panels exist. All assertions must pass before treating results as complete.

## v3: Session manifest header fix
The prior runner mistakenly assumed `01_SessionInclusion.csv` has a parsed `Decision` field.
Both runners now validate 72 original `*_ProcData.mat` IDs against 66 working
`*_ProcData.mat` IDs and the exact six excluded IDs, without relying on CSV headings.
This also writes `QC66_ValidatedSessions.csv` as a traceable audit.
Extract the entire v3 directory to a NEW code folder and run `RunNEAChQC66Complete`.
MATLAB execution on the local D: drive has not been tested here.
