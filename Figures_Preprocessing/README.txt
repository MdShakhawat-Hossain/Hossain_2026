Independent signal processing figures — GFP screening
Run from this code folder:
  cfg = SignalProcessing_Config();
  MainScript_SignalProcessing('gfpscreening',cfg);
Requires MATLAB and Signal Processing Toolbox. Source files are read-only.
Recursively locates animal-specific ProcData files under D:\GFP. First and last
file of each date selected before inspecting signals; excludes opto or missing
stim metadata, reports duplicates and errors. No original processing functions
are called. Uses GFP.P_ACh_E/P_NE_E (before), GFP.P_ACh/P_NE (after), and
CBV.P_ACh_E/P_NE_E (photobleaching-corrected F560), as defined in the supplied
ProcessRawDataFiles_FP_GRABNE source. Difference is actual saved correction,
not a new fit. All statistics use same finite samples at saved sampling rate.
Sleep annotations use manual 5 s bins, unknown is uncolored. Display only
resampling to 5 Hz (if finite); all metrics use original processed signals.
Output: D:\SignalProcessing_Analysis\HemodynamicCorrection\GFPScreening.
Screening only, not final Option B or model coefficient reconstruction.
