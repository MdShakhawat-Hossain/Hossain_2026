Read-only NEACh061 photobleaching and percentage normalization audit

Files:
  LCOpto_NE61_PhotobleachAudit.m
  SP_NativeCorrection.m
  SP_ClipSpikes.m

Copy all three MATLAB files into the SAME working folder, then run:
  clear LCOpto_NE61_PhotobleachAudit
  Report = LCOpto_NE61_PhotobleachAudit('D:\CaMKIIa');

The script chooses the NEACh061 recording with the MOST OptoStim onsets
among recordings that also have a matching FiberData.mat. It does not use
the previously audited 250514_10_40_28 session unless it has optostim.

It reads the RH 405/465/560 source, reconstructs 5 Hz filtered F, 0.001 Hz
low-pass F0, DeltaF=F-F0, and 100*DeltaF/F0 at native sampling rate.
It compares the result against saved FiberData.NE.expC_p.F465/F560,
then shows those saved pre-hemo signals against saved post-hemo 465 nm.
It never overwrites source MATs or runs the old pipeline.

IMPORTANT LIMITATIONS:
  - The new manuscript pipeline replaces the first 15 seconds, clips spikes,
    and trims 270 s from each end by default. The original processing may
    have applied weirdTrial1QC or different spike clipping and trim amounts.
  - If the saved native arrays have different lengths or the replay differs,
    treat the discrepancy as evidence to check those parameters first, NOT
    proof that the old data were altered or corrected incorrectly.
  - Native-to-ProcData stimulus alignment is NOT assumed; stimulus onsets
    are only used to choose a genuine optostimulation recording.
  - The reconstruction plots sample the native traces for visual display
    (about 15 Hz); calculations and comparisons use native-rate samples.
  - These plots do not rerun an exponential curve fit because the actually
    called old function uses a 0.001 Hz low-pass baseline, not an exp2 fit.

Please return the two PDFs and ReconstructionComparison.csv.
