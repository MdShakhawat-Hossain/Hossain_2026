function O=Preprocessing_Config()
% All paths are configurable; original recordings and legacy analysis are read-only.
addpath(fullfile(fileparts(mfilename('fullpath')),'Helpers'),'-begin');
O.outputRoot='D:\SignalProcessing_Analysis_Final';
O.legacyRoot='D:\SignalProcessing_Analysis';
O.gfpRoot='D:\GFP'; O.camRoot='D:\CaMKIIa'; O.autoRoot='O:\AutoFluorescence';
S=SignalProcessing_Config(); O.hemoModelFile=S.hemoModelFile; O.originalRoot=S.originalRoot;
O.folders={'PhotobleachingCorrection','HemodynamicCorrection','GFP_FourModel_Comparison','CaMKIIa_FourModel_Comparison','Normalization_Comparison','ClockSynchronization'};
O.mode='auto'; % auto | raw | cached | figures
O.run=[1 2 3 4 5 6];
end
