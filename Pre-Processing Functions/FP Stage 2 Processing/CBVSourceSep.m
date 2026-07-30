function [C, info] = CBVSourceSep(cbv, Fs, varargin)
% CBVSourceSep
% Source-separate CBV into K temporal components using PCA + varimax.
% Inputs:
%   cbv  : column vector (F560)
%   Fs   : sampling rate (Hz)
% Name-Value:
%   'FcSplit'     (default 0.2)   % Hz; split slow(venous)/fast(arterial)
%   'IncludeDeriv'(default true)  % include time-derivatives as features
%   'K'           (default 3)     % number of components to extract (<= #features)
%
% Outputs:
%   C    : [T x K] temporal components (zero-mean, unit-variance columns)
%   info : struct with fields .Z (feature matrix), .labels, .loadings, .coeff, .explained, .FcSplit

p = inputParser;
p.addParameter('FcSplit', 0.2, @isscalar);
p.addParameter('IncludeDeriv', true, @(x)islogical(x)||ismember(x,[0 1]));
p.addParameter('K', 3, @isscalar);
p.parse(varargin{:});
Fc      = p.Results.FcSplit;
inclD   = p.Results.IncludeDeriv;
K       = p.Results.K;

cbv = cbv(:);
T = numel(cbv);

% Build slow/fast bases
[cbv_slow, b_lp] = LowpassStable(cbv, Fc, Fs);
cbv_fast         = cbv - filtfilt(b_lp, 1, cbv);  % complementary high-pass (stable)

Z = [cbv_slow, cbv_fast];
labels = {'slow','fast'};

if inclD
    dslow = gradient(cbv_slow)*Fs;
    dfast = gradient(cbv_fast)*Fs;
    Z = [Z, dslow, dfast];
    labels = [labels, {'dslow','dfast'}];
end

% Standardize features (z-score across time)
muZ = mean(Z,1,'omitnan');
sdZ = std(Z,0,1,'omitnan'); sdZ(sdZ==0|isnan(sdZ)) = 1;
Zz  = (Z - muZ) ./ sdZ;

% PCA
[coeff, score, ~, ~, explained] = pca(Zz, 'NumComponents', min(K, size(Zz,2)));
% Varimax rotation (orthogonal)
[loadings, Rmat] = Varimax(coeff(:,1:size(score,2)));
RotScores = Zz * loadings;   % same as score*Rmat

% Normalize component columns to unit variance, zero mean
C = RotScores - mean(RotScores,1,'omitnan');
C = C ./ std(C,0,1,'omitnan');

info = struct('Z',Z,'labels',{labels},'coeff',coeff,'explained',explained, ...
              'loadings',loadings,'R',Rmat,'FcSplit',Fc,'Fs',Fs);
end
