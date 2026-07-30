% NE_to_CBV_predictor_multi.m
% Ready-to-run MATLAB script:
% - Train NE->CBV model on one or multiple 60s training signals
% - Handles single vector or cell array of training trials
% - Computes cross-correlation lag window, ridge regression
% - Predicts on arbitrary-length test signal
% - Plots impulse response, train/test fit, metrics
%
% Author: ChatGPT (helper script)

clearvars; close all; clc;

%% ----------------- USER INPUT -----------------
fs = 30;                 % sampling frequency (Hz)
train_len_seconds = 60;  % expected training window length

% === Example synthetic data (replace with your own) ===
if ~exist('train_NE','var')
    t = (0:1/fs:train_len_seconds-1/fs)'; 
    kern = exp(-([0:1/fs:5])./1.2);
    % Example: two training trials in a cell array
    train_NE{1} = 0.5*randn(size(t)); train_NE{1}(200:210)=train_NE{1}(200:210)+5;
    train_CBV{1} = conv(train_NE{1}, kern,'same') + 0.2*randn(size(t));
    train_NE{2} = 0.5*randn(size(t)); train_NE{2}(400:420)=train_NE{2}(400:420)+6;
    train_CBV{2} = conv(train_NE{2}, kern,'same') + 0.2*randn(size(t));
end

if ~exist('test_NE','var')
    ttest = (0:1/fs:30-1/fs)';  % 30 s test
    test_NE = 0.5*randn(size(ttest)); test_NE(50:58)=test_NE(50:58)+4;
    kern = exp(-([0:1/fs:5])./1.2);
    test_CBV = conv(test_NE, kern,'same') + 0.2*randn(size(ttest));
else
    if ~exist('test_CBV','var')
        test_CBV = []; 
    end
end

% Ridge options
lambda_grid = logspace(-6,1,20);  % CV search
lambda_fixed = [];                % if set, skip CV

% Lag settings
maxLag_sec = 12;  
lag_window_before_peak = 2;   % sec before peak
lag_window_after_peak  = 8;   % sec after peak
force_causal = false;

%% ----------------- Step 0: format training data -----------------
% Detect single vector vs cell array
if isnumeric(train_NE) && isnumeric(train_CBV)
    % Single trial
    train_NE = {train_NE(:)};
    train_CBV = {train_CBV(:)};
elseif iscell(train_NE) && iscell(train_CBV)
    % Multi-trial, ensure column vectors
    for i = 1:numel(train_NE)
        train_NE{i} = train_NE{i}(:);
        train_CBV{i} = train_CBV{i}(:);
    end
else
    error('train_NE/train_CBV must be vectors or cell arrays of vectors');
end

nTrials = numel(train_NE);

%% ----------------- Step 1: cross-correlation (first trial) -----------------
maxLag_samples = round(maxLag_sec * fs);
[cc_vec, lags_samples] = nan_xcorr(train_NE{1}, train_CBV{1}, maxLag_samples);
lags_sec = lags_samples ./ fs;
[~,peak_idx] = max(abs(cc_vec));
peak_lag_samples = lags_samples(peak_idx);
peak_lag_sec = peak_lag_samples/fs;
fprintf('Peak cross-corr (trial 1) at %.2f s\n', peak_lag_sec);

lag_start_sec = peak_lag_sec - lag_window_before_peak;
lag_end_sec   = peak_lag_sec + lag_window_after_peak;
if force_causal, lag_start_sec = max(0, lag_start_sec); end
lag_seconds_vec = (round(lag_start_sec*fs):round(lag_end_sec*fs))/fs;
lag_samples_vec = round(lag_seconds_vec * fs);

fprintf('Lag window: %.2f to %.2f s (%d lags)\n', lag_seconds_vec(1), lag_seconds_vec(end), numel(lag_samples_vec));

%% ----------------- Step 2: build pooled design matrix -----------------
Xtrain_all = []; ytrain_all = [];
for tr = 1:nTrials
    Xtmp = build_lagged_matrix(train_NE{tr}, lag_samples_vec);
    ytmp = train_CBV{tr}(:);
    valid = all(~isnan(Xtmp),2) & ~isnan(ytmp);
    Xtrain_all = [Xtrain_all; Xtmp(valid,:)]; %#ok<AGROW>
    ytrain_all = [ytrain_all; ytmp(valid)];   %#ok<AGROW>
end

% Normalize
muX = mean(Xtrain_all,1); sigmaX = std(Xtrain_all,[],1); sigmaX(sigmaX==0)=1;
Xvz = (Xtrain_all - muX) ./ sigmaX;
muy = mean(ytrain_all); yvz = ytrain_all - muy;

%% ----------------- Step 3: ridge regression -----------------
if ~isempty(lambda_fixed)
    lambda = lambda_fixed;
else
    fprintf('Running CV to choose lambda...\n');
    lambda = pick_lambda_timeblocked(Xvz, yvz, lambda_grid, fs);
end
fprintf('Chosen lambda = %.3g\n', lambda);

P = (Xvz'*Xvz + lambda*eye(size(Xvz,2)));
w_z = P \ (Xvz' * yvz);
w = w_z ./ sigmaX';
b = muy - muX * (w_z' ./ sigmaX)';

%% ----------------- Step 4: impulse response -----------------
figure;
plot(lag_seconds_vec, w, '-o','LineWidth',2);
xlabel('lag (s)'); ylabel('weight');
title('Impulse response NE -> CBV');
grid on;

%% ----------------- Step 5: predict on train -----------------
yhat_train = nan(size(ytrain_all));
Xall = (Xtrain_all - muX)./sigmaX;
yhat_train = Xall * w_z + b;
[rmse_train,r2_train,r_train] = regression_metrics(ytrain_all,yhat_train);
fprintf('Train: RMSE=%.3f, r=%.3f, R^2=%.3f\n', rmse_train,r_train,r2_train);

%% ----------------- Step 6: predict on test -----------------
Xtest = build_lagged_matrix(test_NE, lag_samples_vec);
ypred_test = nan(size(test_NE));
valid_test = all(~isnan(Xtest),2);
if any(valid_test)
    Xtest_z = (Xtest(valid_test,:) - muX)./sigmaX;
    ypred_test(valid_test) = Xtest_z * w_z + b;
end

t_test = (1:length(test_NE))/fs;
figure;
plot(t_test, ypred_test,'r','DisplayName','predicted'); hold on;
if ~isempty(test_CBV), plot(t_test,test_CBV,'k','DisplayName','actual'); end
xlabel('time (s)'); ylabel('CBV');
legend; title('Test prediction');

if ~isempty(test_CBV)
    [rmse_test,r2_test,r_test] = regression_metrics(test_CBV,ypred_test);
    fprintf('Test: RMSE=%.3f, r=%.3f, R^2=%.3f\n', rmse_test,r_test,r2_test);
end

%% ----------------- Helpers -----------------
function [cc_vec,lags] = nan_xcorr(x,y,maxlag)
    x=x(:); y=y(:); N=length(x);
    lags=-maxlag:maxlag; cc_vec=zeros(numel(lags),1);
    for i=1:numel(lags)
        lag=lags(i);
        if lag>=0, xs=x(1+lag:N); ys=y(1:N-lag);
        else, lag2=-lag; xs=x(1:N-lag2); ys=y(1+lag2:N); end
        valid=~isnan(xs)&~isnan(ys); xs=xs(valid); ys=ys(valid);
        if numel(xs)<5, cc_vec(i)=0; else
            xs=xs-mean(xs); ys=ys-mean(ys);
            cc_vec(i)=sum(xs.*ys)/sqrt(sum(xs.^2)*sum(ys.^2));
        end
    end
end

function X = build_lagged_matrix(x,lags)
    x=x(:); T=length(x); K=numel(lags); X=nan(T,K);
    for k=1:K
        lag=lags(k);
        if lag>=0
            X(1+lag:T,k)=x(1:T-lag);
        else
            lag2=-lag; X(1:T-lag2,k)=x(1+lag2:T);
        end
    end
end

function lambda_best=pick_lambda_timeblocked(X,y,grid,fs)
    T=size(X,1); Kfold=5; edges=round(linspace(1,T+1,Kfold+1));
    mse_mean=zeros(numel(grid),1);
    for li=1:numel(grid)
        lam=grid(li); mse_fold=zeros(Kfold,1);
        for k=1:Kfold
            idx_val=edges(k):edges(k+1)-1; idx_tr=setdiff(1:T,idx_val);
            Xtr=X(idx_tr,:); ytr=y(idx_tr); Xv=X(idx_val,:); yv=y(idx_val);
            P=(Xtr'*Xtr+lam*eye(size(Xtr,2))); w=P\(Xtr'*ytr);
            ypred=Xv*w; mse_fold(k)=nanmean((yv-ypred).^2);
        end
        mse_mean(li)=mean(mse_fold);
    end
    [~,mi]=min(mse_mean); lambda_best=grid(mi);
end

function [rmse,R2,r]=regression_metrics(y,yhat)
    v=~isnan(y)&~isnan(yhat); if sum(v)<3, rmse=NaN;R2=NaN;r=NaN;return; end
    err=y(v)-yhat(v); rmse=sqrt(mean(err.^2));
    ssr=sum(err.^2); sst=sum((y(v)-mean(y(v))).^2);
    R2=1-ssr/sst; r=corr(y(v),yhat(v));
end
