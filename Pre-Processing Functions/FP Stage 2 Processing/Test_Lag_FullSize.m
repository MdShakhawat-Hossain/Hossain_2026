analogFs = RawData.notes.analogSamplingRate;
tdtFs    = RawData.notes.TDT.DataFs;

forceA = RawData.data.forceSensor(:);
pressT = RawData.data.pressureSensor(:);
pressA = resample(pressT, analogFs, tdtFs);

L = min(numel(forceA), numel(pressA));
forceA = forceA(1:L);
pressA = pressA(1:L);

% residual lag in a given time window [t0 t1] seconds (post-trim clock)
getLag = @(t0,t1) localLag(forceA, pressA, analogFs, t0, t1);

lag_early = getLag(1, 11);
lag_late  = getLag(3109, 3119);

fprintf('Residual lag early: %+d samp (%.3f ms)\n', lag_early, 1000*lag_early/analogFs);
fprintf('Residual lag late : %+d samp (%.3f ms)\n', lag_late , 1000*lag_late /analogFs);

function lag = localLag(f, p, Fs, t0, t1)
    i0 = max(1, round(t0*Fs)+1);
    i1 = min(numel(f), round(t1*Fs)+1);
    fseg = f(i0:i1); pseg = p(i0:i1);

    fseg = detrend(fseg,'constant'); pseg = detrend(pseg,'constant');
    fseg = diff(fseg);               pseg = diff(pseg);

    fseg = (fseg-mean(fseg))./std(fseg);
    pseg = (pseg-mean(pseg))./std(pseg);

    maxLag = round(8*Fs); % keep this tight
    [r,lags] = xcorr(fseg, pseg, maxLag, 'coeff');
    [~,ii] = max(r);
    lag = lags(ii);
end
