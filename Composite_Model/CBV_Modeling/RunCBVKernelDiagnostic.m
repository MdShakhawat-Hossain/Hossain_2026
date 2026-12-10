function RunCBVKernelDiagnostic()
% CBV KERNEL DIAGNOSTIC -- inspection only, never fits/saves model parameters.
% Reads validated sequential CBV results. No MATLAB toolboxes required.
% Separate ACh sign/shape grid is a diagnostic, NOT a replacement model.
% Output directory is distinct from all fitted-model directories.
parentFolder='D:\';
sourceMat=fullfile(parentFolder,'CombinedModel','Results', ...
    'Sequential_K15_residual_ZeroDelay','CombinedCBVResults.mat');
guidedMat=fullfile(parentFolder,'CombinedModel','Results', ...
    'PhysiologyGuided_K15_ZeroDelay','CombinedCBVResults.mat');
out=fullfile(parentFolder,'CombinedModel','Results','KernelDiagnostic_NoRefit');
assert(isfile(sourceMat),'Saved sequential results not found: %s',sourceMat);
if ~isfolder(out),mkdir(out);end
S=load(sourceMat,'Results'); R=S.Results;
assert(numel(R.models)==15 && isfield(R,'training') && isfield(R,'trainMask'), ...
    'Unexpected saved Results format. Nothing was modified.');
assert(R.cfg.fs==30 && R.cfg.kernelLengthSec==15 && R.zeroDelay, ...
    'Expected the original 30-Hz, 15-s, zero-delay sequential model.');
T=R.training; mask=logical(R.trainMask(:)); fs=R.cfg.fs; L=R.cfg.kernelLengthSec;
assert(numel(mask)==numel(T.CBV),'Training mask and CBV length disagree.');
names={'NE','ACh','CaMKIIa','Pupil'};
limits=[-0.020,0; 0,0.010; 0,0.020; -0.050,0];
records=cell(0,18); matchErrors=[];
for mi=1:numel(R.models)
    m=R.models(mi); p=m.parameters(:).';
    assert(numel(p)==4*numel(m.keys)+1, ...
        'Unexpected parameter layout in model %s.',m.name);
    assert(abs(p(end))<1e-12,'Nonzero trailing placeholder in %s.',m.name);
    reconstruction=zeros(numel(T.CBV),1);
    for j=1:numel(m.keys)
        key=m.keys(j); name=names{key}; pp=p(4*(j-1)+(1:4));
        assert(abs(pp(4))<1e-12,'Nonzero delay in %s/%s',m.name,name);
        [contrib,h]=predictComponent(T.(name),pp,fs,L);
        reconstruction=reconstruction+contrib;
        if isfield(m.kernels,name)
            storedKernel=m.kernels.(name);
            assert(max(abs(h(:)-storedKernel(:)))<1e-8, ...
                'Kernel mismatch in %s/%s. Stop: different discretization.',m.name,name);
        end
        [~,ix]=max(abs(h)); tLag=(0:numel(h)-1)'/fs;
        peak=tLag(ix); [fwhm,halfCrosses]=kernelFWHM(tLag,h);
        shape=pp(2);scale=pp(3);A=pp(1);
        peakTheory=max(shape-1,0)*scale;
        widthTheory=sqrt(shape)*scale;
        isZero=(abs(A)<1e-9);
        shapeLow=abs(shape-1)<0.01;shapeHigh=abs(shape-20)<0.01;
        scaleLow=abs(scale-0.05)<0.001;scaleHigh=abs(scale-2)<0.001;
        ampLow=abs(A-limits(key,1))<1e-7;
        ampHigh=abs(A-limits(key,2))<1e-7;
        fracAfter10=sum(abs(h(tLag>10)))/max(sum(abs(h)),eps);
        records(end+1,:)={m.name,name,A,shape,scale,peakTheory,peak,widthTheory, ...
            fwhm,halfCrosses,sum(h)/fs,fracAfter10,isZero,shapeLow,shapeHigh, ...
            scaleLow,scaleHigh,ampLow||ampHigh}; %#ok<AGROW>
    end
    actual=m.trainPrediction(:);
    assert(numel(actual)==numel(reconstruction), ...
        'Prediction length mismatch for %s.',m.name);
    err=max(abs(actual-reconstruction));matchErrors(end+1)=err; %#ok<AGROW>
    assert(err<1e-7,'Stored-prediction mismatch %s (%.3g): STOP.',m.name,err);
end
cols={'Model','Predictor','Amplitude','Shape','ScaleSec','AnalyticPeakSec', ...
    'SampledPeakSec','GammaSDsec','SampledFWHMsec','FWHMWithin15s', ...
    'KernelIntegral','AbsKernelFractionAfter10s','NearZeroAmplitude', ...
    'ShapeLowerHit','ShapeUpperHit','ScaleLowerHit','ScaleUpperHit','AmplitudeBoundHit'};
Table=cell2table(records,'VariableNames',cols);
writetable(Table,fullfile(out,'01_AllSequentialKernelDiagnostics.csv'));
fprintf('Verified %d model predictions against stored kernels: max |difference| %.3g\n', ...
    numel(matchErrors),max(matchErrors));
fprintf('Boundary counts: shape upper=%d, scale lower=%d, zero amplitude=%d\n', ...
    nnz(Table.ShapeUpperHit),nnz(Table.ScaleLowerHit),nnz(Table.NearZeroAmplitude));

% FOUR SINGLE-PREDICTOR MODELS: observed predictor, CBV, contribution, kernel.
f=figure('Color','w','Position',[50 50 1500 1050]);
tiledlayout(4,3,'TileSpacing','compact','Padding','compact');
for key=1:4
    nm=names{key};idx=find(arrayfun(@(m)isequal(m.keys,key),R.models));
    assert(numel(idx)==1,'Missing single predictor model: %s',nm);
    m=R.models(idx); p=m.parameters(1:4);h=m.kernels.(nm);
    nexttile; plot(T.time,T.(nm),'Color',[0 0.45 0.6],'LineWidth',1.5);
    xlim([min(T.time) max(T.time)]); grid on; ylabel(nm);
    title(sprintf('%s input',nm));
    nexttile;plot(T.time,T.CBV,'Color',[.65 .1 .2],'LineWidth',1.6);hold on;
    plot(T.time,m.trainPrediction,'k','LineWidth',1.5); xlim([-5 15]);grid on;
    title(sprintf('%s: CBV vs prediction, R2=%.3f',nm,m.trainMetrics.R2));
    if key==1,legend({'Observed CBV','Predicted'},'Location','best');end
    nexttile;plot((0:numel(h)-1)/fs,h,'Color',[0.1 0.3 0.6],'LineWidth',1.6);
    xlim([0 L]);grid on;title(sprintf('Kernel: peak %.2fs / SD %.2fs', ...
        max(p(2)-1,0)*p(3),sqrt(p(2))*p(3)));
end
saveFigure(f,fullfile(out,'02_SinglePredictor_KernelInspection'));close(f);

% Every stored sequential kernel: 4 pages, all 32 predictor/model kernels.
for key=1:4
    inds=find(arrayfun(@(m)any(m.keys==key),R.models));
    f=figure('Color','w','Position',[50 50 1400 1100]);
    tiledlayout(4,2,'TileSpacing','compact','Padding','compact');
    for col=1:numel(inds)
        m=R.models(inds(col));h=m.kernels.(names{key});
        nexttile;plot((0:numel(h)-1)/fs,h,'LineWidth',1.5);
        grid on;xlim([0 L]);
        title(strrep(m.name,'+',' + '),'Interpreter','none','FontSize',10);
        xlabel('Kernel lag (s)');ylabel('Kernel amplitude');
    end
    stem=fullfile(out,sprintf('03_AllKernels_%s',names{key}));
    saveFigure(f,stem);close(f);
end

% ACh: check whether a POSITIVE-SIGN gamma is useful once the other saved
% predictors' contributions are subtracted, versus permitting signed gain.
% Optimized linear amplitude is computed analytically, with no fmincon.
sel={'ACh','NE+ACh','ACh+CaMKIIa','NE+ACh+CaMKIIa', ...
    'ACh+Pupil','ACh+CaMKIIa+Pupil','NE+ACh+CaMKIIa+Pupil'};
aRows=cell(0,12);bestFirst=[];
for si=1:numel(sel)
    idx=find(strcmp({R.models.name},sel{si}),1);
    assert(~isempty(idx),'Missing model: %s',sel{si});
    m=R.models(idx); Aidx=find(m.keys==2,1);
    assert(~isempty(Aidx),'Missing ACh component: %s',sel{si});
    others=m.trainPrediction(:)-m.trainParts.ACh(:);
    residual=T.CBV(:)-others;
    baselineSSE=sum(residual(mask).^2);
    % Gamma shapes/scales cover the original bounds. These are diagnostics
    % and do not modify or replace the fitted kernel.
    shapeVals=linspace(1.05,20,32);scaleVals=linspace(0.05,2,36);
    bestPositive=struct('sse',inf,'p',[],'prediction',[]);
    bestSigned=bestPositive;
    for sh=shapeVals
        for sc=scaleVals
            z=predictComponent(T.ACh,[1,sh,sc,0],fs,L);
            zz=z(mask); rr=residual(mask);
            if ~all(isfinite(zz)) || sum(zz.^2)<1e-15,continue;end
            a=(zz'*rr)/(zz'*zz);
            for signed=0:1
                if signed==0,fitA=min(max(a,0),0.010);else,fitA=min(max(a,-0.010),0.010);end
                sse=sum((rr-fitA*zz).^2);
                if signed==0 && sse<bestPositive.sse
                    bestPositive=struct('sse',sse,'p',[fitA,sh,sc,0], ...
                        'prediction',z*fitA);
                elseif signed==1 && sse<bestSigned.sse
                    bestSigned=struct('sse',sse,'p',[fitA,sh,sc,0], ...
                        'prediction',z*fitA);
                end
            end
        end
    end
    assert(~isempty(bestPositive.p),'ACh grid failed in %s',sel{si});
    savedA=m.parameters(4*(Aidx-1)+1);
    savedSSE=sum((residual(mask)-m.trainParts.ACh(mask)).^2);
    aRows(end+1,:)={sel{si},savedA,baselineSSE,savedSSE, ...
        bestPositive.sse,bestPositive.p(1),bestPositive.p(2),bestPositive.p(3), ...
        bestSigned.sse,bestSigned.p(1),bestSigned.p(2),bestSigned.p(3)}; %#ok<AGROW>
    if si==1,bestFirst=struct('residual',residual,'pos',bestPositive, ...
            'signed',bestSigned,'stored',m.trainParts.ACh);end
end
AT=cell2table(aRows,'VariableNames',{'Model','StoredAChAmplitude', ...
    'NoACh_SSE','StoredACh_SSE','BestPositiveGridSSE', ...
    'BestPositiveAmp','BestPositiveShape','BestPositiveScale', ...
    'BestSignedGridSSE','BestSignedAmp','BestSignedShape','BestSignedScale'});
AT.PositiveGainOverNoACh=AT.NoACh_SSE-AT.BestPositiveGridSSE;
AT.SignedExtraGainOverPositive=AT.BestPositiveGridSSE-AT.BestSignedGridSSE;
writetable(AT,fullfile(out,'04_ACh_ResidualSignDiagnostic.csv'));
f=figure('Color','w','Position',[50 50 1200 850]);tiledlayout(2,2);
nexttile;plot(T.time,T.CBV,'Color',[.65 .1 .2],'LineWidth',1.5);hold on;
plot(T.time,T.ACh,'Color',[.1 .4 .7],'LineWidth',1.3);grid on;xlim([-5 15]);
title('Observed CBV and ACh input (different units)');legend('CBV','ACh');
nexttile;plot(T.time,bestFirst.residual,'k','LineWidth',1.5);hold on;
plot(T.time,bestFirst.pos.prediction,'Color',[.1 .55 .3],'LineWidth',1.6);
plot(T.time,bestFirst.signed.prediction,'Color',[.65 .3 .65],'LineWidth',1.6);
xlim([-5 15]);grid on;title('ACh-only residual signal versus candidate components');
legend('Target residual','Positive-only','Signed amplitude');
nexttile;tt=(0:1/fs:L)';
plot(tt,gammaK(bestFirst.pos.p,tt),'Color',[.1 .55 .3],'LineWidth',1.5);hold on;
plot(tt,gammaK(bestFirst.signed.p,tt),'Color',[.65 .3 .65],'LineWidth',1.5);
grid on;xlim([0 L]);title('Candidate gamma kernels (diagnostic only)');
legend('Positive-only','Signed amplitude');
nexttile;bar([AT.PositiveGainOverNoACh,AT.SignedExtraGainOverPositive],'grouped');
xticks(1:height(AT));xticklabels(AT.Model);xtickangle(45);
ylabel('Reduction in training SSE');title('ACh: effect of sign allowance');
legend('Best positive improvement','Extra signed improvement','Location','best');grid on;
saveFigure(f,fullfile(out,'05_ACh_SignAndResidual'));close(f);

if isfile(guidedMat)
    SG=load(guidedMat,'Results');G=SG.Results;
    if numel(G.models)==15
        comparison=cell(0,8);
        for mi=1:15
            old=R.models(mi);new=G.models(mi);
            if ~isequal(old.keys,new.keys),continue;end
            for j=1:numel(old.keys)
                pp1=old.parameters(4*(j-1)+(1:4));pp2=new.parameters(4*(j-1)+(1:4));
                comparison(end+1,:)={old.name,names{old.keys(j)}, ...
                    pp1(1),pp2(1),max(pp1(2)-1,0)*pp1(3), ...
                    max(pp2(2)-1,0)*pp2(3),sqrt(pp1(2))*pp1(3), ...
                    sqrt(pp2(2))*pp2(3)}; %#ok<AGROW>
            end
        end
        writetable(cell2table(comparison,'VariableNames', ...
            {'Model','Predictor','SequentialAmp','GuidedAmp', ...
            'SequentialPeakSec','GuidedPeakSec','SequentialSDsec','GuidedSDsec'}), ...
            fullfile(out,'06_SequentialVsGuided_KernelTiming.csv'));
    end
else
    fprintf('Guided model MAT not present; optional side-by-side comparison skipped.\n');
end
fprintf('Diagnostics saved in: %s\n',out);
fprintf('No optimization or source model files were changed.\n');
end

function [y,h]=predictComponent(x,p,fs,L)
t=(0:1/fs:L)';h=gammaK(p,t);
x=x(:);nPad=min(round(5*fs),floor((numel(x)-1)/2));
xx=[flipud(x(1:nPad));x;flipud(x(end-nPad+1:end))];
v=filter(h,1,xx);y=v(nPad+1:nPad+numel(x));
end
function h=gammaK(p,t)
A=p(1);k=p(2);s=p(3);lag=max(t(:)-p(4),0);
h=A.*(lag.^(k-1).*exp(-lag./s))./(s.^k.*gamma(k));
end
function [w,complete]=kernelFWHM(t,h)
[peak,idx]=max(abs(h));if peak<1e-15,w=NaN;complete=false;return;end
ix=find(abs(h)>=peak/2);
complete=(ix(1)>1 && ix(end)<numel(t));
if complete,w=t(ix(end))-t(ix(1));else,w=NaN;end
end
function saveFigure(f,stem)
set(f,'PaperPositionMode','auto');
savefig(f,[stem '.fig']);
try
    exportgraphics(f,[stem '.pdf'],'ContentType','vector');
catch
    print(f,[stem '.pdf'],'-dpdf','-painters');
end
end
