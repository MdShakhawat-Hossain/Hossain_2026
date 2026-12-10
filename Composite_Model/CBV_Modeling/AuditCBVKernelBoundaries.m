function T = AuditCBVKernelBoundaries(R,outFolder)
% Inspect fitted SEQUENTIAL parameters; zero delay is fixed, not a bound hit.
% Relative proximity thresholds are defined in README, not inferred physiology.
if ~isfolder(outFolder),mkdir(outFolder);end
names={'NE','ACh','CaMKIIa','Pupil'};
ampMin=[-.02 0 0 -.05]; ampMax=[0 .01 .02 0];
rows=cell(32,13);n=0;
for m=1:numel(R.models)
    M=R.models(m);p=M.parameters(:)';
    assert(numel(p)==4*numel(M.keys)+1,'Unexpected parameter layout in model %d',m);
    assert(abs(p(end))<1e-12,'Fixed intercept slot nonzero in model %d',m);
    for j=1:numel(M.keys)
        idx=M.keys(j);u=p((j-1)*4+(1:4));
        assert(abs(u(4))<1e-12,'Nonzero gamma delay in model %d',m);
        amin=ampMin(idx);amax=ampMax(idx);
        % Proximity: shape <= 0.01 from its limit; scale <= 0.001 s.
        nearShapeLower=abs(u(2)-1)<=.01; nearShapeUpper=abs(u(2)-20)<=.01;
        nearScaleLower=abs(u(3)-.05)<=.001; nearScaleUpper=abs(u(3)-2)<=.001;
        nearAmpLower=abs(u(1)-amin)<=1e-3*(amax-amin);
        nearAmpUpper=abs(u(1)-amax)<=1e-3*(amax-amin);
        n=n+1;
        rows(n,:)={M.name,names{idx},u(1),u(2),u(3), ...
            nearAmpLower,nearAmpUpper,nearShapeLower,nearShapeUpper, ...
            nearScaleLower,nearScaleUpper,M.exitflag,m};
    end
end
T=cell2table(rows(1:n,:),'VariableNames',{'Model','Predictor','Amplitude','Shape','Scale', ...
    'AmplitudeNearLower','AmplitudeNearUpper','ShapeNearLower','ShapeNearUpper', ...
    'ScaleNearLower','ScaleNearUpper','ModelExitFlag','ModelIndex'});
writetable(T,fullfile(outFolder,'Sequential_KernelBoundaryAudit.csv'));
fprintf('Sequential kernel proximity: %d/%d shape near upper=20; %d/%d scale near lower=0.05 s.\n', ...
   nnz(T.ShapeNearUpper),n,nnz(T.ScaleNearLower),n);
end
