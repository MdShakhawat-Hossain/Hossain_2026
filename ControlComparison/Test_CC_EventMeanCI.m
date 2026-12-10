function Test_CC_EventMeanCI()
% Validate original formula, per-sample missing values and singleton handling.
X=[1 2 NaN; 3 NaN 4; 5 6 NaN]; R=CC_EventMeanCI(X);
assert(isequal(R.Neff,[3 2 1])); assert(R.nEvents==3);
assert(max(abs(R.mean-[3 4 4]))<1e-12);
assert(abs(R.sem(1)-2/sqrt(3))<1e-12);
assert(abs(R.sem(2)-2)<1e-12);
assert(abs(R.upper(1)-(3+tinv(.975,2)*2/sqrt(3)))<1e-12);
assert(abs(R.lower(2)-(4-tinv(.975,1)*2))<1e-12);
assert(isnan(R.upper(3))&&isnan(R.lower(3)));
% Unequal event counts: pooled event mean 2.5, animal-weighted mean 5.
X=[0 0;0 0;0 0;10 10]; R=CC_EventMeanCI(X);
assert(all(R.mean==2.5)&&R.nEvents==4);
R=CC_EventMeanCI([1 2 3]); assert(R.nEvents==1&&all(isnan(R.upper)));
fprintf('CC_EventMeanCI tests passed.\n');
end
