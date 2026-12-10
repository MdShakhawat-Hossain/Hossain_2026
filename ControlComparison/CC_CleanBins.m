function clean=CC_CleanBins(R,B,A,n)
t=(0:n-1)'*B;clean=true(n,1);st=vertcat(R.stim{:});
for v=st(:)'
 clean=clean & ~(t<v+A.stimDurationSec+A.stimGuardSec & t+B>v-A.stimGuardSec);
end
end
