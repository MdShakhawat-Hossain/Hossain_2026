function y = ShiftSignal(x, lag)
% ShiftSignal
% Integer-sample shift with NaN padding.
% lag > 0  => shift FORWARD in time: y(t) = x(t - lag)
% lag < 0  => shift BACKWARD:        y(t) = x(t - lag)
x = x(:);
N = numel(x);
y = nan(N,1);
if lag == 0
    y = x;
elseif lag > 0
    y((lag+1):end) = x(1:end-lag);
else
    lagp = -lag;
    y(1:end-lagp) = x((lagp+1):end);
end
end
