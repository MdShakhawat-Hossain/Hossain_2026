% Spline regression for saturating effect
clear; clc;

% Simulate data
n = 100;
p1 = sort(10 * rand(n, 1)); % Saturating predictor
true_m = 5 - 4 ./ (1 + exp(-(p1 - 5))); % Sigmoidal saturation
y = true_m + 0.5 * randn(n, 1); % Blood flow with noise

% Create B-spline basis for p1
knots = [0, 2, 4, 6, 8, 10]; % Knots for B-spline (adjust based on data)
degree = 3; % Cubic splines
B = bspline_basis(p1, knots, degree); % Custom function or use spmak/spval


% Fit linear model with spline terms
X = [ones(n, 1), B]; % Include intercept
beta = X \ y; % Least squares
y_pred = X * beta;

% Predict on grid for visualization
p1_grid = linspace(0, 10, 50)';
B_grid = bspline_basis(p1_grid, knots, degree);
X_grid = [ones(50, 1), B_grid];
m_hat = X_grid * beta;

% Plot
figure;
plot(p1, y, 'bo', 'DisplayName', 'Data'); hold on;
plot(p1_grid, m_hat, 'r-', 'LineWidth', 2, 'DisplayName', 'B-Spline Fit');
plot(p1, true_m, 'k--', 'DisplayName', 'True Function');
xlabel('Predictor p_1'); ylabel('Blood Flow (y)');
title('B-Spline Regression for Saturating Effect');
legend('show'); grid on;

% Optional: Add linear predictors (Z matrix)
Z = [randn(n, 1), rand(n, 1)]; % Example: 2 linear predictors
X_full = [ones(n, 1), B, Z];
beta_full = X_full \ y;
fprintf('Coefficients (intercept, splines, Z1, Z2): %s\n', num2str(beta_full', '%.3f '));

% Custom B-spline basis function (if needed)
function B = bspline_basis(x, knots, degree)
    t = [min(knots)-degree*eps(max(knots)), knots, max(knots)+degree*eps(max(knots))];
    sp = spmak(t, 1);
    B = spval(sp, x);
    B = B(1:size(x,1), :); % Trim to data size
end
