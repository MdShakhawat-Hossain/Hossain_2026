%% Example ternary (triangle) probability cloud - single file
clear; close all; clc;

n = 8000;

% Fake probabilities (Dirichlet-like): gamma draws then normalize
g1 = gamrnd(4,1,n,1);   % Awake
g2 = gamrnd(3,1,n,1);   % NREM
g3 = gamrnd(1,1,n,1);   % REM
P  = [g1 g2 g3];
P  = P ./ sum(P,2);

pA = P(:,1); pN = P(:,2); pR = P(:,3);

% Convert to XY in equilateral triangle
[x,y] = ternaryXY(pA,pN,pR);

% Plot
figure('Color','w'); hold on;

% Triangle outline: Awake=(0,0), NREM=(1,0), REM=(0.5,sqrt(3)/2)
V = [0 0; 1 0; 0.5 sqrt(3)/2; 0 0];
plot(V(:,1), V(:,2), 'k-', 'LineWidth', 1.5);

scatter(x, y, 6, 'filled', 'MarkerFaceAlpha', 0.15, 'MarkerEdgeAlpha', 0);

text(0, 0, '  Awake (p_A=1)', 'FontSize', 12, 'HorizontalAlignment','left',  'VerticalAlignment','top');
text(1, 0, 'NREM (p_N=1)  ',  'FontSize', 12, 'HorizontalAlignment','right', 'VerticalAlignment','top');
text(0.5, sqrt(3)/2, 'REM (p_R=1)', 'FontSize', 12, 'HorizontalAlignment','center','VerticalAlignment','bottom');

axis equal off;
title('Example ternary probability cloud (Awake, NREM, REM)');

%% -------- local function (MUST be in same file, below script) --------
function [x,y] = ternaryXY(pA,pN,pR)
    % Normalize each row to sum=1
    P = [pA(:) pN(:) pR(:)];
    good = all(isfinite(P),2) & all(P>=0,2) & sum(P,2)>0;
    P = P(good,:);
    P = P ./ sum(P,2);

    pN = P(:,2);
    pR = P(:,3);

    % Equilateral mapping
    x = pN + 0.5*pR;
    y = (sqrt(3)/2)*pR;
end
