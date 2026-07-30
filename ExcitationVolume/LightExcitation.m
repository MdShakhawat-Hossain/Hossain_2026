%% Optogenetic Simulation: LOCAL ZOOM with Width Scale Bar
clear; clc; 
% close all;

% ==========================================
% STEP 1: INPUT PARAMETERS
% ==========================================
fiber_dia_um = 220;      
NA = 0.50;               
power_mw = 8;            
n_tissue = 1.36;         
mu = 11.2; % Green
% mu = 8.0; % red
threshold = 1;   
wavelength = 470;

% ==========================================
% STEP 2: CALCULATE EXCITATION GEOMETRY
% ==========================================
r0 = (fiber_dia_um / 2) / 1000; % mm
theta = asin(NA / n_tissue); 
tan_theta = tan(theta);
rho = r0 / tan_theta; 
I0 = power_mw / (pi * r0^2);

% Find max depth (z_max)
z_max = 0;
for z = 0:0.001:1.5
    Iz = I0 * (rho^2 / (z + rho)^2) * exp(-mu * z);
    if Iz >= threshold, z_max = z; else, break; end
end

% Calculate max radius and diameter at base
r_max = r0 + z_max * tan_theta; 
d_max_um = (r_max * 2) * 1000;
volume = (1/3) * pi * z_max * (r0^2 + r0*r_max + r_max^2);

% ==========================================
% STEP 3: HIGH-RES 3D VISUALIZATION
% ==========================================
figure('Color', 'w', 'Name', 'Local Zoom with Width Bar');
hold on;

% 3A. Fiber Cannula (Bottom 0.5mm)
[xf, yf, zf] = cylinder(r0, 100);
zf_len = 0.5;
surf(xf, yf, zf * zf_len, 'FaceColor', [0.4 0.4 0.4], 'EdgeColor', 'none');
fill3(xf(1,:), yf(1,:), zeros(1, size(xf,2)), [0.2 0.2 0.2]); 

% 3B. Excitation Cone (Downwards)
[xc, yc, zc] = cylinder([r0, r_max], 100);
zc = -zc * z_max; 
surf(xc, yc, zc, 'FaceColor', [0 0.25 1], 'EdgeColor', 'none', 'FaceAlpha', 0.6); % for green
% surf(xc, yc, zc, 'FaceColor', [0 1 0], 'EdgeColor', 'none', 'FaceAlpha', 0.6); % for Red

% ==========================================
% STEP 4: SCALE BARS (Depth and Width)
% ==========================================
% Depth Bar (Vertical)
line([r_max+0.1 r_max+0.1], [0 0], [0 -z_max], 'Color', 'k', 'LineWidth', 2);
text(r_max+0.12, 0, -z_max/2, sprintf('Depth: %dum', round(z_max*1000)), 'FontWeight', 'bold');

% Width Bar (Horizontal at the widest point)
line([-r_max r_max], [0 0], [-z_max -z_max], 'Color', [0.8 0 0], 'LineWidth', 2.5);
text(0, 0, -z_max - 0.05, sprintf('Max Width: %dum', round(d_max_um)), ...
    'HorizontalAlignment', 'center', 'Color', [0.8 0 0], 'FontWeight', 'bold');

% ==========================================
% STEP 5: FORMATTING
% ==========================================
view(3); axis equal; grid on;
xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Depth from Tip (mm)');
title('Excitation Cone Geometry');
subtitle(sprintf('Fiber: %dum | LED:%dnm | Power: %dmW', fiber_dia_um, wavelength, power_mw));
grid off
camlight; lighting gouraud;