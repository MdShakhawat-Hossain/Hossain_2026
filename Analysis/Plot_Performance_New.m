%% Model Comparison: (NE+CaMK) vs (NE+CaMK+ACh)
clear; close all; clc;

% -------------------------------------------------------------
% File names (as you saved them)
%   ExtractedParameters.mat         -> NE + CaMK
%   ExtractedParameters_ACh.mat     -> NE + CaMK + ACh
% -------------------------------------------------------------
fn_NE_CaMK   = 'ExtractedParameters.mat';
fn_NE_AChCa  = 'ExtractedParameters_NEAChCaMK.mat';

if ~exist(fn_NE_CaMK,'file'),  error('%s not found.', fn_NE_CaMK); end
if ~exist(fn_NE_AChCa,'file'), error('%s not found.', fn_NE_AChCa); end

S1 = load(fn_NE_CaMK);   % expect ExtractedParameters
S2 = load(fn_NE_AChCa);  % expect ExtractedParameters_ACh

% Allow flexible variable names (common in your runs)
if isfield(S1,'ExtractedParameters')
    EP1 = S1.ExtractedParameters;                % NE + CaMK
elseif isfield(S1,'Model_NE_CaMK')
    EP1 = S1.Model_NE_CaMK;                      % fallback naming
else
    error('Could not find ExtractedParameters in %s', fn_NE_CaMK);
end

if isfield(S2,'ExtractedParameters_NEAChCaMK')
    EP2 = S2.ExtractedParameters_NEAChCaMK;            % NE + CaMK + ACh
elseif isfield(S2,'ExtractedParameters')
    EP2 = S2.ExtractedParameters;                % fallback naming
elseif isfield(S2,'Model_NE_ACh_CaMK')
    EP2 = S2.Model_NE_ACh_CaMK;                  % fallback naming
else
    error('Could not find ExtractedParameters_ACh in %s', fn_NE_AChCa);
end

% -------------------------------------------------------------
% Build condition list:
%  Always include Training (Stimulus) and sleep transitions.
%  Add Whisk and Movement only if present in either model.
%  (You asked not to include Opto.)
% -------------------------------------------------------------
baseTransitions = {'Stimulus','AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
maybeBlocks = {};
if isfield(EP1,'Whisk') || isfield(EP2,'Whisk'),       maybeBlocks{end+1} = 'Whisk';    end
if isfield(EP1,'Movement') || isfield(EP2,'Movement'), maybeBlocks{end+1} = 'Movement'; end

transitions = [ {'Stimulus'}, maybeBlocks, baseTransitions(2:end) ];
% To avoid duplicates if someone saved sleep transitions in a different order:
transitions = unique(transitions, 'stable');
nCond = numel(transitions);

% -------------------------------------------------------------
% Preallocate result vectors
% -------------------------------------------------------------
% Preallocate
r_NE_CaMK       = nan(1,nCond);
R2_NE_CaMK      = nan(1,nCond);
AIC_NE_CaMK     = nan(1,nCond);
ratio_NE_CaMK   = nan(1,nCond);    

r_NE_ACh_CaMK   = nan(1,nCond);
R2_NE_ACh_CaMK  = nan(1,nCond);
AIC_NE_ACh_CaMK = nan(1,nCond);
ratio_NE_ACh_CaMK = nan(1,nCond); 


% -------------------------------------------------------------
% Helpers to robustly fetch metrics (prefer *_nl, fallback *_lin)
% -------------------------------------------------------------
get_train = @(EP) struct( ...
    'r',   pick_metric(EP,'Training',{'r_nl','r_lin'}), ...
    'R2',  pick_metric(EP,'Training',{'R2_nl','R2_lin'}), ...
    'AIC', pick_metric(EP,'Training',{'AIC_nl','AIC_lin'}), ...
    'ratioNECa', pick_metric(EP,'Training',{'NE_over_CaMK_nl','NE_over_CaMK_lin'}) ...
    );

get_sleep = @(EP,tag) struct( ...
    'r',   pick_metric(EP,{'Sleep',tag},{'r_nl','r_lin'}), ...
    'R2',  pick_metric(EP,{'Sleep',tag},{'R2_nl','R2_lin'}), ...
    'AIC', pick_metric(EP,{'Sleep',tag},{'AIC_nl','AIC_lin'}), ...
    'ratioNECa', pick_metric(EP,{'Sleep',tag},{'NE_over_CaMK_nl','NE_over_CaMK_lin'}) ...
    );

get_block = @(EP,blk) struct( ...
    'r',   pick_metric(EP,blk,{'r_nl','r_lin'}), ...
    'R2',  pick_metric(EP,blk,{'R2_nl','R2_lin'}), ...
    'AIC', pick_metric(EP,blk,{'AIC_nl','AIC_lin'}), ...
    'ratioNECa', pick_metric(EP,blk,{'NE_over_CaMK_nl','NE_over_CaMK_lin'}) ...
    );

% -------------------------------------------------------------
% Collect metrics for each condition
% -------------------------------------------------------------
for i = 1:nCond
    tr = transitions{i};

    switch tr
        case 'Stimulus'  % Training
            T1 = get_train(EP1);
            T2 = get_train(EP2);
            r_NE_CaMK(i)       = T1.r;
            R2_NE_CaMK(i)      = T1.R2;
            AIC_NE_CaMK(i)     = T1.AIC;
            ratio_NE_CaMK(i)   = T1.ratioNECa;   

            r_NE_ACh_CaMK(i)   = T2.r;
            R2_NE_ACh_CaMK(i)  = T2.R2;
            AIC_NE_ACh_CaMK(i) = T2.AIC;
            ratio_NE_ACh_CaMK(i) = T2.ratioNECa;   


        case {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'}
            S1 = get_sleep(EP1, tr);
            S2 = get_sleep(EP2, tr);


            r_NE_CaMK(i)       = S1.r;
            R2_NE_CaMK(i)      = S1.R2;
            AIC_NE_CaMK(i)     = S1.AIC;
            ratio_NE_CaMK(i)   = S1.ratioNECa;
            
            r_NE_ACh_CaMK(i)   = S2.r;
            R2_NE_ACh_CaMK(i)  = S2.R2;
            AIC_NE_ACh_CaMK(i) = S2.AIC;
            ratio_NE_ACh_CaMK(i) = S2.ratioNECa;


        case {'Whisk','Movement'}
            % Include only if present in either structure
            if strcmp(tr,'Whisk') && ~(isfield(EP1,'Whisk') || isfield(EP2,'Whisk')), continue; end
            if strcmp(tr,'Movement') && ~(isfield(EP1,'Movement') || isfield(EP2,'Movement')), continue; end

            B1 = get_block(EP1, tr);
            B2 = get_block(EP2, tr);
            r_NE_CaMK(i)       = B1.r;
            R2_NE_CaMK(i)      = B1.R2;
            AIC_NE_CaMK(i)     = B1.AIC;
            ratio_NE_CaMK(i)   = B1.ratioNECa;

            r_NE_ACh_CaMK(i)   = B2.r;
            R2_NE_ACh_CaMK(i)  = B2.R2;
            AIC_NE_ACh_CaMK(i) = B2.AIC;
            ratio_NE_ACh_CaMK(i) = B2.ratioNECa; 

    end
end

% -------------------------------------------------------------
% Colors (colorblind-friendly)
% -------------------------------------------------------------
COL_BLUE   = [0.1216 0.4667 0.7059];  % NE+CaMK
COL_ORANGE = [1.0000 0.4980 0.0549];  % NE+CaMK+ACh

% -------------------------------------------------------------
% Plot figure: 4 panels, using "thick line bars" (your style)
% -------------------------------------------------------------
figure('Name','Model Comparison: NE+CaMK vs NE+CaMK+ACh','NumberTitle','off');

offset = 1.5;        % separation between the two models at each condition
condSpacing = 8;     % spacing between conditions
startShift = 5;      % spacing from y-axis
xpos = (1:nCond) * condSpacing + startShift;  % condition centers
xlim_all = [min(xpos)-startShift, max(xpos)+startShift];

% --- 1) r-values
subplot(2,2,1); hold on;
h1 = gobjects(1,2); % for legend
for i = 1:nCond
    if ~isnan(r_NE_CaMK(i))
        p1 = plot([xpos(i)-offset xpos(i)-offset], [0 r_NE_CaMK(i)], '-', 'Color', COL_BLUE, 'LineWidth', 12);
        if i==1, h1(1) = p1; end
    end
    if ~isnan(r_NE_ACh_CaMK(i))
        p2 = plot([xpos(i)+offset xpos(i)+offset], [0 r_NE_ACh_CaMK(i)], '-', 'Color', COL_ORANGE, 'LineWidth', 12);
        if i==1, h1(2) = p2; end
    end
end
xlim(xlim_all);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('r'); title('r-values'); axis square;
legend(h1, {'NE+CaMK','NE+CaMK+ACh'}, 'Location','northwest'); legend boxoff;

% --- 2) NE/CaMK ratio (both models)
subplot(2,2,2); hold on;
h2 = gobjects(1,2);
for i = 1:nCond
    if ~isnan(ratio_NE_CaMK(i))
        p1 = plot([xpos(i)-offset xpos(i)-offset], [0 ratio_NE_CaMK(i)], '-', ...
            'Color', COL_BLUE, 'LineWidth', 12);
        if i==1, h2(1) = p1; end
    end
    if ~isnan(ratio_NE_ACh_CaMK(i))
        p2 = plot([xpos(i)+offset xpos(i)+offset], [0 ratio_NE_ACh_CaMK(i)], '-', ...
            'Color', COL_ORANGE, 'LineWidth', 12);
        if i==1, h2(2) = p2; end
    end
end
xlim(xlim_all);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('NE / CaMK');
title('Contribution ratio (NE over CaMK)');
legend(h2, {'NE+CaMK','NE+CaMK+ACh'}, 'Location','northwest'); legend boxoff;
axis square;

% --- 3) AIC
subplot(2,2,3); hold on;
h3 = gobjects(1,2);
for i = 1:nCond
    if ~isnan(AIC_NE_CaMK(i))
        p1 = plot([xpos(i)-offset xpos(i)-offset], [0 AIC_NE_CaMK(i)], '-', 'Color', COL_BLUE, 'LineWidth', 12);
        if i==1, h3(1) = p1; end
    end
    if ~isnan(AIC_NE_ACh_CaMK(i))
        p2 = plot([xpos(i)+offset xpos(i)+offset], [0 AIC_NE_ACh_CaMK(i)], '-', 'Color', COL_ORANGE, 'LineWidth', 12);
        if i==1, h3(2) = p2; end
    end
end
xlim(xlim_all);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('AIC'); title('AIC comparison'); axis square;
legend(h3, {'NE+CaMK','NE+CaMK+ACh'}, 'Location','southwest'); legend boxoff;

% --- 4) R^2
subplot(2,2,4); hold on;
h4 = gobjects(1,2);
for i = 1:nCond
    if ~isnan(R2_NE_CaMK(i))
        p1 = plot([xpos(i)-offset xpos(i)-offset], [0 R2_NE_CaMK(i)], '-', 'Color', COL_BLUE, 'LineWidth', 12);
        if i==1, h4(1) = p1; end
    end
    if ~isnan(R2_NE_ACh_CaMK(i))
        p2 = plot([xpos(i)+offset xpos(i)+offset], [0 R2_NE_ACh_CaMK(i)], '-', 'Color', COL_ORANGE, 'LineWidth', 12);
        if i==1, h4(2) = p2; end
    end
end
xlim(xlim_all);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('R^2'); title('R^2 comparison'); axis square;
legend(h4, {'NE+CaMK','NE+CaMK+ACh'}, 'Location','southwest'); legend boxoff;

% -------------------------------------------------------------
% Save figure
% -------------------------------------------------------------
% savefig('Model_Comparison_bars_twomodel.fig');
print('-dpdf','-fillpage','Model_Comparison_bars_twomodel_everything.pdf');
print('-dpng','-r300','Model_Comparison_bars_twomodel_everything.png');
% print('-depsc','-painters','Model_Comparison_bars_twomodel.eps');   
%% ===================== Helpers =====================

function v = pick_metric(EP, path, fields)

    if ischar(path), path = {path}; end
    S = EP;
    for k = 1:numel(path)
        if isstruct(S) && isfield(S, path{k})
            S = S.(path{k});
        else
            v = NaN; return;
        end
    end
    v = NaN;
    for f = 1:numel(fields)
        fn = fields{f};
        if isfield(S, fn) && isnumeric(S.(fn)) && isscalar(S.(fn)) && isfinite(S.(fn))
            v = S.(fn);
            return;
        end
    end
end
