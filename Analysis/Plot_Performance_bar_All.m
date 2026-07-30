%% Plot_Performance_bar_All
% Compare models: NE+CaMK, NE+ACh+CaMK, NE+ACh, NE-only, ACh-only, CaMK-only
clear; close all; clc;

%% ------------------------------- Model list -------------------------------
% file -> expected top-level struct finder is robust (name agnostic)
Models = {
  struct('label','NE+CaMK',      'file','ExtractedParameters.mat',              'color',[0.1216 0.4667 0.7059])  % blue
  struct('label','NE+ACh+CaMK',  'file','ExtractedParameters_NEAChCaMK.mat',    'color',[1.0000 0.4980 0.0549])  % orange
  struct('label','NE+ACh',       'file','ExtractedParameters_NEACh.mat',        'color',[0.1725 0.6275 0.1725])  % green
  struct('label','NE',           'file','ExtractedParameters_NE.mat',           'color',[0.8392 0.1529 0.1569])  % red
  struct('label','ACh',          'file','ExtractedParameters_ACh.mat',          'color',[0.5804 0.4039 0.7412])  % purple
  struct('label','CaMK',         'file','ExtractedParameters_CaMK.mat',         'color',[0.5490 0.3373 0.2941])  % brown
};

% Try loading each model; attach .EP (or empty) and .available flag
for i = 1:numel(Models)
    mdl = Models{i};
    if ~isfile(mdl.file)
        warning('%s not found; skipping %s', mdl.file, mdl.label);
        Models{i}.available = false; Models{i}.EP = [];
        continue;
    end
    S = load(mdl.file);
    EP = pick_struct_from_mat(S);
    if isempty(EP)
        warning('Could not find expected struct inside %s', mdl.file);
        Models{i}.available = false; Models{i}.EP = [];
    else
        Models{i}.available = true;  Models{i}.EP = EP;
    end
end

% Keep only available models
availMask = cellfun(@(m) m.available, Models);
Models = Models(availMask);
if isempty(Models)
    error('No model files were found/loaded.');
end

% Labels for legends (fixes brace-expansion issue)
labels = cellfun(@(s) s.label, Models, 'UniformOutput', false);

%% -------------------------- Conditions / transitions ----------------------
baseTransitions = {'Stimulus','AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
hasWhisk = any(cellfun(@(m) isfield(m.EP,'Whisk'), Models));
hasMove  = any(cellfun(@(m) isfield(m.EP,'Movement'), Models));

transitions = [{'Stimulus'}, baseTransitions(2:end)];
if hasWhisk, transitions = [{'Stimulus','Whisk'}, baseTransitions(2:end)]; end
if hasMove
    if hasWhisk
        transitions = [{'Stimulus','Whisk','Movement'}, baseTransitions(2:end)];
    else
        transitions = [{'Stimulus','Movement'}, baseTransitions(2:end)];
    end
end
transitions = unique(transitions, 'stable');
nCond = numel(transitions);
nM    = numel(Models);

%% -------------------------- Metric getters (robust) -----------------------
get_train = @(EP) struct( ...
    'r',   pick_metric(EP,'Training',{'r_nl','r_lin'}), ...
    'R2',  pick_metric(EP,'Training',{'R2_nl','R2_lin'}), ...
    'AIC', pick_metric(EP,'Training',{'AIC_nl','AIC_lin'}), ...
    'ratio', pick_metric(EP,'Training',{'NE_over_CaMK_nl','NE_over_CaMK_lin'}) ...
    );

get_sleep = @(EP,tag) struct( ...
    'r',   pick_metric(EP,{'Sleep',tag},{'r_nl','r_lin'}), ...
    'R2',  pick_metric(EP,{'Sleep',tag},{'R2_nl','R2_lin'}), ...
    'AIC', pick_metric(EP,{'Sleep',tag},{'AIC_nl','AIC_lin'}), ...
    'ratio', pick_metric(EP,{'Sleep',tag},{'NE_over_CaMK_nl','NE_over_CaMK_lin'}) ...
    );

get_block = @(EP,blk) struct( ...
    'r',   pick_metric(EP,blk,{'r_nl','r_lin'}), ...
    'R2',  pick_metric(EP,blk,{'R2_nl','R2_lin'}), ...
    'AIC', pick_metric(EP,blk,{'AIC_nl','AIC_lin'}), ...
    'ratio', pick_metric(EP,blk,{'NE_over_CaMK_nl','NE_over_CaMK_lin'}) ...
    );

%% -------------------------- Collect metrics per model ---------------------
% Each cell: nM x nCond
R  = nan(nM, nCond);
R2 = nan(nM, nCond);
AIC = nan(nM, nCond);
RATIO = nan(nM, nCond); % only meaningful for models with both NE & CaMK

for m = 1:nM
    EP = Models{m}.EP;
    for i = 1:nCond
        tr = transitions{i};
        switch tr
            case 'Stimulus'
                T = get_train(EP);
                R(m,i)    = T.r;
                R2(m,i)   = T.R2;
                AIC(m,i)  = T.AIC;
                RATIO(m,i)= T.ratio;
            case {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'}
                T = get_sleep(EP, tr);
                R(m,i)    = T.r;
                R2(m,i)   = T.R2;
                AIC(m,i)  = T.AIC;
                RATIO(m,i)= T.ratio;
            case {'Whisk','Movement'}
                if isfield(EP, tr)
                    T = get_block(EP, tr);
                    R(m,i)    = T.r;
                    R2(m,i)   = T.R2;
                    AIC(m,i)  = T.AIC;
                    RATIO(m,i)= T.ratio;
                end
        end
    end
end

%% -------------------------- Plotting layout ------------------------------
figure('Name','Model Comparison: All Models','NumberTitle','off');

% x positions for conditions
condSpacing = 10;   % more spacing since we have many models
startShift  = 6;
xpos = (1:nCond) * condSpacing + startShift;
xlim_all = [min(xpos)-startShift, max(xpos)+startShift];

% model offsets (symmetric around each condition center)
sep = 0.9;  % distance between neighboring model bars at a condition
offsets = ((1:nM) - (nM+1)/2) * sep;

lineW = 8;   % bar thickness

%% --- 1) r-values
subplot(2,2,1); hold on;
h1 = gobjects(1,nM); have1 = false(1,nM);
for m = 1:nM
    for i = 1:nCond
        if ~isnan(R(m,i))
            h = plot([xpos(i)+offsets(m) xpos(i)+offsets(m)], [0 R(m,i)], '-', ...
                'Color', Models{m}.color, 'LineWidth', lineW);
            if ~have1(m), h1(m) = h; have1(m) = true; end
        end
    end
end
xlim(xlim_all);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('r'); title('r-values'); axis square;
legend(h1(have1), labels(have1), 'Location','southwest'); legend boxoff;

%% --- 2) NE/CaMK ratio (only when available)
subplot(2,2,2); hold on;
h2 = gobjects(1,nM); have2 = false(1,nM);
for m = 1:nM
    anyPlotted = false;
    for i = 1:nCond
        if ~isnan(RATIO(m,i)) && isfinite(RATIO(m,i)) && RATIO(m,i)~=0
            h = plot([xpos(i)+offsets(m) xpos(i)+offsets(m)], [0 RATIO(m,i)], '-', ...
                'Color', Models{m}.color, 'LineWidth', lineW);
            anyPlotted = true;
            if ~have2(m), h2(m) = h; have2(m) = true; end
        end
    end
end
xlim(xlim_all);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('NE / CaMK'); title('Contribution ratio (NE over CaMK)'); axis square;
if any(have2)
    legend(h2(have2), labels(have2), 'Location','northwest'); legend boxoff;
else
    text(mean(xlim), mean(ylim), 'Ratio available only for models with NE & CaMK', ...
        'HorizontalAlignment','center');
end

%% --- 3) AIC
subplot(2,2,3); hold on;
h3 = gobjects(1,nM); have3 = false(1,nM);
for m = 1:nM
    for i = 1:nCond
        if ~isnan(AIC(m,i))
            h = plot([xpos(i)+offsets(m) xpos(i)+offsets(m)], [0 AIC(m,i)], '-', ...
                'Color', Models{m}.color, 'LineWidth', lineW);
            if ~have3(m), h3(m) = h; have3(m) = true; end
        end
    end
end
xlim(xlim_all);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('AIC'); title('AIC comparison'); axis square;
legend(h3(have3), labels(have3), 'Location','southwest'); legend boxoff;

%% --- 4) R^2
subplot(2,2,4); hold on;
h4 = gobjects(1,nM); have4 = false(1,nM);
for m = 1:nM
    for i = 1:nCond
        if ~isnan(R2(m,i))
            h = plot([xpos(i)+offsets(m) xpos(i)+offsets(m)], [0 R2(m,i)], '-', ...
                'Color', Models{m}.color, 'LineWidth', lineW);
            if ~have4(m), h4(m) = h; have4(m) = true; end
        end
    end
end
xlim(xlim_all);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('R^2'); title('R^2 comparison'); axis square;
legend(h4(have4), labels(have4), 'Location','southwest'); legend boxoff;

%% ------------------------------- Save outputs -----------------------------
% savefig('Model_Comparison_All.fig');
print('-dpng','-r300','Model_Comparison_bars_All.png');
print('-dpdf','-fillpage','Model_Comparison_bars_All.pdf');
% print('-depsc','-painters','Model_Comparison_All.eps');

%% ============================ Helpers =====================================
function EP = pick_struct_from_mat(S)
% Try common names first; otherwise pick the first struct with a 'Training' field
EP = [];
candidates = {'ExtractedParameters',...
              'ExtractedParameters_NEAChCaMK','ExtractedParameters_NEACh',...
              'ExtractedParameters_NE','ExtractedParameters_ACh','ExtractedParameters_CaMK',...
              'Model_NE_CaMK','Model_NE_ACh_CaMK','Model_NE_ACh','Model_NE','Model_ACh','Model_CaMK'};
for k = 1:numel(candidates)
    if isfield(S, candidates{k}) && isstruct(S.(candidates{k}))
        EP = S.(candidates{k}); return;
    end
end
% Fall back: first top-level struct that looks like our container (has Training or Fit)
f = fieldnames(S);
for k = 1:numel(f)
    val = S.(f{k});
    if isstruct(val) && (isfield(val,'Training') || isfield(val,'Fit') || isfield(val,'Sleep'))
        EP = val; return;
    end
end
end

function v = pick_metric(EP, path, fields)
% EP: struct; path: 'Stimulus' or {'Sleep','AWAKEtoNREM'} or a block name
% fields: preference-ordered list of metric names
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
            v = S.(fn); return;
        end
    end
end
