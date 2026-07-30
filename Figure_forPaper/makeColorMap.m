%% ================= UNIVERSAL-NEGATIVE CUSTOM COLORMAPS =================

% Positive colors = signal identity colors
colNE      = [0.4660 0.6740 0.1880];
colCaMKIIa = [0.53 0.30 0.62];
colACh     = [0 0.4470 0.7410];
colCBV     = [255 0 60]/255;

% One shared negative color for all signals
% This prevents negative NE from looking like positive CaMKIIa/ACh/CBV
negColorUniversal = [0.20 0.25 0.35];   % dark blue-gray

% Build colormaps
cmapNE      = makeDivergingColorMap(negColorUniversal,colNE,256);
cmapCaMKIIa = makeDivergingColorMap(negColorUniversal,colCaMKIIa,256);
cmapACh     = makeDivergingColorMap(negColorUniversal,colACh,256);
cmapCBV     = makeDivergingColorMap(negColorUniversal,colCBV,256);

%% ================= SHOW CUSTOM COLORMAPS ===============================

figH = figure('Color','w','Position',[100 100 900 700]);
tlo = tiledlayout(figH,4,1,'TileSpacing','compact','Padding','compact');

gradImg = repmat(linspace(-1,1,256),20,1);

ax = nexttile(tlo);
imagesc(ax,gradImg);
set(ax,'YTick',[]);
clim(ax,[-1 1]);
colormap(ax,cmapNE);
title(ax,'NE: negative = universal dark, positive = NE green','FontWeight','bold');
colorbar(ax);

ax = nexttile(tlo);
imagesc(ax,gradImg);
set(ax,'YTick',[]);
clim(ax,[-1 1]);
colormap(ax,cmapCaMKIIa);
title(ax,'CaMKIIa: negative = universal dark, positive = CaMKIIa purple','FontWeight','bold');
colorbar(ax);

ax = nexttile(tlo);
imagesc(ax,gradImg);
set(ax,'YTick',[]);
clim(ax,[-1 1]);
colormap(ax,cmapACh);
title(ax,'ACh: negative = universal dark, positive = ACh blue','FontWeight','bold');
colorbar(ax);

ax = nexttile(tlo);
imagesc(ax,gradImg);
set(ax,'YTick',[]);
clim(ax,[-1 1]);
colormap(ax,cmapCBV);
title(ax,'CBV: negative = universal dark, positive = CBV red','FontWeight','bold');
colorbar(ax);

sgtitle(tlo,'Universal-negative diverging colormaps','FontWeight','bold');
function cmap = makeDivergingColorMap(negColor,posColor,n)
% Diverging colormap:
% negative values -> universal negative color
% zero            -> white
% positive values -> signal-specific color

if nargin < 3 || isempty(n)
    n = 256;
end

negColor = negColor(:)';
posColor = posColor(:)';

n1 = floor(n/2);
n2 = n - n1;

% negative side: negative color to white
negMap = [ ...
    linspace(negColor(1),1,n1)', ...
    linspace(negColor(2),1,n1)', ...
    linspace(negColor(3),1,n1)' ];

% positive side: white to positive signal color
posMap = [ ...
    linspace(1,posColor(1),n2)', ...
    linspace(1,posColor(2),n2)', ...
    linspace(1,posColor(3),n2)' ];

cmap = [negMap; posMap];
end
%% ================= HOW TO USE IN RASTERS ===============================

% For NE raster:
% colormap(ax,cmapNE);

% For CaMKIIa raster:
% colormap(ax,cmapCaMKIIa);

% For ACh raster:
% colormap(ax,cmapACh);

% For CBV raster:
% colormap(ax,cmapCBV);

% Always use symmetric color limits around zero:
% m = max(abs(signalMat(:)),[],'omitnan');
% clim(ax,[-m m]);