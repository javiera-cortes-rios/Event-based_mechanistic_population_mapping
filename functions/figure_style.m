function out = figure_style(action,varargin)
switch action
    case 'tokens', out = tokens();
    case 'figure', out = makeFigure(varargin{:});
    case 'axes', out = styleAxes(varargin{:});
    case 'panel', out = panelLabel(varargin{:});
    case 'save', saveFigure(varargin{:}); out = [];
    case 'ramp', out = ramp(varargin{:});
end
end

function S = tokens()
S = struct('font','Arial','fsTick',7,'fsLabel',8,'fsTitle',8,'fsPanel',9,'fsAnnot',7,'lwAxis',0.5,'lwData',1.2,'lwRef',0.6, ...
    'colObserved',[0.72 0.72 0.72],'colGrey',[0.35 0.35 0.35],'colFaint',[0.62 0.62 0.62],'widthDouble',183);
end

function F = makeFigure(widthMM,heightMM)
S = tokens();
F = figure('Color','w','Units','centimeters','Position',[2 2 widthMM/10 heightMM/10]);
set(F,'DefaultAxesFontName',S.font,'DefaultTextFontName',S.font,'DefaultAxesFontSize',S.fsTick,'DefaultTextFontSize',S.fsAnnot);
end

function ax = styleAxes(ax)
S = tokens();
set(ax,'FontName',S.font,'FontSize',S.fsTick,'LineWidth',S.lwAxis,'Box','off','TickDir','out','TickLength',[0.015 0.015], ...
    'XColor',[0.15 0.15 0.15],'YColor',[0.15 0.15 0.15],'Layer','top');
ax.XLabel.FontSize = S.fsLabel;
ax.YLabel.FontSize = S.fsLabel;
ax.Title.FontSize = S.fsTitle;
ax.Title.FontWeight = 'normal';
end

function h = panelLabel(ax,letter,dx,dy)
if nargin < 3 || isempty(dx), dx = -0.055; end
if nargin < 4, dy = 0.045; end
S = tokens();
p = get(ax,'Position');
h = annotation(ancestor(ax,'figure'),'textbox',[p(1)+dx p(2)+p(4)+dy-0.03 0.05 0.03],'String',letter,'FontName',S.font, ...
    'FontSize',S.fsPanel,'FontWeight','bold','EdgeColor','none','HorizontalAlignment','left','VerticalAlignment','bottom','Margin',0);
end

function saveFigure(F,figDir,name)
if ~exist(figDir,'dir'), mkdir(figDir); end
for a = findall(F,'Type','axes')', a.Toolbar.Visible = 'off'; end
drawnow;
exportgraphics(F,fullfile(figDir,[name '.png']),'Resolution',600,'BackgroundColor','white');
exportgraphics(F,fullfile(figDir,[name '.pdf']),'ContentType','vector','BackgroundColor','white');
end

function cm = ramp(base,n)
anchors = [1 1 1; 1 - 0.12*(1 - base); base; 0.72*base];
cm = min(max(interp1([0 0.15 0.65 1],anchors,linspace(0,1,n)','pchip'),0),1);
end
