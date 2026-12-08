rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
dLoss = jsondecode(fileread(fullfile(rootDir,'results','cell_loss_sensitivity.json')));
dTime = jsondecode(fileread(fullfile(rootDir,'results','fig4_timelapse_data.json')));
clases = {'held','site'};
V = struct();
for c = 1:2
    e = dLoss.ICn_retenida.(clases{c});
    [~, o] = sort(arrayfun(@(x) x.supervivencia, e),'descend'); e = e(o);
    V.(clases{c}).removed24 = 100*arrayfun(@(x) x.x24.quitado(1), e);
    V.(clases{c}).H24 = arrayfun(@(x) x.x24.H(1), e);
    V.(clases{c}).H48 = arrayfun(@(x) x.x48.H(1), e);
end
K = dTime.ki67.rows;
U = dTime.ki67.untreated;
S = figure_style('tokens');
W = S.widthDouble; HF = 84; mx = @(v) v/W; my = @(v) v/HF;
F = figure_style('figure',W,HF);
tinta = [0.15 0.15 0.15];
cHeld = [47 127 122]/255; cSite = [0.40 0.40 0.40];
cPal = [149 87 127]/255; cLeftF = [170 213 207]/255; cLeftE = [31 95 91]/255; cStop = [31 95 91]/255; cUnt = [0.45 0.45 0.45];
msz = 4.2;
x0 = 17; gap = 16; wP = (179 - x0 - 2*gap)/3; yP = 36; hP = 40;
xs = x0 + (0:2)*(wP + gap);
letras = 'ABC';
ax = axes('Parent',F,'Position',[mx(xs(1)) my(yP) mx(wP) my(hP)]); hold(ax,'on');
estilos = {'-','--'}; colores = {cHeld, cSite}; marcas = {'o','s'}; rellenos = {cHeld, 'w'};
for c = [2 1]
    X = V.(clases{c});
    ys = {X.H24, X.H48};
    for j = 1:2
        plot(ax,X.removed24,ys{j},estilos{j},'Color',colores{c},'LineWidth',1.0,'Marker',marcas{c},'MarkerSize',msz,'MarkerFaceColor',rellenos{c},'MarkerEdgeColor',colores{c});
    end
end
xlim(ax,[0 30]); set(ax,'XTick',0:10:30); ylim(ax,[0 0.2]); set(ax,'YTick',0:0.05:0.2);
xlabel(ax,'Cells removed by 24 h (%)'); ylabel(ax,'Hellinger distance');
title(ax,'Nocodazole','FontWeight','normal');
figure_style('axes',ax); figure_style('panel',ax,letras(1),-mx(12.5),my(5.5));
YL2 = {[0 100], [0 20]};
titulos = {'24 h', '48 h (model times predicted)'};
for p = 1:2
    hora = 24*p;
    ax = axes('Parent',F,'Position',[mx(xs(1+p)) my(yP) mx(wP) my(hP)]); hold(ax,'on');
    if p == 1
        plot(ax,[0 60],[U U],'--','Color',cUnt,'LineWidth',0.8);
    end
    for r = find([K.hour] == hora)
        x = K(r); t = x.t_model;
        [mk, fc, ec] = estilo_ki67(x, cPal, cLeftF, cLeftE, cStop);
        plot(ax,[t(1) t(3)],[x.mean x.mean],'-','Color',ec,'LineWidth',0.8);
        plot(ax,t(2),x.mean,mk,'MarkerSize',msz+1.2,'MarkerFaceColor',fc,'MarkerEdgeColor',ec,'LineWidth',0.8);
        plot(ax,[t(2) t(2)],[max(x.mean-2*x.sd,0) x.mean+2*x.sd],'-','Color',tinta,'LineWidth',0.8);
    end
    xlim(ax,[0 60]); set(ax,'XTick',0:12:60); ylim(ax,YL2{p});
    xlabel(ax,'Model time since division or exit (h)'); ylabel(ax,'Ki-67+ (%)');
    title(ax,titulos{p},'FontWeight','normal');
    figure_style('axes',ax); figure_style('panel',ax,letras(1+p),-mx(12.5),my(5.5));
end
axk = axes('Parent',F,'Position',[mx(x0-6) my(1.5) mx(179-x0+6) my(19)],'Visible','off'); hold(axk,'on'); xlim(axk,[0 1]); ylim(axk,[0 1]);
fsA = S.fsAnnot; yk = [0.86 0.62 0.38 0.14]; cx = [0.00 0.29 0.70]; L = 0.035;
text(axk,cx(1),1.08,'A (nocodazole, cells removed)','FontSize',fsA,'FontWeight','bold','Color',tinta);
llave_linea(axk,cx(1),yk(1),L,'-',cHeld,'o',cHeld,'held in mitosis',fsA,tinta,msz);
llave_linea(axk,cx(1),yk(2),L,'-',cSite,'s','w','at the resting site',fsA,tinta,msz);
plot(axk,cx(1)+[0 L],[yk(3) yk(3)],'-','Color',tinta,'LineWidth',1.0);
text(axk,cx(1)+L+0.008,yk(3),'24 h','FontSize',fsA,'VerticalAlignment','middle','Color',tinta);
plot(axk,cx(1)+[0 L],[yk(4) yk(4)],'--','Color',tinta,'LineWidth',1.0);
text(axk,cx(1)+L+0.008,yk(4),'48 h','FontSize',fsA,'VerticalAlignment','middle','Color',tinta);
text(axk,cx(2),1.08,'B, C (measured class)','FontSize',fsA,'FontWeight','bold','Color',tinta);
llave_punto(axk,cx(2),yk(1),L,'o','w',cPal,'palbociclib, G1 (low pRB)',fsA,tinta,msz+1.2);
llave_punto(axk,cx(2),yk(2),L,'^',cLeftF,cLeftE,'nocodazole, left mitosis (replicated DNA)',fsA,tinta,msz+1.2);
llave_punto(axk,cx(2),yk(3),L,'s','w',cStop,'nocodazole, stopped in G1 (2N DNA)',fsA,tinta,msz+1.2);
plot(axk,cx(2)+[0 L],[yk(4) yk(4)],'--','Color',cUnt,'LineWidth',0.8);
text(axk,cx(2)+L+0.008,yk(4),'untreated, low pRB, 24 h','FontSize',fsA,'VerticalAlignment','middle','Color',tinta);
text(axk,cx(3),1.08,'B, C (bars)','FontSize',fsA,'FontWeight','bold','Color',tinta);
plot(axk,cx(3)+[0 L],[yk(1) yk(1)],'-','Color',tinta,'LineWidth',0.8);
text(axk,cx(3)+L+0.008,yk(1),'model, 10th–90th percentiles','FontSize',fsA,'VerticalAlignment','middle','Color',tinta);
plot(axk,cx(3)+[L/2 L/2],yk(2)+[-0.09 0.09],'-','Color',tinta,'LineWidth',0.8);
text(axk,cx(3)+L+0.008,yk(2),'measured, mean \pm 2 SD','FontSize',fsA,'VerticalAlignment','middle','Color',tinta);
figure_style('save',F,fullfile(rootDir,'outputs','figures'),'S5_Fig');

function [mk, fc, ec] = estilo_ki67(x, cPal, cLeftF, cLeftE, cStop)
if strcmp(x.drug,'palbociclib'), mk = 'o'; fc = 'w'; ec = cPal;
elseif strcmp(x.model_class,'left mitosis'), mk = '^'; fc = cLeftF; ec = cLeftE;
else, mk = 's'; fc = 'w'; ec = cStop;
end
end

function llave_linea(ax,x,y,L,ls,col,mk,fc,txt,fs,tinta,msz)
plot(ax,x+[0 L],[y y],ls,'Color',col,'LineWidth',1.0);
plot(ax,x+L/2,y,mk,'MarkerSize',msz,'MarkerFaceColor',fc,'MarkerEdgeColor',col);
text(ax,x+L+0.008,y,txt,'FontSize',fs,'VerticalAlignment','middle','Color',tinta);
end

function llave_punto(ax,x,y,L,mk,fc,ec,txt,fs,tinta,msz)
plot(ax,x+L/2,y,mk,'MarkerSize',msz,'MarkerFaceColor',fc,'MarkerEdgeColor',ec,'LineWidth',0.8);
text(ax,x+L+0.008,y,txt,'FontSize',fs,'VerticalAlignment','middle','Color',tinta);
end
