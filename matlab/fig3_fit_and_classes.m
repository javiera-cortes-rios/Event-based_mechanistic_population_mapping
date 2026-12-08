rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
f = load(fullfile(rootDir,'results','fig3_envelope.mat'));
S = figure_style('tokens');
colP = [149 87 127]/255; colN = [47 127 122]/255; tinta = [0.15 0.15 0.15]; gL = [0.60 0.60 0.60];
fsA = S.fsAnnot; AL = 0.13; AD = 0.34;
HF = 182; mm = @(v) v/HF;
F = figure_style('figure',S.widthDouble,HF);
xs = [0.085 0.580]; wp = 0.385; hp = mm(25);
ys = [mm(147) mm(106)];
yMaxD = [0.60 0.60 0.90 0.90];
ax = axes('Parent',F,'Position',[xs(1) ys(1) wp hp]);
distPanel(ax,f.p_obs24,f.p_sd24,f.p_lo24,f.p_hi24,f.p_lop24,f.p_hip24,f.p_b24,colP,sprintf('Palbociclib, 24 h fit (H %.3f)',f.p_H24),yMaxD(1),AL,AD,false);
figure_style('panel',ax,'A',[],0.045);
ax = axes('Parent',F,'Position',[xs(2) ys(1) wp hp]);
distPanel(ax,f.n_obs24,f.n_sd24,f.n_lo24,f.n_hi24,f.n_lop24,f.n_hip24,f.n_b24,colN,sprintf('Nocodazole, 24 h fit (H %.3f)',f.n_H24),yMaxD(2),AL,AD,false);
figure_style('panel',ax,'B',[],0.045);
ax = axes('Parent',F,'Position',[xs(1) ys(2) wp hp]);
distPanel(ax,f.p_obs48,f.p_sd48,f.p_lo48,f.p_hi48,f.p_lop48,f.p_hip48,f.p_b48,colP,sprintf('Palbociclib, 48 h prediction (H %.3f)',f.p_H48),yMaxD(3),AL,AD,true);
figure_style('panel',ax,'C',[],0.045);
ax = axes('Parent',F,'Position',[xs(2) ys(2) wp hp]);
distPanel(ax,f.n_obs48,f.n_sd48,f.n_lo48,f.n_hi48,f.n_lop48,f.n_hip48,f.n_b48,colN,sprintf('Nocodazole, 48 h prediction (H %.3f)',f.n_H48),yMaxD(4),AL,AD,true);
figure_style('panel',ax,'D',[],0.045);
t = double(f.horas(:));
filas = {struct('nom','Palbociclib','col',colP,'y',double(f.p_y),'lo',double(f.p_lo),'hi',double(f.p_hi),'loE',double(f.p_loE),'hiE',double(f.p_hiE), ...
                'd24',double(f.p_dato24(:)'),'s24',double(f.p_sdc24(:)'),'d48',double(f.p_dato48(:)'),'s48',double(f.p_sdc48(:)')), ...
         struct('nom','Nocodazole','col',colN,'y',double(f.n_y),'lo',double(f.n_lo),'hi',double(f.n_hi),'loE',double(f.n_loE),'hiE',double(f.n_hiE), ...
                'd24',double(f.n_dato24(:)'),'s24',double(f.n_sdc24(:)'),'d48',double(f.n_dato48(:)'),'s48',double(f.n_sdc48(:)'))};
YL = {[50 100; 0 50; 0 3.5], [0 100; 0 50; 0 100]};
YLAB = {'pRB low (%)', 'pRB high (%)', 'pHH3+ (%)'};
x0 = 0.095; xR = xs(2) + wp; g = 0.092; w = (xR - x0 - 2*g)/3; hc = mm(23); yc = [mm(61) mm(25)];
letras = 'EFGHIJ';
for r = 1:2
    fl = filas{r};
    axr = axes('Parent',F,'Position',[0.0 yc(r) 0.02 hc],'Visible','off'); xlim(axr,[0 1]); ylim(axr,[0 1]);
    text(axr,0.5,0.5,fl.nom,'Rotation',90,'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',S.fsLabel, ...
        'FontWeight','bold','Color',fl.col);
    for c = 1:3
        ax = axes('Parent',F,'Position',[x0 + (c-1)*(w+g) yc(r) w hc]); hold(ax,'on');
        yl = YL{r}(c,:);
        patch(ax,[t; flipud(t)],[fl.loE(:,c); flipud(fl.hiE(:,c))],fl.col,'FaceAlpha',AL,'EdgeColor','none');
        patch(ax,[t; flipud(t)],[fl.lo(:,c); flipud(fl.hi(:,c))],fl.col,'FaceAlpha',AD,'EdgeColor','none');
        plot(ax,t,fl.y(:,c),'-','Color',fl.col,'LineWidth',1.3);
        plot(ax,[24 24],yl,':','Color',gL,'LineWidth',0.7);
        errorbar(ax,24,fl.d24(c),min(2*fl.s24(c),fl.d24(c)),2*fl.s24(c),'o','Color','k','MarkerFaceColor','k','MarkerSize',3.6,'LineWidth',0.8,'CapSize',3,'Clipping','off');
        errorbar(ax,48,fl.d48(c),min(2*fl.s48(c),fl.d48(c)),2*fl.s48(c),'o','Color','k','MarkerFaceColor','k','MarkerSize',3.6,'LineWidth',0.8,'CapSize',3,'Clipping','off');
        xlim(ax,[0 48]); ylim(ax,yl); set(ax,'XTick',0:12:48);
        ylabel(ax,YLAB{c});
        if r == 2, xlabel(ax,'Time after treatment (h)'); end
        figure_style('axes',ax); figure_style('panel',ax,letras(3*(r-1)+c),-0.03,0.055);
    end
end
axk = axes('Parent',F,'Position',[0.06 0 0.92 mm(14)],'Visible','off'); hold(axk,'on'); xlim(axk,[0 1]); ylim(axk,[0 1]);
g3 = [0.30 0.30 0.30];
y1 = 0.82; y2 = 0.50; y3 = 0.18;
patch(axk,[0 0.025 0.025 0],y1+[-0.09 -0.09 0.09 0.09],S.colObserved,'EdgeColor','none'); text(axk,0.032,y1,'A-D: observed, mean \pm 2 SD of three replicates','FontSize',fsA,'VerticalAlignment','middle','Color',tinta);
errorbar(axk,0.012,y2,0.08,'o','Color','k','MarkerFaceColor','k','MarkerSize',3.6,'LineWidth',0.8,'CapSize',3); text(axk,0.032,y2,'E-J: replicates, mean \pm 2 SD','FontSize',fsA,'VerticalAlignment','middle','Color',tinta);
plot(axk,[0.47 0.50],[y1 y1],'-','Color',g3,'LineWidth',1.3); text(axk,0.507,y1,'best-fitting parameter set','FontSize',fsA,'VerticalAlignment','middle','Color',tinta);
patch(axk,[0.47 0.495 0.495 0.47],y2+[-0.09 -0.09 0.09 0.09],g3,'FaceAlpha',AD,'EdgeColor','none'); text(axk,0.502,y2,'compatible parameter sets, estimated ODE parameters','FontSize',fsA,'VerticalAlignment','middle','Color',tinta);
patch(axk,[0.47 0.495 0.495 0.47],y3+[-0.09 -0.09 0.09 0.09],g3,'FaceAlpha',AL,'EdgeColor','none'); text(axk,0.502,y3,'compatible parameter sets, sampled ODE sets (prediction envelope)','FontSize',fsA,'VerticalAlignment','middle','Color',tinta);
figure_style('save',F,fullfile(rootDir,'outputs','figures'),'Fig3');

function distPanel(ax,obs,sd,lo,hi,lop,hip,best,color,ttl,yMax,aL,aD,conX)
S = figure_style('tokens');
hold(ax,'on');
obs = obs(:); sd = sd(:); lo = lo(:); hi = hi(:); lop = lop(:); hip = hip(:); best = best(:); n = numel(obs); b = (1:n)';
bar(ax,b,obs,1.0,'FaceColor',S.colObserved,'EdgeColor','none');
errorbar(ax,b,obs,min(2*sd,obs),2*sd,'LineStyle','none','Color',S.colGrey,'LineWidth',0.5,'CapSize',0);
xe = [b-0.5 b+0.5]'; xe = xe(:);
patch(ax,[xe; flipud(xe)],[repelem(lo,2); flipud(repelem(hi,2))],color,'FaceAlpha',aL,'EdgeColor','none');
patch(ax,[xe; flipud(xe)],[repelem(lop,2); flipud(repelem(hip,2))],color,'FaceAlpha',aD,'EdgeColor','none');
stairs(ax,[b-0.5; n+0.5],[best; best(end)],'-','Color',color,'LineWidth',S.lwData);
xlim(ax,[0.5 n+0.5]); xticks(ax,[1 5 10 15 20 25 30]); ylim(ax,[0 yMax]);
if conX, xlabel(ax,'Bin of cell-cycle time (30 bins over the cycle)'); else, set(ax,'XTickLabel',[]); end
ylabel(ax,'Share of cells'); title(ax,ttl,'FontWeight','normal');
figure_style('axes',ax);
end
