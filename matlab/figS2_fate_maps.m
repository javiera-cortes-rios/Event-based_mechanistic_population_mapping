rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
H = load(fullfile(rootDir,'results','fate_heterogeneity.mat'));
K = load(fullfile(rootDir,'results','fate_classes.mat'));
S = figure_style('tokens');
colP = [149 87 127]/255; colN = [47 127 122]/255;
gris = [205 205 205];
cP = [149 87 127; 214 170 199; gris; 182 129 163; 255 255 255]/255;
cN = [31 95 91; 255 255 255; gris; 102 166 160; 190 221 218]/255;
F = figure_style('figure',S.widthDouble,181);
xs = [0.10 0.52]; wp = 0.26; ws = 0.04;
yM = [0.7736 0.4918]; hM = 0.1768; yD = 0.2100; hD = 0.1768;
zz = H.p_z(:)'; pz = H.p_pz(:)'; fase = H.p_fase(:)';
zin = find(cumsum(pz) > 0.0005 & cumsum(pz) < 0.9995); zl = [zz(max(1,zin(1)-6)) zz(min(numel(zz),zin(end)+6))];
for k = 1:2
    hor = 24*k;
    ax = axes('Parent',F,'Position',[xs(k) yM(1) wp hM]); hold(ax,'on');
    Y = K.(sprintf('p_%d_mapa',hor));
    [~,cl] = max(Y,[],1); cl = squeeze(cl);
    image(ax,fase,zz,ind2rgb(cl',cP)); set(ax,'YDir','normal'); xlim(ax,[0 1]); ylim(ax,zl);
    for a = H.A(:)', plot(ax,[a a],zl,':','Color',[1 1 1],'LineWidth',0.6); end
    xlabel(ax,'Phase at treatment onset (cycles)'); ylabel(ax,'Sensitivity z');
    if k == 1, title(ax,'Palbociclib, 24 h (inferred)','FontWeight','normal'); else, title(ax,'Palbociclib, 48 h (predicted)','FontWeight','normal'); end
    figure_style('axes',ax); figure_style('panel',ax,char('A'+k-1));
    ax2 = axes('Parent',F,'Position',[xs(k)+wp+0.006 yM(1) ws hM]); hold(ax2,'on');
    fill(ax2,[0 pz/max(pz) 0],[zz(1) zz zz(end)],colP,'FaceAlpha',0.35,'EdgeColor',colP,'LineWidth',S.lwRef);
    ylim(ax2,zl); xlim(ax2,[0 1.1]); set(ax2,'XTick',[],'YTickLabel',[]); title(ax2,'p(z)','FontWeight','normal');
    figure_style('axes',ax2);
end
fn = H.n_fase(:)'; Hs = H.n_espera_h(:)';
for k = 1:2
    hor = 24*k;
    ax = axes('Parent',F,'Position',[xs(k) yM(2) wp hM]); hold(ax,'on');
    Y = H.(sprintf('n_%d_mapa_espera',hor)); [~,cl] = max(Y,[],1); cl = squeeze(cl);
    image(ax,fn,Hs,ind2rgb(cl',cN)); set(ax,'YDir','normal'); xlim(ax,[0 1]); ylim(ax,[min(Hs) max(Hs)]);
    for a = H.A(:)', plot(ax,[a a],[min(Hs) max(Hs)],':','Color',[1 1 1],'LineWidth',0.6); end
    xlabel(ax,'Phase at treatment onset (cycles)'); ylabel(ax,'Time held in mitosis (h)');
    if k == 1, title(ax,'Nocodazole, 24 h (inferred)','FontWeight','normal'); else, title(ax,'Nocodazole, 48 h (predicted)','FontWeight','normal'); end
    figure_style('axes',ax); figure_style('panel',ax,char('C'+k-1));
    ax2 = axes('Parent',F,'Position',[xs(k)+wp+0.006 yM(2) ws hM]); hold(ax2,'on');
    tt = H.n_espera_t(:)'; dd = H.n_espera_dens(:)'; mmk = tt <= max(Hs);
    fill(ax2,[0 dd(mmk)/max(dd(mmk)) 0],[tt(find(mmk,1)) tt(mmk) tt(find(mmk,1,'last'))],colN,'FaceAlpha',0.35,'EdgeColor',colN,'LineWidth',S.lwRef);
    ylim(ax2,[min(Hs) max(Hs)]); xlim(ax2,[0 1.1]); set(ax2,'XTick',[],'YTickLabel',[]); title(ax2,'p(hold)','FontWeight','normal');
    figure_style('axes',ax2);
end
hh = double(K.horas(:)');
nomG = {'early G1','late G1','G1/S','S/G2, M'}; gap = 1.6;
orden = [1 2 5 4 3];
for d = 1:2
    if d == 1, GL = double(K.p_GL); Gw = double(K.p_Gw(:)'); col = cP; ttl = 'Palbociclib';
    else,      GL = double(K.n_GL); Gw = double(K.n_Gw(:)'); col = cN; ttl = 'Nocodazole'; end
    Gw = 100*Gw/sum(Gw);
    ax = axes('Parent',F,'Position',[xs(d) yD wp+0.006+ws hD]); hold(ax,'on');
    top = 100 + 3*gap; yc = zeros(1,4);
    xlim(ax,[0 48]); ylim(ax,[0 top]);
    for g = 1:4
        y1 = top - sum(Gw(1:g-1)) - (g-1)*gap; y0 = y1 - Gw(g); yc(g) = (y0 + y1)/2;
        Q = squeeze(GL(g,:,:)); Q = 100*Q./sum(Q,2);
        cum = y0 + Gw(g)*cumsum(Q(:,orden),2)/100;
        for j = numel(orden):-1:1
            if all(Q(:,orden(j)) < 1e-9), continue; end
            fill(ax,[hh fliplr(hh)],[y0*ones(1,numel(hh)) fliplr(cum(:,j)')],col(orden(j),:),'EdgeColor','none');
        end
    end
    plot(ax,[24 24],[0 top],':','Color',[0 0 0],'LineWidth',S.lwRef);
    set(ax,'XTick',0:12:48,'YTick',fliplr(yc),'YTickLabel',fliplr(nomG));
    xlabel(ax,'Time after treatment (h)'); ylabel(ax,'Phase at treatment onset');
    title(ax,ttl,'FontWeight','normal');
    figure_style('axes',ax); figure_style('panel',ax,char('E'+d-1));
end
nomC = {['pRB low ' char(8212) ' has not divided'], ['pRB low ' char(8212) ' daughter of a division'], 'pRB high (G1/S or S/G2)', ...
        'pHH3+ (mitosis)', ['pRB low ' char(8212) ' left mitosis without dividing']};
existe = [1 1; 1 0; 1 1; 1 1; 0 1];
axl = axes('Parent',F,'Position',[0 0.004 1 0.138],'Visible','off'); hold(axl,'on');
xlim(axl,[0 1]); ylim(axl,[0 1]);
xN = 0.375; xc = [0.215 0.315]; dy = 0.165; y0 = 0.90;
text(axl,xc(1),y0,'palbociclib','FontSize',S.fsAnnot,'HorizontalAlignment','center','VerticalAlignment','middle');
text(axl,xc(2),y0,'nocodazole','FontSize',S.fsAnnot,'HorizontalAlignment','center','VerticalAlignment','middle');
for i = 1:5
    yy = y0 - dy*i;
    text(axl,xN,yy,nomC{i},'FontSize',S.fsAnnot,'VerticalAlignment','middle');
    for d = 1:2
        if d == 1, col = cP; else, col = cN; end
        if existe(i,d)
            bx = xc(d)+[-0.022 0.022]; by = yy+[-0.055 0.055];
            patch(axl,bx([1 2 2 1]),by([1 1 2 2]),col(i,:),'EdgeColor','none');
        else
            text(axl,xc(d),yy,char(8211),'FontSize',S.fsAnnot,'Color',S.colGrey,'HorizontalAlignment','center','VerticalAlignment','middle');
        end
    end
end
figure_style('save',F,fullfile(rootDir,'outputs','figures'),'S2_Fig');
