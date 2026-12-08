rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
Jh = jsondecode(fileread(fullfile(rootDir,'results','fate_heterogeneity.json')));
S = figure_style('tokens');
F = figure_style('figure',S.widthDouble,62);
xG = 0.20; wG = 0.70;
ax = axes('Parent',F,'Position',[xG 0.36 wG 0.58]); hold(ax,'on');
nomF = {'palbociclib 24 h','palbociclib 48 h*','nocodazole 24 h','nocodazole 48 h*'};
q = {Jh.ICp_persistente.x24, Jh.ICp_persistente.x48, Jh.ICn_retenida.x24, Jh.ICn_retenida.x48};
comp = {'fase','sensibilidad','combinacion','azar'}; nomC = {'phase at onset','sensitivity','both together','chance'};
colC = [51 97 158; 149 87 127; 160 160 160; 225 225 225]/255;
for i = 1:4
    x0 = 0;
    for c = 1:4
        v = max(q{i}.(comp{c}),0);
        patch(ax,[x0 x0+100*v x0+100*v x0],5-i+[-0.3 -0.3 0.3 0.3],colC(c,:),'EdgeColor','w','LineWidth',0.5);
        if 100*v >= 6, text(ax,x0+50*v,5-i,sprintf('%.0f',100*v),'FontSize',S.fsAnnot,'HorizontalAlignment','center','Color',[1 1 1]*(c>=3)*0.2+[1 1 1]*(c<3)); end
        x0 = x0 + 100*v;
    end
end
set(ax,'YTick',1:4,'YTickLabel',fliplr(nomF)); xlim(ax,[0 100]); ylim(ax,[0.4 4.6]);
xlabel(ax,'Share of the fate heterogeneity (%)');
figure_style('axes',ax);
axl = axes('Parent',F,'Position',[xG 0.03 wG 0.08],'Visible','off'); hold(axl,'on');
x0 = [0 0.25 0.53 0.78];
for c = 1:4
    patch(axl,[0 0.022 0.022 0]+x0(c),[0.2 0.2 0.8 0.8],colC(c,:),'EdgeColor','none');
    text(axl,0.03+x0(c),0.5,nomC{c},'FontSize',S.fsAnnot,'VerticalAlignment','middle');
end
xlim(axl,[0 1]); ylim(axl,[0 1]);
figure_style('save',F,fullfile(rootDir,'outputs','figures'),'S6_Fig');
