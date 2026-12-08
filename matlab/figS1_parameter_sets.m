rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
D = load(fullfile(rootDir,'results','figS1_data.mat'));
S = figure_style('tokens');
F = figure_style('figure',S.widthDouble,100);
negro = [0.1 0.1 0.1];
x = double(D.fraccion(:));
Y = double(D.Y);
nombres = cellstr(D.nombres);
left = 0.075; right = 0.012; gx = 0.055; top = 0.075; bot = 0.115; gy = 0.135;
wp = (1-left-right-2*gx)/3; hp = (1-top-bot-gy)/2;
yRow = [1-top-hp, bot];
for i = 1:6
    r = ceil(i/3); c = i-(r-1)*3;
    ax = axes('Parent',F,'Position',[left+(c-1)*(wp+gx) yRow(r) wp hp]); hold(ax,'on');
    plot(ax,x,squeeze(Y(2:end,i,:))','-','Color',S.colFaint,'LineWidth',0.4);
    plot(ax,x,squeeze(Y(1,i,:)),'-','Color',negro,'LineWidth',S.lwData+0.3);
    xlim(ax,[0 1]); xticks(ax,0:0.2:1);
    title(ax,nombres{i},'FontWeight','normal');
    if r == 2, xlabel(ax,'Fraction of the cycle from M/G1'); end
    if c == 1, ylabel(ax,'Level (a.u.)'); end
    figure_style('axes',ax);
end
figure_style('save',F,fullfile(rootDir,'outputs','figures'),'S1_Fig');
