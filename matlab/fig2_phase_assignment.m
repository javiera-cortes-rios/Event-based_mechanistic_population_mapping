rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
Q = load(fullfile(rootDir,'results','fig2_data.mat'));
S = figure_style('tokens');
tinta = [0.15 0.15 0.15];
COL = {[167 180 194]/255, [86 180 233]/255, [11 83 148]/255, [213 94 0]/255};
fsA = S.fsAnnot;
HF = 184; mm = @(v) v/HF;
F = figure_style('figure',S.widthDouble,HF);
prb = double(Q.prb(:)); dna = double(Q.dna(:)); est = double(Q.estado(:));
A = double(Q.A(:)'); comp = double(Q.comp(:)'); tb = 24*A;
xE = 0.12;
ax = axes('Parent',F,'Position',[xE mm(130) 0.30 mm(48)]); hold(ax,'on');
rng(0); ord = randperm(numel(prb));
for s = 1:4
    k = ord(est(ord) == s);
    if s < 4, msz = 1.2; else, msz = 3.0; end
    scatter(ax, dna(k), prb(k), msz, COL{s}, 'filled', 'MarkerEdgeColor', 'none');
end
xl = double(Q.lim_sc_dna); yl = double(Q.lim_sc_prb);
plot(ax, xl, double(Q.t_rb)*[1 1], '--', 'Color', 'k', 'LineWidth', 0.7);
plot(ax, double(Q.dna_valle)*[1 1], yl, '--', 'Color', 'k', 'LineWidth', 0.7);
xlim(ax, xl); ylim(ax, yl);
xlabel(ax,'DNA (a.u.)'); ylabel(ax,'pRB (a.u.)');
figure_style('axes',ax); figure_style('panel',ax,'A',[],0.04);
axk = axes('Parent',F,'Position',[0.46 mm(134) 0.50 mm(42)],'Visible','off'); hold(axk,'on'); xlim(axk,[0 1]); ylim(axk,[0 1]);
hk = gobjects(0);
nom = {'G1', 'G1/S', 'S/G2', 'M'};
defi = {'low pRB, any DNA content', 'high pRB, DNA below the 2N-4N valley', 'high pRB, DNA at or above the valley', 'pHH3 above its threshold'};
for s = 1:4
    yk = 0.88 - (s-1)*0.25;
    patch(axk, [0 0.045 0.045 0], yk + [-0.07 -0.07 0.07 0.07], COL{s}, 'EdgeColor', 'none');
    hk(end+1) = text(axk, 0.06, yk + 0.035, sprintf('%s  (%.1f %%)', nom{s}, 100*comp(s)), 'FontSize', fsA, 'Color', tinta, 'FontWeight', 'bold', 'VerticalAlignment', 'middle');
    hk(end+1) = text(axk, 0.06, yk - 0.05, defi{s}, 'FontSize', fsA, 'Color', tinta, 'VerticalAlignment', 'middle');
end
drawnow;
ext = cell2mat(get(hk, 'Extent'));
xRight = axk.Position(1) + max(ext(:,1) + ext(:,3)) * axk.Position(3);
wE = xRight - xE;
ax = axes('Parent',F,'Position',[xE mm(97) wE mm(20)]); hold(ax,'on');
hh = linspace(0, 24, 600); dens = 2*log(2)*2.^(-hh/24);
lim = [0 tb 24];
for s = 1:4
    m = hh >= lim(s) & hh <= lim(s+1);
    patch(ax, [hh(m) fliplr(hh(m))], [dens(m) zeros(1,nnz(m))], COL{s}, 'EdgeColor', 'none');
end
plot(ax, hh, dens, '-', 'Color', 'k', 'LineWidth', 0.8);
mk = {'pRB','DNA','pHH3'};
for k = 1:3
    plot(ax, tb(k)*[1 1], [0 1.75], ':', 'Color', 'k', 'LineWidth', 0.7);
    text(ax, tb(k), 1.78, sprintf('%.1f h (%s)', tb(k), mk{k}), 'FontSize', fsA, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', tinta);
end
text(ax, tb(1)/2, 0.45, sprintf('%.1f %%', 100*comp(1)), 'FontSize', fsA, 'HorizontalAlignment', 'center', 'Color', tinta);
text(ax, mean(tb(1:2)), 0.38, sprintf('%.1f %%', 100*comp(2)), 'FontSize', fsA, 'HorizontalAlignment', 'center', 'Color', tinta);
text(ax, mean(tb(2:3)), 0.32, sprintf('%.1f %%', 100*comp(3)), 'FontSize', fsA, 'HorizontalAlignment', 'center', 'Color', 'w');
text(ax, 23.55, 0.80, sprintf('%.1f %%', 100*comp(4)), 'FontSize', fsA, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', tinta);
xlim(ax, [0 24]); ylim(ax, [0 1.75]); set(ax, 'XTick', 0:3:24, 'XTickLabel', [], 'YTick', [0 0.5 1 1.5]);
ylabel(ax, {'Density of','cells (per cycle)'});
figure_style('axes',ax); figure_style('panel',ax,'B',-0.075,0.045);
nmb = cellstr(Q.ode_nombres); h = double(Q.ode_h(:)); Y = double(Q.ode_y);
hs = mm(14); gs = mm(2); y0 = mm(14);
for v = 1:5
    yv = y0 + (5 - v)*(hs + gs);
    ax = axes('Parent',F,'Position',[xE yv wE hs]); hold(ax,'on');
    for k = 1:3, plot(ax, tb(k)*[1 1], [-0.1 1.15], ':', 'Color', 'k', 'LineWidth', 0.7); end
    plot(ax, h, Y(:,v), '-', 'Color', tinta, 'LineWidth', 1.2);
    [~, im] = max(Y(:,v));
    plot(ax, h(im), Y(im,v), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', tinta, 'MarkerEdgeColor', 'none');
    xlim(ax, [0 24]); ylim(ax, [-0.1 1.15]); set(ax, 'XTick', 0:3:24, 'YTick', []);
    if v == 5, xlabel(ax, 'Hours since division (untreated cycle of 24 h)'); end
    ylabel(ax, nmb{v}, 'Rotation', 0, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
    figure_style('axes',ax);
    if v < 5, set(ax, 'XColor', 'none'); end
    if v == 1, figure_style('panel',ax,'C',-0.075,0.03); end
end
figure_style('save',F,fullfile(rootDir,'outputs','figures'),'Fig2');
