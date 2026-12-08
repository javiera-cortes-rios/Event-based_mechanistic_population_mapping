rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
T = load(fullfile(rootDir,'results','fig4_timelapse_data.mat'));
S = figure_style('tokens');
tinta = [0.15 0.15 0.15]; fsB = 6.5;
cS = [0.86 0.86 0.86; 0.63 0.63 0.63; 0.30 0.30 0.30; [149 87 127]/255; [1 1 1]; [31 95 91]/255; [102 166 160]/255; [170 213 207]/255];
W = S.widthDouble; HF = 158; mm = @(v) v/HF; mw = @(v) v/W;
F = figure_style('figure', W, HF);
xA = 16; wA = 136; hA = 46;
posA = [mw(xA) mm(96) mw(wA) mm(hA)];
posB = [mw(xA) mm(36) mw(wA) mm(hA)];
yK = 1.5; hK = 19.5;
gap = 2.0; hr = 0.40;
yMax = 100 + 3*gap + 0.7;
fpm = (yMax - 0.3)/hA;
hmm = 48/wA;
for d = 1:2
    if d == 1
        seg = T.seg_p; grp = T.grp_p(:); sh = T.share_p(:); ax = axes('Parent', F, 'Position', posA);
        nm = strtrim(cellstr(string(T.names_p))); nm = nm(:)';
        ttl = 'Palbociclib';
    else
        seg = T.seg_n; grp = T.grp_n(:); sh = T.share_n(:); ax = axes('Parent', F, 'Position', posB);
        nm = strtrim(cellstr(string(T.names_n))); nm = nm(:)';
        ttl = 'Nocodazole';
    end
    hold(ax, 'on');
    nr = size(seg, 1);
    y = (1:nr)' + gap * (grp - 1);
    for s = [0:3, 5:7]
        X = zeros(4, 0); Y = zeros(4, 0);
        for r = 1:nr
            k = find(seg(r, :, 3) == s);
            for kk = k
                X(:, end+1) = [seg(r, kk, 1); seg(r, kk, 2); seg(r, kk, 2); seg(r, kk, 1)];
                Y(:, end+1) = y(r) + hr * [-1; -1; 1; 1];
            end
        end
        if ~isempty(X), patch(ax, X, Y, cS(s+1, :), 'EdgeColor', 'none'); end
    end
    plot(ax, [24 24], [0.3 yMax], '-', 'Color', tinta, 'LineWidth', 0.9);
    plot(ax, [48 48], [0.3 yMax], '--', 'Color', tinta, 'LineWidth', 0.6);
    if d == 1
        Dv = T.div_p; xs = []; ys = [];
        for r = 1:nr
            v = Dv(r, isfinite(Dv(r, :)));
            xs = [xs, v]; ys = [ys, repmat(y(r), 1, numel(v))];
        end
        plot(ax, xs, ys, '*', 'Color', 'k', 'MarkerSize', 2.6, 'LineWidth', 0.35);
    end
    for g = 1:numel(nm)
        yy = y(grp == g); y0 = min(yy) - 0.5; y1 = max(yy) + 0.5;
        plot(ax, 48 + hmm*[0.8 1.6 1.6 0.8], [y0 y0 y1 y1], '-', 'Color', tinta, 'LineWidth', 0.5, 'Clipping', 'off');
        text(ax, 48 + hmm*2.4, (y0 + y1)/2, sprintf('%s  %.0f %%', nm{g}, sh(g)), 'FontSize', fsB, 'Color', tinta, ...
             'VerticalAlignment', 'middle', 'Clipping', 'off');
    end
    set(ax, 'YDir', 'reverse', 'XLim', [0 48], 'YLim', [0.3 yMax], 'XTick', 0:6:48, 'YTick', []);
    figure_style('axes', ax); ax.YColor = 'none'; ax.TickLength = [0.008 0.008];
    text(ax, -hmm*1.6, yMax/2, 'Cells by phase at drug addition', 'Rotation', 90, 'FontSize', S.fsLabel, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', tinta, 'Clipping', 'off');
    if d == 2, xlabel(ax, 'Hours after drug addition'); end
    title(ax, ttl, 'FontWeight', 'normal', 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
          'Position', [0 1 + (d == 1)*5.2/hA + 1.2/hA 0]);
    if d == 1
        yh = 0.3 - 3.4*fpm; hh = 1.55*fpm;
        patch(ax, [0.15 23.85 23.85 0.15], yh + hh*[-1 -1 1 1], [0.93 0.93 0.93], 'EdgeColor', 'none', 'Clipping', 'off');
        patch(ax, [24.15 47.85 47.85 24.15], yh + hh*[-1 -1 1 1], [0.93 0.93 0.93], 'EdgeColor', 'none', 'Clipping', 'off');
        text(ax, 12, yh, 'Inferred', 'FontSize', fsB, 'Color', tinta, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Clipping', 'off');
        text(ax, 36, yh, 'Predicted', 'FontSize', fsB, 'Color', tinta, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Clipping', 'off');
    end
end
axk = axes('Parent', F, 'Position', [mw(xA) mm(yK) mw(wA) mm(hK)], 'Visible', 'off'); hold(axk, 'on');
xlim(axk, [0 wA]); ylim(axk, [0 hK]);
grupos = {'Cycle state', {'G1', 'G1/S or S/G2 (high pRB)', 'M', 'division'}
          'Palbociclib', {'stopped (low pRB)'}
          'Nocodazole',  {'stopped in G1 (low pRB)', 'held in mitosis (pHH3+)', 'left mitosis without dividing (low pRB)'}
          '',            {'24 h (fitted)', '48 h (not fitted)'}};
colores = {cS(1:3, :), cS(4, :), cS(6:8, :), []};
lado = 2.4; paso = 3.7; y0 = hK - 1.7;
sangria = (lado + 1.5) * [1 1 1 1];
ng = size(grupos, 1); wg = zeros(1, ng);
for g = 1:ng
    wl = max(cellfun(@(s) ancho_texto(axk, s, fsB, 'normal'), grupos{g, 2}));
    wg(g) = sangria(g) + wl;
    if ~isempty(grupos{g, 1}), wg(g) = max(wg(g), ancho_texto(axk, grupos{g, 1}, fsB, 'bold')); end
end
hueco = (wA - sum(wg))/(ng - 1);
xg = cumsum([0, wg(1:end-1) + hueco]);
for g = 1:ng
    if ~isempty(grupos{g, 1})
        text(axk, xg(g), y0, grupos{g, 1}, 'FontSize', fsB, 'FontWeight', 'bold', 'VerticalAlignment', 'middle', 'Color', tinta);
    end
    for k = 1:numel(grupos{g, 2})
        ye = y0 - paso*k;
        if g == 4
            if k == 1, ls = '-'; lw = 0.9; else, ls = '--'; lw = 0.6; end
            plot(axk, xg(g) + lado/2 + [0 0], ye + [-1.4 1.4], ls, 'Color', tinta, 'LineWidth', lw);
        elseif g == 1 && k == 4
            plot(axk, xg(g) + lado/2, ye, '*', 'Color', 'k', 'MarkerSize', 3.5, 'LineWidth', 0.45);
        else
            patch(axk, xg(g) + [0 lado lado 0], ye + lado/2*[-1 -1 1 1], colores{g}(k, :), 'EdgeColor', 'none');
        end
        text(axk, xg(g) + sangria(g), ye, grupos{g, 2}{k}, 'FontSize', fsB, 'VerticalAlignment', 'middle', 'Color', tinta);
    end
end
figure_style('panel', axes('Parent', F, 'Position', posA, 'Visible', 'off'), 'A', -0.075, mm(12.77));
figure_style('panel', axes('Parent', F, 'Position', posB, 'Visible', 'off'), 'B', -0.075, mm(7.42));
figure_style('save', F, fullfile(rootDir,'outputs','figures'), 'Fig4');

function w = ancho_texto(ax, s, fs, peso)
t = text(ax, 0, 0, s, 'FontSize', fs, 'FontWeight', peso, 'Units', 'data');
drawnow; e = get(t, 'Extent'); w = e(3); delete(t);
end
