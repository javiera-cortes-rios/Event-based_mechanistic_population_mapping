rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
cfg = setup();
maps = build_ode_phase_maps(cfg);
D = load(fullfile(rootDir,'results','fig1b_data.mat'));
S = figure_style('tokens');
th = linspace(0,48,481)';
names = {'p21','Cyclin D','E2F','Cyclin E','Cyclin A','Cyclin B'};
drugs = {'ICp','ICn'}; cols = {[149 87 127]/255,[47 127 122]/255}; outNames = {'Fig1B_palbociclib','Fig1B_nocodazole'};
W = 11.94; H = 7.3; lefts = [0.95 4.95 8.95]; bottoms = [4.2 0.95]; wAx = 2.85; hAx = 2.35;
R = struct('Yd',{},'ed',{},'hd',{},'okd',{});
for di = 1:2
    [Yd,ed,hd,okd] = simulate_set(D,drugs{di},th,maps,cfg);
    R(di).Yd = Yd; R(di).ed = ed; R(di).hd = hd; R(di).okd = okd;
end
YL = zeros(6,2); TK = cell(6,1); TL = cell(6,1);
for k = 1:6
    v = [];
    for di = 1:2
        for c = find(R(di).okd(:))'
            v = [v; R(di).Yd(1:R(di).hd(c),k,c)];
        end
    end
    lo = min(v); hi = max(v); pad = 0.04*(hi - lo);
    YL(k,:) = [lo - pad, hi + pad];
    [TK{k},TL{k}] = round_ticks(lo,hi);
end
for di = 1:2
    d = drugs{di}; Yd = R(di).Yd; ed = R(di).ed; hd = R(di).hd; okd = R(di).okd;
    F = figure_style('figure',10*W,10*H);
    cm = figure_style('ramp',cols{di},256);
    for k = 1:6
        fila = ceil(k/3); col = k - 3*(fila-1);
        ax = axes(F,'Units','centimeters','Position',[lefts(col) bottoms(fila) wAx hAx]); hold(ax,'on');
        [~,orden] = sort(ed);
        for c = orden(:)'
            if ~okd(c), continue; end
            tono = cm(round(70 + ed(c)*185),:);
            plot(ax,th(1:hd(c)),Yd(1:hd(c),k,c),'Color',tono,'LineWidth',0.5);
            if strcmp(d,'ICn') && hd(c) < numel(th)
                plot(ax,th(hd(c)),Yd(hd(c),k,c),'o','MarkerSize',1.8,'MarkerFaceColor',tono,'MarkerEdgeColor','none');
            end
        end
        figure_style('axes',ax);
        xlim(ax,[0 48]); set(ax,'XTick',[0 24 48]);
        ylim(ax,YL(k,:)); set(ax,'YTick',TK{k},'YTickLabel',TL{k});
        title(ax,names{k},'FontWeight','normal','HorizontalAlignment','left','Units','normalized','Position',[0 1.02 0]);
        if fila == 2, xlabel(ax,'time (h)'); else, set(ax,'XTickLabel',[]); end
    end
    yk = 7.02; wk = 1.25; xk = lefts(3) + wAx - 0.95 - wk;
    axk = axes(F,'Units','centimeters','Position',[xk yk wk 0.13]);
    image(axk,reshape(cm(70:255,:),1,[],3)); set(axk,'XTick',[],'YTick',[],'Box','off','XColor','none','YColor','none');
    annotation(F,'textbox',[(xk-2.6)/W (yk-0.06)/H 1.75/W 0.25/H],'String','drug effect','EdgeColor','none','FontName',S.font, ...
        'FontSize',S.fsAnnot,'HorizontalAlignment','right','VerticalAlignment','middle','Margin',0);
    annotation(F,'textbox',[(xk-0.8)/W (yk-0.06)/H 0.75/W 0.25/H],'String','weak','EdgeColor','none','FontName',S.font, ...
        'FontSize',S.fsAnnot,'HorizontalAlignment','right','VerticalAlignment','middle','Margin',0,'Color',S.colGrey);
    annotation(F,'textbox',[(xk+wk+0.05)/W (yk-0.06)/H 0.9/W 0.25/H],'String','strong','EdgeColor','none','FontName',S.font, ...
        'FontSize',S.fsAnnot,'HorizontalAlignment','left','VerticalAlignment','middle','Margin',0,'Color',S.colGrey);
    figure_style('save',F,fullfile(rootDir,'outputs','figures'),outNames{di});
    close(F);
end

function [Y,eff,hasta,ok] = simulate_set(D,d,th,maps,cfg)
t0 = D.([d '_dib_t0']); z = D.([d '_dib_z']); rho = D.([d '_dib_rho']); tM = D.([d '_dib_tM']);
n = numel(t0); Y = nan(numel(th),6,n); hasta = numel(th)*ones(n,1); eff = zeros(n,1); ok = false(n,1);
for c = 1:n
    Tr = cellcycle_simulate_trajectory(t0(c),z(c),d,2*pi*rho(c)*th/24,maps,cfg);
    ok(c) = Tr.ok;
    if ~Tr.ok, continue; end
    Y(:,:,c) = Tr.Y;
    if strcmp(d,'ICp')
        eff(c) = 1/(1 + 10^z(c));
    else
        s = (10^z(c)/cfg.nocoK)^cfg.nocoHill;
        eff(c) = (1 - (cfg.nocoEmin + (1 - cfg.nocoEmin)/(1 + s)))/(1 - cfg.nocoEmin);
        tH = tM(c)*24/(2*pi*rho(c));
        if tH < th(end), hasta(c) = find(th <= tH,1,'last'); end
    end
end
end

function [tk,tl] = round_ticks(lo,hi)
for s = [0.01 0.02 0.03 0.05 0.1 0.2 0.3 0.5 1 2 5]
    tk = (ceil(lo/s - 1e-9):floor(hi/s + 1e-9))*s;
    if numel(tk) >= 2 && numel(tk) <= 3, break; end
end
dec = max(0,-floor(log10(s) + 1e-9));
tl = arrayfun(@(v) sprintf(sprintf('%%.%df',dec),v),tk,'UniformOutput',false);
tl(abs(tk) < 1e-12) = {'0'};
end
