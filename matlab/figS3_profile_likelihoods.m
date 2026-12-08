rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
P = load(fullfile(rootDir,'results','figS3_data.mat'));
S = figure_style('tokens');
colP = [149 87 127]/255; colN = [47 127 122]/255; colM = [51 97 158]/255;
umbral = 3.84; yMax = 12;
pan = { ...
  P.kappa(:)',   P.dJ_tot(:)','G1-age scaling \kappa',            colM, 'both drugs';
  P.c(:)',       P.J_c(:)',   'Resting site centre (\pi)',        colM, 'both drugs';
  P.w(:)',       P.J_w(:)',   'Resting site SD (\pi)',            colM, 'both drugs';
  P.mu(:)',      P.J_mu(:)',  'Sensitivity mean',                 colP, 'palbociclib';
  P.sg(:)',      P.J_sg(:)',  'Sensitivity SD',                   colP, 'palbociclib';
  P.m(:)',       P.J_m(:)',   'Mean time held in mitosis (h)',    colN, 'nocodazole';
  P.k(:)',       P.J_k(:)',   'Shape of the hold time (gamma k)', colN, 'nocodazole'};
F = figure_style('figure',S.widthDouble,108);
xs = [0.075 0.32 0.565 0.81]; ys = [0.585 0.10]; wp = 0.175; hp = 0.30;
for k = 1:size(pan,1)
    r = ceil(k/4); c = k - 4*(r-1);
    ax = axes('Parent',F,'Position',[xs(c) ys(r) wp hp]); hold(ax,'on');
    [x,o] = sort(pan{k,1}); dJ = pan{k,2}(o);
    ok = dJ <= umbral + 1e-9;
    lo = min(x(ok)); hi = max(x(ok)); bst = x(find(dJ == min(dJ),1));
    lg = contains(pan{k,3},'gamma k');
    if k == 1
        xl = [min(x) max(x)]; yl = [0 1.05*max(dJ)];       % panel A: the whole kappa grid
    else
        xl = cruces(x,dJ,yMax,lg); yl = [0 yMax];          % panels B-G: up to Delta J = 12 on each side of the estimate
    end
    patch(ax,[lo hi hi lo],[0 0 yl(2) yl(2)],pan{k,4},'FaceAlpha',0.12,'EdgeColor','none');
    plot(ax,x,dJ,'-','Color',pan{k,4},'LineWidth',S.lwData);
    plot(ax,[min(x) max(x)],[umbral umbral],'--','Color',S.colGrey,'LineWidth',S.lwRef);
    plot(ax,bst,0,'o','MarkerSize',4,'MarkerFaceColor','w','MarkerEdgeColor',pan{k,4},'LineWidth',1);
    if lg, set(ax,'XScale','log','XTick',[8 16 32 64 128 256 1024],'XTickLabelRotation',0); end
    xlim(ax,xl); ylim(ax,yl);
    xlabel(ax,pan{k,3}); if c == 1, ylabel(ax,'\DeltaJ (24 h)'); end
    ht = title(ax,{pan{k,5},sprintf('%.5g (%.5g%s%.5g)',bst,lo,char(8211),hi)},'FontWeight','normal');
    figure_style('axes',ax); figure_style('panel',ax,char('A'+k-1));
    tk = ax.XTick(ax.XTick >= xl(1) & ax.XTick <= xl(2));
    if numel(tk) > 5, ax.XTick = tk(1:2:end); end            % every other tick where the automatic ones touch
    ht.Units = 'normalized'; ht.Position(2) = 1.045;
end
figure_style('save',F,fullfile(rootDir,'outputs','figures'),'S3_Fig');

function xl = cruces(x,dJ,yMax,lg)
% crossings of yMax nearest the estimate on each side (straight between grid points, in log x on a log axis)
t = x; if lg, t = log(x); end
[~,ib] = min(dJ);
iL = find(dJ(1:ib) > yMax,1,'last');
iR = ib - 1 + find(dJ(ib:end) > yMax,1,'first');
assert(~isempty(iL) && ~isempty(iR),'the curve does not cross %g on both sides of the estimate',yMax);
a = iL + 1; b = iR - 1;
tl = t(a-1) + (yMax - dJ(a-1))/(dJ(a) - dJ(a-1))*(t(a) - t(a-1));
tr = t(b) + (yMax - dJ(b))/(dJ(b+1) - dJ(b))*(t(b+1) - t(b));
xl = [tl tr]; if lg, xl = exp(xl); end
end
