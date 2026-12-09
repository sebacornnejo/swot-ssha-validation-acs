%% R1_2_misfit_byConstituent.m
% [Repository copy, R1 revision] Only the path lines marked [repo] were adapted to the repository
% convention: run from the data root (the folder holding the input files); outputs are written to
% ./output, ./figures or ./tables under that folder. The computation is unchanged.
% Reviewer 1, comment 2: per-constituent RMS misfit of the five tide models at the five stations.
% Same inputs and computation as Fig. 2 (SWOT/evalTidesModes_<station>_05_07.m, sections 1-6):
%   misfit_c = sqrt(0.5*((A_m cos g_m - A_r cos g_r)^2 + (A_m sin g_m - A_r sin g_r)^2))
% and RSS = sqrt(sum_c misfit_c^2) (standard definition adopted in Reviewer2/Minor/10).
% Regional comparison (2026-12-04): RSS of each constituent over the five stations,
%   RREG(c,m) = sqrt(sum_s misfit(c,m,s)^2); the two lowest are labelled in each panel (2026-12-04b).
%
% - Each 05_07 script is run as a read-only copy in tempdir (print/writetable/saveas disabled);
%   no file in SWOT/ is written or modified.
% - San Matias: SWOT/tidal_pyFES_components_sbe26_sm.xlsx was overwritten on 22-Dec-2025 with
%   another record (see Reviewer2/Minor/10). The in situ (pyFES) constituents of the CalVal record
%   are recovered from Paper_2025a/ComparacionMareasFES2022total/_sbe26SM_FES2022_vs_pyFES_byConstituent.xlsx
%   (16-Dec-2025, columns Amp_pyFES_cm / Pha_pyFES_deg), written to inputs/ and used in the copy.
%   The recovery is accepted only if it reproduces the Fig. 2a values (18-Dec-2025 panel).
% - Colours: RGB sampled from the bars of Fig. 2 in the submitted manuscript (word/media/image2.png).
clear; clc; close all;
HERE = pwd;   % [repo] was: fileparts(mfilename('fullpath'))
ROOT = pwd;   % [repo] data root (holds evalTidesModes_<station>_05_07.m and the inputs); was: extractBefore(HERE, [filesep 'Paper_2026a'])
OUT  = fullfile(HERE,'tables');  if ~exist(OUT,'dir'),  mkdir(OUT);  end
FIG  = fullfile(HERE,'figures'); if ~exist(FIG,'dir'),  mkdir(FIG);  end
INP  = fullfile(HERE,'inputs');  if ~exist(INP,'dir'),  mkdir(INP);  end
TMP  = fullfile(tempdir,'R1_2_const'); if ~exist(TMP,'dir'), mkdir(TMP); end

ST  = {'sbe26SM','San Matías'; 'PDeseado','Puerto Deseado'; 'Lander','Lander'; 'Carina','Carina'; 'Vega','Vega–Pleyade'};
MOD = {'FES2022b','TPXO10v2','EOT20','GOT5.5','MSAS'};
FIG2_1overN = [3.24 3.48 4.31 7.38 6.02; 1.6 2.6 2.9 3.7 13.4; 0.7 1.1 0.9 10.7 5.3; 0.5 0.6 0.9 10.1 6.0; 7.2 7.6 7.9 16.0 7.8];
TOL = [0.005; 0.051; 0.051; 0.051; 0.051];   % SM: 2-decimal panel of 18-Dec-2025; others: 1-decimal labels of Fig. 2

% ---- recovered San Matias in situ constituents (CalVal record) ----
src16 = fullfile(ROOT,'Paper_2025a','ComparacionMareasFES2022total','_sbe26SM_FES2022_vs_pyFES_byConstituent.xlsx');
T16 = readtable(src16);
Trec = table(string(T16.Constituent), T16.Amp_pyFES_cm/100, T16.Pha_pyFES_deg, ...
             'VariableNames', {'constituent','amplitude','phase_deg'});
recx = fullfile(INP,'tidal_pyFES_components_sbe26_sm_CalVal_recovered.xlsx');
if exist(recx,'file'), delete(recx); end
writetable(Trec, recx, 'Sheet', 'Complete');

nS = size(ST,1); nM = numel(MOD);
here0 = pwd; D = cell(nS,1);
for s = 1:nS
    src = fullfile(ROOT, sprintf('evalTidesModes_%s_05_07.m', ST{s,1}));
    L = readlines(src);
    off = contains(L,'print(') | contains(L,'writetable(') | contains(L,'saveas(') | contains(L,'exportgraphics(');
    L(off) = "% [R1-2 disabled] " + L(off);
    if s == 1
        k = find(startsWith(strtrim(L),'T_pyfes'),1);
        L(k) = sprintf("T_pyfes  = readtable('%s','Sheet','Complete');   %% [R1-2] recovered CalVal constituents", recx);
    end
    matf = fullfile(TMP,[ST{s,1} '.mat']);
    L(end+1) = sprintf("save('%s','all_const','N_all','misfit','rms_total','models_amp','models_pha','amp_pyfes','pha_pyfes');", matf);
    L = [sprintf("cd('%s');", ROOT); L];
    tmpf = fullfile(TMP, sprintf('R1_2_%s.m', ST{s,1}));
    writelines(L, tmpf);
    run_isolated(tmpf); cd(here0); close all
    D{s} = load(matf);
end

% ---- checks: same constituents everywhere; reproduce Fig. 2 (manuscript 1/N values) ----
CONS = string(D{1}.all_const);
fprintf('\nCheck against Fig. 2 (manuscript values, with 1/N):\n');
ok = false(nS,1);
for s = 1:nS
    assert(isequal(string(D{s}.all_const), CONS), 'Constituent list differs at %s', ST{s,2});
    v = D{s}.rms_total(:)';
    ok(s) = all(abs(round(v, 2) - FIG2_1overN(s,:)) <= TOL(s)) || all(abs(round(v,1) - FIG2_1overN(s,:)) <= TOL(s));
    fprintf('  %-15s replica %s | Fig.2 %s | match %d\n', ST{s,2}, sprintf('%6.2f',v), sprintf('%6.2f',FIG2_1overN(s,:)), ok(s));
end
assert(all(ok), 'Replica does not reproduce Fig. 2; stop.');

% ---- arrays: M(c,m,s) misfit [cm]; A(c,s) in situ amplitude [cm] ----
nC = numel(CONS);
M = nan(nC,nM,nS); A = nan(nC,nS);
for s = 1:nS, M(:,:,s) = D{s}.misfit; A(:,s) = D{s}.amp_pyfes(:); end
RSS = squeeze(sqrt(sum(M.^2,1)));            % nM x nS, standard RSS (Minor/10)
SHARE = 100 * M.^2 ./ reshape(sum(M.^2,1),1,nM,nS);   % % of RSS^2 contributed by each constituent
RREG = sqrt(sum(M.^2,3));                     % nC x nM, RSS of each constituent over the five stations
RALL = sqrt(sum(RSS.^2,2))';                  % 1 x nM, RSS over all constituents and stations

% ---- tables ----
rows = {};
for s = 1:nS
    for c = 1:nC
        [~,best] = min(M(c,:,s));
        rows(end+1,:) = {ST{s,2}, char(CONS(c)), A(c,s), M(c,1,s), M(c,2,s), M(c,3,s), M(c,4,s), M(c,5,s), ...
                         MOD{best}, SHARE(c,1,s)}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'Station','Constituent','Amp_insitu_cm','FES2022b_cm','TPXO10v2_cm', ...
    'EOT20_cm','GOT5_5_cm','MSAS_cm','Lowest_misfit','FES2022b_share_of_RSS2_pct'});
writetable(T, fullfile(OUT,'R1_2_misfit_byConstituent.xlsx'), 'Sheet', 'by_constituent');
TR = array2table(round(RSS',2), 'VariableNames', strrep(MOD,'.','_'), 'RowNames', ST(:,2));
writetable(TR, fullfile(OUT,'R1_2_misfit_byConstituent.xlsx'), 'Sheet', 'RSS_standard', 'WriteRowNames', true);
[~, bR] = min([RREG; RALL], [], 2);
TG = array2table(round([RREG; RALL],2), 'VariableNames', strrep(MOD,'.','_'), 'RowNames', [cellstr(CONS(:)); {'All constituents'}]);
TG.Lowest = MOD(bR)';
writetable(TG, fullfile(OUT,'R1_2_misfit_byConstituent.xlsx'), 'Sheet', 'RSS_5stations', 'WriteRowNames', true);

fid = fopen(fullfile(OUT,'R1_2_misfit_byConstituent.txt'),'w');
for f = [1 fid]
    fprintf(f,'Per-constituent RMS misfit [cm] (same inputs and formula as Fig. 2). Standard RSS = sqrt(sum misfit^2).\n');
    fprintf(f,'San Matias in situ constituents: recovered 16-Dec-2025 file (reproduces Fig. 2a).\n\n');
    for s = 1:nS
        fprintf(f,'== %s   RSS: %s\n', ST{s,2}, strjoin(compose('%s %.1f', string(MOD'), RSS(:,s)), ' | '));
        fprintf(f,'%-5s %8s | %8s %8s %8s %8s %8s | %-9s | %s\n','cons','A_insitu',MOD{:},'lowest','FES share of RSS^2 (%)');
        for c = 1:nC
            [~,best] = min(M(c,:,s));
            fprintf(f,'%-5s %8.1f | %8.2f %8.2f %8.2f %8.2f %8.2f | %-9s | %5.1f\n', CONS(c), A(c,s), M(c,:,s), MOD{best}, SHARE(c,1,s));
        end
        fprintf(f,'\n');
    end
    % summary: how often each model has the lowest misfit
    W = zeros(1,nM);
    for s = 1:nS, for c = 1:nC, [~,b] = min(M(c,:,s)); W(b) = W(b)+1; end, end
    fprintf(f,'Lowest misfit in %d constituent-station cases: %s\n', nC*nS, strjoin(compose('%s %d', string(MOD'), W'), ', '));
    fprintf(f,'\n== RSS over the five stations, sqrt(sum_s misfit^2) [cm]\n');
    fprintf(f,'%-16s | %8s %8s %8s %8s %8s | %s\n','cons',MOD{:},'lowest');
    for c = 1:nC
        [~,b] = min(RREG(c,:));
        fprintf(f,'%-16s | %8.2f %8.2f %8.2f %8.2f %8.2f | %s\n', CONS(c), RREG(c,:), MOD{b});
    end
    [~,b] = min(RALL);
    fprintf(f,'%-16s | %8.2f %8.2f %8.2f %8.2f %8.2f | %s\n', 'All constituents', RALL, MOD{b});
end
fclose(fid);
save(fullfile(OUT,'R1_2_misfit_byConstituent.mat'),'ST','MOD','CONS','M','A','RSS','SHARE','RREG','RALL');

% ---- figure: one panel per constituent, five stations, five models (Fig. 2 colours) ----
C = [195 195 195; 26 224 217; 210 148 255; 255 224 74; 255 155 96]/255;   % sampled from Fig. 2 bars (manuscript image2.png)
W = 19; H = 22.5;                                 % cm
fh = figure('Units','centimeters','Position',[2 2 W H],'Color','w','Visible','off','Renderer','painters', ...
            'PaperUnits','centimeters','PaperPosition',[0 0 W H],'PaperSize',[W H], ...
            'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8, ...
            'DefaultTextFontName','Times New Roman','DefaultLegendFontName','Times New Roman');
nCol = 3;
pw = 5.0; ph = 3.45; gx = 1.05; gy = 1.6; x0 = 1.45; ytop = H - 1.9;   % top band reserved for the legend
lab = 'abcdefghijk';
stLab = {'San Matías','P. Deseado','Lander','Carina','Vega–Pleyade'};
bw = 0.16; off = ((1:nM) - (nM+1)/2) * bw;
for c = 1:nC
    r = ceil(c/nCol); k = c - (r-1)*nCol;
    px = x0 + (k-1)*(pw+gx); py = ytop - r*ph - (r-1)*gy;
    ax = axes('Units','centimeters','Position',[px py pw ph]); hold(ax,'on'); box(ax,'on');
    for m = 1:nM
        bar(ax, (1:nS) + off(m), squeeze(M(c,m,:)), bw, 'FaceColor', C(m,:), 'EdgeColor', 'k', 'LineWidth', 0.25);
    end
    ymax = max(M(c,:,:),[],'all');
    set(ax,'XLim',[0.45 nS+0.55],'XTick',1:nS,'FontName','Times New Roman', ...
        'FontSize',8,'TickDir','in','TickLength',[0.015 0.015]);
    % upper-left labels: the two models with the lowest RSS over the five stations, and their values
    [rs, ord] = sort(RREG(c,:));
    xl = get(ax,'XLim'); yLab = [0.91 0.765];
    t = gobjects(2,1);
    for j = 1:2
        t(j) = text(ax, 0.09, yLab(j), sprintf('%s  %.2f cm', MOD{ord(j)}, rs(j)), 'Units','normalized', ...
            'FontName','Times New Roman','FontSize',7.5,'VerticalAlignment','middle');
    end
    % headroom: no bar may reach the labels (bars under their horizontal span stay below them)
    e1 = get(t(1),'Extent'); e2 = get(t(2),'Extent');           % normalized [x y w h]
    xr = xl(1) + [0.03, max(e1(1)+e1(3), e2(1)+e2(3)) + 0.02] * diff(xl);
    yb = min(e2(2), yLab(2) - 0.04);                             % bottom of the lower label (normalized)
    xc = (1:nS)' + off;                                          % bar centres, nS x nM
    hit = (xc + bw/2 > xr(1)) & (xc - bw/2 < xr(2));
    hmax = max(squeeze(M(c,:,:))' .* hit, [], 'all');
    yTop = max(1.12*ymax, hmax/(yb - 0.04));
    set(ax,'YLim',[0 yTop]);
    for j = 1:2
        plot(ax, xl(1) + 0.055*diff(xl), yLab(j)*yTop, 's', 'MarkerSize',5, 'MarkerFaceColor',C(ord(j),:), ...
            'MarkerEdgeColor','k', 'LineWidth',0.3);
    end
    lastInCol = (c + nCol > nC);
    if lastInCol, set(ax,'XTickLabel',stLab,'XTickLabelRotation',35); else, set(ax,'XTickLabel',[]); end
    if k == 1, ylabel(ax,'RMS misfit [cm]'); end
    text(ax, 0.0, 1.02, sprintf('(%s) %s', lab(c), CONS(c)), 'Units','normalized', ...
        'VerticalAlignment','bottom','FontName','Times New Roman','FontSize',10);
end
% legend: one horizontal row in the top band
axL = axes('Units','centimeters','Position',[x0 H-1.2 3*pw+2*gx 0.6],'Visible','off'); hold(axL,'on');
hL = gobjects(nM,1);
for m = 1:nM, hL(m) = bar(axL, nan, nan, 'FaceColor', C(m,:), 'EdgeColor','k'); hL(m).BaseLine.Visible = 'off'; end
lg = legend(hL, MOD, 'Orientation','horizontal','FontName','Times New Roman','FontSize',9,'Units','centimeters');
lg.Position(1:2) = [x0 + (3*pw+2*gx - lg.Position(3))/2, H - 1.25];
base = fullfile(FIG,'FigS_RMSmisfit_byConstituent');
drawnow;
print(fh, [base '.pdf'], '-dpdf', '-vector');
close(fh);
% PNG rasterized from the vector PDF: MATLAB's raster export misplaces some tick labels in -batch mode
[st, msg] = system(sprintf('pdftoppm -png -r 600 -singlefile "%s.pdf" "%s"', base, base));   % [repo] was /opt/homebrew/bin/pdftoppm; pdftoppm (poppler) must be on the PATH
assert(st == 0, 'pdftoppm failed: %s', msg);
fprintf('\nWrote %s.png/.pdf and tables/R1_2_misfit_byConstituent.*\n', base);

function run_isolated(f)
    run(f);
end
