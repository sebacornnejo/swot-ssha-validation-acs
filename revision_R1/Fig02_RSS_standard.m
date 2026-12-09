%% Fig02_RSS_standard.m -- Figure 2: RSS misfit of the five tide models at the five stations
% RSS = sqrt(sum_c RMS_c^2) over the 11 constituents common to all models and stations, with
% RMS_c = sqrt(0.5*|model phasor - in situ phasor|^2) (Saraceno et al., 2010; Stammer et al., 2014).
% Runs a read-only copy of each evalTidesModes_<station>_05_07.m (in the data root) and keeps its variables;
% the values normalized by the number of constituents are also written to the table for reference.
% San Matias: in situ constants of the CalVal record read from tidal_pyFES_components_sbe26_sm_CalVal_recovered.xlsx.
% Path lines marked [repo] assume the script is run from the data root; outputs: ./figures/Figure02.png/.pdf, ./tables.
clear; clc;
HERE = pwd;   % [repo]
ROOT = pwd;   % [repo] data root
OUT  = fullfile(HERE,'tables');  if ~exist(OUT,'dir'),  mkdir(OUT);  end
FIG  = fullfile(HERE,'figures'); if ~exist(FIG,'dir'), mkdir(FIG); end   % [repo]
TMP  = fullfile(tempdir,'R11_fig2_R1labels'); if ~exist(TMP,'dir'), mkdir(TMP); end
% San Matias: in situ constants of the CalVal record
RECX = fullfile(ROOT, 'tidal_pyFES_components_sbe26_sm_CalVal_recovered.xlsx');   % [repo]

ST = {'sbe26SM','G. San Matias'; 'PDeseado','P. Deseado'; 'Lander','Lander'; 'Carina','Carina'; 'Vega','Vega-Pleyade'};
MOD = {'FES2022b','TPXO10v2','EOT20','GOT5.5','MSAS'};
% values printed on the bars of Fig. 2 in the manuscript (image2.png of the .docx)
FIG2 = [3.2 3.5 4.3 7.4 6.0; 1.6 2.6 2.9 3.7 13.4; 0.7 1.1 0.9 10.7 5.3; 0.5 0.6 0.9 10.1 6.0; 7.2 7.6 7.9 16.0 7.8];

nS = size(ST,1); nM = numel(MOD);
P = nan(nS,nM); R = P; Nc = nan(nS,1); CL = strings(nS,1); RMSc = cell(nS,1); CONS = cell(nS,1);
here0 = pwd;
for s = 1:nS
    src = fullfile(ROOT, sprintf('evalTidesModes_%s_05_07.m', ST{s,1}));
    L = readlines(src);
    off = contains(L,'print(') | contains(L,'writetable(') | contains(L,'saveas(') | contains(L,'exportgraphics(');
    L(off) = "% [R11 disabled] " + L(off);
    if s == 1   % San Matias: recovered CalVal constants
        k = find(startsWith(strtrim(L),'T_pyfes'),1);
        L(k) = sprintf("T_pyfes  = readtable('%s','Sheet','Complete');", RECX);
    end
    matf = fullfile(TMP,[ST{s,1} '.mat']);
    L(end+1) = sprintf("save('%s','all_const','N_all','rms_total','models_amp','rad_models','amp_pyfes','rad_pyfes');", matf);
    L = [sprintf("cd('%s');", ROOT); L];            % run() moves to the copy's folder; inputs are in ROOT
    tmpf = fullfile(TMP, sprintf('R11_%s.m', ST{s,1}));
    writelines(L, tmpf);
    run_isolated(tmpf); cd(here0); close all
    V = load(matf);
    d2 = (V.models_amp.*cos(V.rad_models) - V.amp_pyfes(:).*cos(V.rad_pyfes(:))).^2 + ...
         (V.models_amp.*sin(V.rad_models) - V.amp_pyfes(:).*sin(V.rad_pyfes(:))).^2;
    rmsc = sqrt(0.5*d2);                         % per-constituent RMS misfit (N_gauges = 1)
    P(s,:) = sqrt(sum(rmsc.^2,1)/V.N_all);       % manuscript (Eq. 2, with 1/N)
    R(s,:) = sqrt(sum(rmsc.^2,1));               % standard RSS
    assert(max(abs(P(s,:) - V.rms_total(:)')) < 1e-9, 'Replica does not match rms_total of %s', ST{s,1});
    Nc(s) = V.N_all; CL(s) = strjoin(string(V.all_const),','); RMSc{s} = rmsc; CONS{s} = string(V.all_const);
end

% ---- check against the manuscript and handle San Matias ----
% San Matias: SWOT/tidal_pyFES_components_sbe26_sm.xlsx was overwritten on 22-Dec-2025 16:35 with the
% constituents of another record (aplicaPyFES_SBE26Lago2017_v01.ipynb, 2013-2015; M2 = 23879), so the
% current 05_07 run gives ~5280 cm. Fig. 2a was built from the 18-Dec-2025 panel
% Paper_2025a/ComparacionMareasNew/Fig_sbe26SM_RMSmisfit_Total.png, whose labels are used here.
% Since all 11 constituents enter both metrics, RSS = sqrt(N) * (manuscript value) exactly.
SM_DEC = [3.24 3.48 4.31 7.38 6.02];
okFig = all(abs(round(P,1) - FIG2) <= 0.051, 2);
SRC = repmat("05_07 script, current inputs (reproduces Fig. 2)", nS, 1);
SRC(1) = "05_07 script with recovered CalVal constants";
if ~okFig(1)
    P(1,:) = SM_DEC; R(1,:) = SM_DEC*sqrt(Nc(1));
    SRC(1) = "18-Dec-2025 panel (2 decimals) x sqrt(N); current pyFES SM file overwritten 22-Dec-2025";
end
okFig2 = all(abs(round(P,1) - FIG2) <= 0.051, 2);

% ---- tables ----
T = table(string(ST(:,2)), Nc, CL, SRC, okFig2, 'VariableNames',{'Station','N_constituents','Constituents','Source','Matches_Fig2'});
for m = 1:nM
    T.(sprintf('Paper_%s',strrep(MOD{m},'.','_')))  = round(P(:,m),2);
    T.(sprintf('Fig2_%s',strrep(MOD{m},'.','_')))   = FIG2(:,m);
    T.(sprintf('RSS_%s',strrep(MOD{m},'.','_')))    = round(R(:,m),2);
end
writetable(T, fullfile(OUT,'R11_Fig2_RSS.xlsx'));
fid = fopen(fullfile(OUT,'R11_Fig2_RSS.txt'),'w');
for f = [1 fid]
    fprintf(f,'Source: evalTidesModes_<station>_05_07.m (section 9). Values in cm.\n\n');
    fprintf(f,'%-15s %3s | %-38s | %-38s | %s\n','Station','N','Manuscript (1/N) = Fig.2 check','Standard RSS (no 1/N)','rank 1/N | rank RSS');
    for s = 1:nS
        [~,o1] = sort(P(s,:)); [~,o2] = sort(R(s,:));
        fprintf(f,'%-15s %3d | %s | %s | %s | %s\n', ST{s,2}, Nc(s), ...
            sprintf('%6.2f',P(s,:)), sprintf('%6.2f',R(s,:)), strjoin(MOD(o1),'<'), strjoin(MOD(o2),'<'));
    end
    fprintf(f,'\nMax |manuscript replica - Fig.2 label| = %.3f cm (labels have 1 decimal)\n', max(abs(round(P,1)-FIG2),[],'all'));
    for s = 1:nS, fprintf(f,'%-15s matches Fig.2 before SM fix: %d | source: %s\n', ST{s,2}, okFig(s), SRC(s)); end
    fprintf(f,'Ratio RSS/manuscript per station: %s\n', sprintf('%.4f ',R(:,1)./P(:,1)));
    for s = 1:nS, fprintf(f,'%-15s constituents: %s\n', ST{s,2}, CL(s)); end
end
fclose(fid);
save(fullfile(OUT,'R11_Fig2_RSS.mat'),'ST','MOD','P','R','Nc','CONS','RMSc','FIG2');

% ---- figure: same layout as Fig. 2, standard RSS ----
C = [195 195 195; 26 224 217; 210 148 255; 255 224 74; 255 155 96]/255;
W = 15; H = 11.7;                                   % cm (NewFigures15cm)
fh = figure('Units','centimeters','Position',[2 2 W H],'Color','w','Visible','off');
ymax = 10*ceil(max(R(:))*1.12/10);
pw = 6.2; ph = 2.75; x0 = [1.35 8.25]; y0 = [7.95 4.35 0.75];
pos = [x0(1) y0(1); x0(2) y0(1); x0(1) y0(2); x0(2) y0(2); x0(1) y0(3)];
lab = 'abcde';
% panel titles (char codes avoid encoding issues)
PT = {['SBE26 San Mat' char(237) 'as'], 'Puerto Deseado', 'Lander', 'Carina', ['Vega' char(8211) 'Pleyade']};
for s = 1:nS
    ax = axes('Units','centimeters','Position',[pos(s,:) pw ph]); hold(ax,'on'); box(ax,'on');
    for m = 1:nM
        bar(ax, m, R(s,m), 0.8, 'FaceColor', C(m,:), 'EdgeColor', 'k', 'LineWidth', 0.3);
        text(ax, m, R(s,m), sprintf('%.1f',R(s,m)), 'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom','FontName','Times New Roman','FontSize',8);
    end
    set(ax,'XLim',[-0.5 nM+1.5],'YLim',[0 ymax],'XTick',(nM+1)/2,'XTickLabel',{''}, ...
        'FontName','Times New Roman','FontSize',8,'TickDir','in');
    if s >= 4, set(ax,'XTickLabel',{'Total'}); end
    if mod(s,2) == 1, ylabel(ax,'RSS misfit [cm]'); else, set(ax,'YTickLabel',[]); end
    text(ax, 0.0, 1.0, sprintf('(%s) %s', lab(s), PT{s}), 'Units','normalized', ...
        'VerticalAlignment','bottom','FontName','Times New Roman','FontSize',9);
end
axL = axes('Units','centimeters','Position',[x0(2) y0(3) pw ph],'Visible','off'); hold(axL,'on');
hL = gobjects(nM,1);
for m = 1:nM, hL(m) = bar(axL, nan, nan, 'FaceColor', C(m,:), 'EdgeColor','k'); hL(m).BaseLine.Visible = 'off'; end
legend(hL, MOD, 'Location','west','FontName','Times New Roman','FontSize',8);
exportgraphics(fh, fullfile(FIG,'Figure02.png'),'Resolution',600);
exportgraphics(fh, fullfile(FIG,'Figure02.pdf'),'ContentType','vector');
close(fh);
type(fullfile(OUT,'R11_Fig2_RSS.txt'))

function run_isolated(f)
    run(f);
end
