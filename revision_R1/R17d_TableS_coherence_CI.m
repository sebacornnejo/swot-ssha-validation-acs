%% R17d_TableS_coherence_CI.m
% [Repository copy, R1 revision] Only the path lines marked [repo] were adapted to the repository
% convention: run from the data root (the folder holding the input files); outputs are written to
% ./output, ./figures or ./tables under that folder. The computation is unchanged.
% Supporting Information table: band-mean coherence (2-10 d) of Fig. 4a with analytical 95% CI
% (Bendat & Piersol 2010; Thomson & Emery 2014). Marks DACs significantly below the IB-only value
% (paired Monte Carlo bootstrap of 30-d windows, p < 0.05). Reads output/R17b_results.mat.
clear; clc;
HERE = pwd;   % [repo] was: fileparts(mfilename('fullpath')); reads ./output/R17b_results.mat
R = load(fullfile(HERE,'output','R17b_results.mat'));
TAB = fullfile(HERE,'tables'); if ~exist(TAB,'dir'); mkdir(TAB); end
stn = {'San Matías','Puerto Deseado','Lander','Carina','Vega–Pleyade'};
hdr = {'Station','DAC-Trad','DAC-CalVal','DAC-MSAS','DAC-SIROCCO','DAC-ERA5','IB'};
C = cell(numel(stn), 7);
for s = 1:numel(stn)
    C{s,1} = stn{s};
    for c = 1:6
        mark = '';
        if c < 6 && R.pB_ib(s,c) < 0.05; mark = '*'; end
        C{s,c+1} = sprintf('%.2f%s [%.2f–%.2f]', R.G(s,c), mark, R.A_lo(s,c), R.A_hi(s,c));
    end
end
T = cell2table(C, 'VariableNames', matlab.lang.makeValidName(hdr));
writetable(T, fullfile(TAB,'TableS_coherence_CI.xlsx'));
fid = fopen(fullfile(TAB,'TableS_coherence_CI.md'),'w','n','UTF-8');
fprintf(fid,'| %s |\n', strjoin(hdr,' | ')); fprintf(fid,'|%s\n', repmat('---|',1,7));
for s = 1:numel(stn), fprintf(fid,'| %s |\n', strjoin(C(s,:),' | ')); end
fprintf(fid,'\nChance level (Monte Carlo, 95%%): %.2f–%.2f\n', min(R.S_thr(:)), max(R.S_thr(:)));
fclose(fid);
type(fullfile(TAB,'TableS_coherence_CI.md'));
