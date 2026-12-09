%% R17_coherence_CI.m
% [Repository copy, R1 revision] Only the path lines marked [repo] were adapted to the repository
% convention: run from the data root (the folder holding the input files); outputs are written to
% ./output, ./figures or ./tables under that folder. The computation is unchanged.
% Reviewer: "Absence of statistical significance in the coherences of Section 3.3".
% Internal check (NOT a new figure for the paper): uncertainty of the band-averaged
% coherence (2-10 d) of Fig. 4a and significance of the differences between corrections.
%
% Pipeline = cross_spectral_analysis_swot_vs_insitu_mslpv1.m (same series, same cleaning,
% pchip to uniform grid, detrend, Welch 30-d Hann, 50% overlap) -- copied from
% ../01_SanMatias_Representativeness/R1_SM_spatial_representativeness.m (variant ORIG,
% which reproduces Estadisticas_Spectra/Master_TEST1_Spectral_Coherence.xlsx).
%
% Uncertainty: delete-one-segment jackknife over the K Welch segments (Thomson & Chave, 1991),
% applied to z = atanh(sqrt(mean band gamma^2)); 95% CI with Student t(K-1).
% Differences: paired jackknife (same segment removed in both series) of z1 - z2.
clear; clc;
HERE = pwd;   % [repo] was: fileparts(mfilename('fullpath'))
ROOT = pwd;   % [repo] data root; was: extractBefore(HERE, [filesep 'Paper_2026a'])
OUT  = fullfile(HERE,'output'); if ~exist(OUT,'dir'); mkdir(OUT); end
old = cd(ROOT); c0 = onCleanup(@() cd(old));

STC  = {'SBE26','PDESEADO','LANDER','CARINA','VEGA'};
STN  = {'G. San Matias','P. Deseado','Lander','Carina','Vega-Pleyade'};
CORR = {'Trad','CalVal','MSAS','SIROCCO','ERA5','IB-MSLP'};
cfg.max_homogeneity_iterations = 5;
REF = readtable(fullfile('Estadisticas_Spectra','Master_TEST1_Spectral_Coherence.xlsx'),'Sheet',1); %#ok<NASGU>

nS = numel(STC); nC = numel(CORR);
G = nan(nS,nC); LO = G; HI = G; SEz = G; Kseg = G; Gpaper = G; Z = G;
ZJ = cell(nS,nC);                                  % leave-one-out z values
for s = 1:nS
    Rs = readtable(fullfile('Estadisticas_Spectra','Master_TEST1_Spectral_Coherence.xlsx'),'Sheet',STN{s});
    for c = 1:nC
        T = read_series(STC{s}, CORR{c}); if isempty(T); continue; end
        [x, y, dt] = prep_series(T, cfg);
        [g, gj, K] = coh_jack(x, y, dt);
        G(s,c) = g; Kseg(s,c) = K;
        z = atanh(sqrt(g)); zj = atanh(sqrt(gj));
        se = sqrt((K-1)/K * sum((zj - mean(zj)).^2));
        tq = tinv(0.975, K-1);
        LO(s,c) = tanh(max(z - tq*se,0))^2; HI(s,c) = tanh(z + tq*se)^2;
        SEz(s,c) = se; Z(s,c) = z; ZJ{s,c} = zj;
        r = strcmp(Rs.Correccion, CORR{c}); if any(r); Gpaper(s,c) = Rs.Coherencia_Media_2_10d(r); end
    end
end

% ---- table of gamma^2 with CI ----
fid = fopen(fullfile(OUT,'R17_summary.txt'),'w');
for f = [1 fid]
    fprintf(f,'Band-averaged coherence (2-10 d), jackknife 95%% CI over Welch segments (K per series)\n');
    fprintf(f,'Max |recomputed - Master_TEST1| = %.4f\n\n', max(abs(G - Gpaper),[],'all'));
    for s = 1:nS
        fprintf(f,'%-14s', STN{s});
        for c = 1:nC, fprintf(f,' %s %.2f [%.2f-%.2f] |', CORR{c}, G(s,c), LO(s,c), HI(s,c)); end
        fprintf(f,'  K=%d\n', Kseg(s,1));
    end
    % ---- IB vs each DAC ----
    fprintf(f,'\nIB-MSLP minus DAC (paired jackknife on z); * = significant at 95%%\n');
    ib = nC;
    for s = 1:nS
        fprintf(f,'%-14s', STN{s});
        for c = 1:nC-1
            [d, sig] = pair_test(Z(s,ib), Z(s,c), ZJ{s,ib}, ZJ{s,c});
            fprintf(f,' %s dz=%.2f%s |', CORR{c}, d, ternary(sig,'*',' '));
        end
        fprintf(f,'\n');
    end
    % ---- DAC vs DAC ----
    fprintf(f,'\nDAC vs DAC (paired jackknife on z); listed: pairs significant at 95%%\n');
    for s = 1:nS
        fprintf(f,'%-14s', STN{s}); any_sig = false;
        for a = 1:nC-1
            for b = a+1:nC-1
                [d, sig] = pair_test(Z(s,a), Z(s,b), ZJ{s,a}, ZJ{s,b});
                if sig; fprintf(f,' %s>%s(%.2f-%.2f)', ternary(d>0,CORR{a},CORR{b}), ternary(d>0,CORR{b},CORR{a}), ...
                        max(G(s,a),G(s,b)), min(G(s,a),G(s,b))); any_sig = true; end
            end
        end
        if ~any_sig; fprintf(f,' none'); end
        fprintf(f,'\n');
    end
end
fclose(fid);
save(fullfile(OUT,'R17_results.mat'),'G','LO','HI','Z','SEz','ZJ','Kseg','Gpaper','STN','CORR');

%% ------------------------------------------------------------------------
function [d, sig] = pair_test(z1, z2, zj1, zj2)
    n = min(numel(zj1), numel(zj2));          % segments paired by index (same time windows)
    dj = zj1(1:n) - zj2(1:n);
    se = sqrt((n-1)/n * sum((dj - mean(dj)).^2));
    d = z1 - z2; sig = abs(d) > tinv(0.975, n-1)*se;
end

function o = ternary(c, a, b)
    if c; o = a; else; o = b; end
end

function [g, gj, K] = coh_jack(x, y, dt)
    % Welch exactly as mscohere(x,y,hanning(wl),nov,wl,fs): segments, Hann window, nfft = wl
    fs = 1/dt; wl = round(30/dt); if wl > numel(x); wl = numel(x); end
    nov = round(wl/2); step = wl - nov; w = hanning(wl);
    K = floor((numel(x) - nov)/step);
    nf = floor(wl/2) + 1; f = (0:nf-1)'*fs/wl;
    band = (1./f >= 2) & (1./f <= 10);
    Sxx = zeros(nf,K); Syy = Sxx; Sxy = Sxx;
    for k = 1:K
        idx = (k-1)*step + (1:wl);
        X = fft(w.*x(idx)); Y = fft(w.*y(idx));
        X = X(1:nf); Y = Y(1:nf);
        Sxx(:,k) = abs(X).^2; Syy(:,k) = abs(Y).^2; Sxy(:,k) = conj(X).*Y;
    end
    cb = @(m) abs(sum(Sxy(:,m),2)).^2 ./ (sum(Sxx(:,m),2).*sum(Syy(:,m),2));
    c = cb(1:K); g = mean(c(band));
    gj = nan(K,1);
    for k = 1:K
        m = setdiff(1:K, k); ck = cb(m); gj(k) = mean(ck(band));
    end
end

function [in_f, sw_f, dt] = prep_series(dataTable, config)
    % verbatim preprocessing of spec_metrics (mslpv1)
    [dataTable_cleaned, ~] = intelligent_outlier_removal(dataTable, [2, 3], config);
    mask_comun = ~isnan(dataTable_cleaned{:, 2}) & ~isnan(dataTable_cleaned{:, 3});
    idx_first = find(mask_comun, 1, 'first');
    if ~isempty(idx_first); dataTable_cleaned{idx_first, 2} = NaN; dataTable_cleaned{idx_first, 3} = NaN; end
    mask_comun = ~isnan(dataTable_cleaned{:, 2}) & ~isnan(dataTable_cleaned{:, 3});
    if sum(mask_comun) > 2
        dataTable_cleaned{:, 2} = dataTable_cleaned{:, 2} - mean(dataTable_cleaned{mask_comun, 2});
        dataTable_cleaned{:, 3} = dataTable_cleaned{:, 3} - mean(dataTable_cleaned{mask_comun, 3});
    end
    diff_abs = abs(dataTable_cleaned{:, 3} - dataTable_cleaned{:, 2});
    idx_bad = diff_abs > 0.8;
    dataTable_cleaned{idx_bad, 2} = NaN; dataTable_cleaned{idx_bad, 3} = NaN;
    t_days = dataTable_cleaned{:, 1};
    idx_valid = ~isnan(dataTable_cleaned{:, 2}) & ~isnan(dataTable_cleaned{:, 3});
    i1 = find(idx_valid, 1, 'first'); i2 = find(idx_valid, 1, 'last');
    t_tr = t_days(i1:i2); in_tr = dataTable_cleaned{i1:i2, 2}; sw_tr = dataTable_cleaned{i1:i2, 3};
    ok = ~isnan(in_tr) & ~isnan(sw_tr);
    in_f = interp1(t_tr(ok), in_tr(ok), t_tr, 'pchip');
    sw_f = interp1(t_tr(ok), sw_tr(ok), t_tr, 'pchip');
    dt = median(diff(t_tr));
    in_f = detrend(in_f); sw_f = detrend(sw_f);
end

function T = read_series(est, corr)
    switch corr
        case {'Trad','CalVal','MSAS'}
            f = fullfile('Paper_2025a','FES2022vsFES2022', sprintf('%s_FES2022vFES2022.xlsx',est)); sh = corr;
        case 'SIROCCO'
            f = fullfile('series_FES2022vsFES2022', sprintf('%s_FES2022vsFES2022.xlsx',est)); sh = '';
        case 'ERA5'
            f = fullfile('series_FES2022vsFES2022_DACERA5', sprintf('%s_FES2022vsFES2022_DACERA5.xlsx',est)); sh = '';
        case 'IB-MSLP'
            f = fullfile('series_FES2022vsFES2022_DACMSLPERA5', sprintf('%s_FES2022vsFES2022_DACMSLPERA5.xlsx',est)); sh = '';
    end
    T = [];
    if ~exist(f,'file'); warning('Missing %s', f); return; end
    if isempty(sh); opts = detectImportOptions(f,'ReadVariableNames',true);
    else;           opts = detectImportOptions(f,'Sheet',sh,'ReadVariableNames',true); end
    for k = 2:numel(opts.VariableNames); opts = setvartype(opts, opts.VariableNames{k}, 'double'); end
    T = readtable(f, opts);
    if isdatetime(T{1,1}); T.(T.Properties.VariableNames{1}) = datenum(T{:,1}); end
end

function [dataTable, outlier_info_table] = intelligent_outlier_removal(dataTable, cols_to_check, config)
    % verbatim from the paper scripts (mslpv1)
    dataTable_cleaned  = dataTable;
    outlier_candidates = table('Size',[0,3],'VariableTypes',{'double','double','double'}, ...
                               'VariableNames',{'RowIndex','ColIndex','DeviationValue'});
    last_removed_deviation = inf; halt_due_to_homogeneity = false; outlier_info_table = table();
    for iter = 1:config.max_homogeneity_iterations + 1
        max_dev_this_pass = -1; candidate_row_idx = -1; candidate_col_idx = -1;
        for k = 1:length(cols_to_check)
            current_col  = cols_to_check(k); current_data = dataTable_cleaned{:, current_col};
            valid_mask   = ~isnan(current_data); if sum(valid_mask) < 3; continue; end
            data_clean = current_data(valid_mask); data_mean = mean(data_clean); data_std = std(data_clean);
            deviations = abs(current_data - data_mean); [current_max_dev, current_idx] = max(deviations);
            if current_max_dev > (2*data_std) && current_max_dev > max_dev_this_pass
                max_dev_this_pass = current_max_dev; candidate_row_idx = current_idx; candidate_col_idx = current_col;
            end
        end
        if candidate_row_idx == -1; break; end
        if iter > 1 && (max_dev_this_pass <= (2/3)*last_removed_deviation); break; end
        if iter > config.max_homogeneity_iterations; halt_due_to_homogeneity = true; break; end
        outlier_candidates = [outlier_candidates; {candidate_row_idx, candidate_col_idx, max_dev_this_pass}]; %#ok<AGROW>
        last_removed_deviation = max_dev_this_pass; dataTable_cleaned{candidate_row_idx, candidate_col_idx} = NaN;
    end
    if ~halt_due_to_homogeneity && ~isempty(outlier_candidates)
        for k = 1:height(outlier_candidates)
            dataTable{outlier_candidates.RowIndex(k), outlier_candidates.ColIndex(k)} = NaN;
        end
    end
    dataTable = dataTable_cleaned;
end
