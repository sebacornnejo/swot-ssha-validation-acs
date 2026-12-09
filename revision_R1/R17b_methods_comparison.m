%% R17b_methods_comparison.m
% [Repository copy, R1 revision] Only the path lines marked [repo] were adapted to the repository
% convention: run from the data root (the folder holding the input files); outputs are written to
% ./output, ./figures or ./tables under that folder. The computation is unchanged.
% Internal check (NOT for the paper): does the answer to the reviewer depend on HOW the
% uncertainty of the band-averaged coherence (2-10 d) is estimated?
%
% Same pipeline as Fig. 4 (mslpv1; copied from R17_coherence_CI.m, which reproduces
% Master_TEST1 exactly). Four approaches compared:
%  A) Analytical, textbook (Bendat & Piersol 2010; Thomson & Emery 2014):
%       - zero-coherence 95% level per bin: 1 - 0.05^(1/(nd-1))
%       - Fisher z CI with nd_eff (Welch overlap, Percival & Walden 1993) and
%         band averaging over B_eff independent bins (Hann bin-to-bin correlation)
%       - differences: two-sample z test assuming independent estimates (conservative)
%  B) Monte Carlo null (Ebisuzaki 1997): random-phase surrogates of the SWOT series that keep
%       its spectrum (spectral analogue of the shuffle test used for r in Sec. 2.2)
%  C) Monte Carlo moving-block bootstrap of 30-d windows (Kunsch 1989; Wilks 2011): K random
%       30-d windows drawn with replacement; SAME windows for all corrections (paired)
%  D) Delete-one-segment jackknife (Thomson & Chave 1991) -- R17_coherence_CI.m
clear; clc; rng(17);
HERE = pwd;   % [repo] was: fileparts(mfilename('fullpath'))
ROOT = pwd;   % [repo] data root; was: extractBefore(HERE, [filesep 'Paper_2026a'])
OUT  = fullfile(HERE,'output'); if ~exist(OUT,'dir'); mkdir(OUT); end
old = cd(ROOT); c0 = onCleanup(@() cd(old));

STC  = {'SBE26','PDESEADO','LANDER','CARINA','VEGA'};
STN  = {'G. San Matias','P. Deseado','Lander','Carina','Vega-Pleyade'};
CORR = {'Trad','CalVal','MSAS','SIROCCO','ERA5','IB-MSLP'};
cfg.max_homogeneity_iterations = 5;
NB = 5000; NSUR = 2000; ib = 6;
nS = numel(STC); nC = numel(CORR);

G = nan(nS,nC); Kseg = nan(nS,1); NDeff = Kseg; Beff = Kseg; Bn = Kseg;
A_lo = G; A_hi = G; A_thr_bin = Kseg; A_thr_binK = Kseg;
S_thr = G;                                 % surrogate 95% level of band-mean gamma^2
M_lo = G; M_hi = G; M_med = G;             % bootstrap percentile CI
pB_ib = nan(nS,nC); pA_ib = pB_ib;         % p-values IB - DAC (bootstrap, analytic)
BOOT = cell(nS,1); LOO = cell(nS,1); SEGT = cell(nS,1);

for s = 1:nS
    X = cell(1,nC); Y = X; TT = X; dt = nan(1,nC);
    for c = 1:nC
        T = read_series(STC{s}, CORR{c});
        [Y{c}, X{c}, dt(c), TT{c}] = prep_series(T, cfg);   % Y = in situ, X = SWOT
    end
    dtc = dt(ib); wl = round(30/dtc); nov = round(wl/2); step = wl - nov; w = hanning(wl);
    nf = floor(wl/2)+1; f = (0:nf-1)'/(dtc*wl); band = (1./f >= 2) & (1./f <= 10);
    % --- base estimates (must equal Fig. 4a) ---
    for c = 1:nC
        st = 1:step:(numel(X{c})-wl+1); st = st(1:floor((numel(X{c})-nov)/step));
        G(s,c) = cohband(X{c}, Y{c}, st, w, band, nf);
        if c == ib
            K = numel(st); Kseg(s) = K;
            SEGT{s} = TT{c}(st);                         % start date of each Welch segment
            loo = nan(K,1);
            for k = 1:K, loo(k) = cohband(X{c}, Y{c}, st(setdiff(1:K,k)), w, band, nf); end
            LOO{s} = loo;
        end
    end
    % --- A) analytical ---
    h = w/sqrt(sum(w.^2)); rho = zeros(K-1,1);
    for m = 1:K-1, sh = m*step; if sh < wl; rho(m) = sum(h(1:wl-sh).*h(1+sh:wl)); end; end
    nu = 2*K / (1 + 2*sum((1-(1:K-1)'/K).*rho.^2));      % Percival & Walden (1993) EDOF
    nd = nu/2; NDeff(s) = nd;
    B = sum(band); Bn(s) = B; n = (0:wl-1)';
    cj = arrayfun(@(j) abs(sum(w.^2.*exp(-1i*2*pi*j*n/wl)))^2/sum(w.^2)^2, 1:B-1)';
    Beff(s) = B / (1 + 2*sum((1-(1:B-1)'/B).*cj));
    A_thr_bin(s)  = 1 - 0.05^(1/(nd-1));                % per-bin zero-coherence level (nd_eff)
    A_thr_binK(s) = 1 - 0.05^(1/(K-1));                 % same with nd = K (Thomson & Emery form)
    sz = 1/sqrt(2*(nd-1)) / sqrt(Beff(s));              % sd of Fisher z of the band mean
    for c = 1:nC
        z = atanh(sqrt(G(s,c)));
        A_lo(s,c) = tanh(max(z-1.96*sz,0))^2; A_hi(s,c) = tanh(z+1.96*sz)^2;
        if c ~= ib
            dz = atanh(sqrt(G(s,ib))) - z;
            pA_ib(s,c) = 2*(1-normcdf(abs(dz)/(sqrt(2)*sz)));
        end
    end
    % --- B) Monte Carlo null: random-phase surrogates of SWOT series ---
    for c = 1:nC
        xs = X{c}; N = numel(xs); Fx = fft(xs); gnull = nan(NSUR,1);
        st = 1:step:(N-wl+1); st = st(1:floor((N-nov)/step));
        for r = 1:NSUR
            ph = exp(1i*2*pi*rand(N,1)); ph(1) = 1;
            if mod(N,2)==0; ph(N/2+1) = 1; ph(N/2+2:N) = conj(ph(N/2:-1:2));
            else;           ph((N+3)/2:N) = conj(ph((N+1)/2:-1:2)); end
            sur = real(ifft(Fx.*ph));
            gnull(r) = cohband(sur, Y{c}, st, w, band, nf);
        end
        S_thr(s,c) = prctile(gnull, 95);
    end
    % --- C) Monte Carlo moving-block bootstrap of 30-d windows (paired across corrections) ---
    tIB = TT{ib}; nst = numel(tIB) - wl + 1; Gb = nan(NB,nC);
    for b = 1:NB
        t0 = tIB(randi(nst, K, 1));
        for c = 1:nC
            Nc = numel(X{c}); stc = zeros(K,1);
            for k = 1:K
                i0 = find(TT{c} >= t0(k) - dtc/2, 1, 'first'); if isempty(i0); i0 = Nc-wl+1; end
                stc(k) = min(i0, Nc-wl+1);
            end
            Gb(b,c) = cohband(X{c}, Y{c}, stc, w, band, nf);
        end
    end
    BOOT{s} = Gb;
    M_lo(s,:) = prctile(Gb, 2.5); M_hi(s,:) = prctile(Gb, 97.5); M_med(s,:) = median(Gb);
    for c = 1:nC-1
        d = Gb(:,ib) - Gb(:,c); pB_ib(s,c) = min(1, 2*min(mean(d<=0), mean(d>=0)));
    end
end

% ---- D) jackknife results ----
J = load(fullfile(HERE,'output','R17_results.mat'));

% ---- report ----
fid = fopen(fullfile(OUT,'R17b_summary.txt'),'w');
for fo = [1 fid]
    fprintf(fo,'Band-mean gamma^2 (2-10 d). Max |G - jackknife script| = %.4f\n', max(abs(G - J.G),[],'all'));
    fprintf(fo,'\nDegrees of freedom: K segments, nd_eff (Welch overlap), B bins in band, B_eff\n');
    for s = 1:nS
        fprintf(fo,'%-14s K=%d nd_eff=%.2f B=%d B_eff=%.1f  per-bin zero-coh 95%%: %.2f (nd=K) %.2f (nd_eff)\n', ...
            STN{s}, Kseg(s), NDeff(s), Bn(s), Beff(s), A_thr_binK(s), A_thr_bin(s));
    end
    fprintf(fo,'\nB) Monte Carlo (random-phase surrogates) 95%% level of band-mean gamma^2 vs observed\n');
    for s = 1:nS
        fprintf(fo,'%-14s', STN{s});
        for c = 1:nC, fprintf(fo,' %s %.2f/%.2f%s |', CORR{c}, G(s,c), S_thr(s,c), ternary(G(s,c)>S_thr(s,c),'*',' ')); end
        fprintf(fo,'\n');
    end
    fprintf(fo,'\n95%% CI of band-mean gamma^2:  A=analytic  M=bootstrap(percentile)  J=jackknife\n');
    for s = 1:nS
        for c = 1:nC
            fprintf(fo,'%-14s %-8s %.2f  A[%.2f-%.2f]  M[%.2f-%.2f] (med %.2f)  J[%.2f-%.2f]\n', STN{s}, CORR{c}, G(s,c), ...
                A_lo(s,c), A_hi(s,c), M_lo(s,c), M_hi(s,c), M_med(s,c), J.LO(s,c), J.HI(s,c));
        end
    end
    fprintf(fo,'\nIB minus DAC: p-values  (A analytic, independent;  M bootstrap, paired);  * p<0.05\n');
    for s = 1:nS
        fprintf(fo,'%-14s', STN{s});
        for c = 1:nC-1
            fprintf(fo,' %s A%.3f%s M%.3f%s |', CORR{c}, pA_ib(s,c), ternary(pA_ib(s,c)<0.05,'*',' '), ...
                pB_ib(s,c), ternary(pB_ib(s,c)<0.05,'*',' '));
        end
        fprintf(fo,'\n');
    end
    fprintf(fo,'\nDAC vs DAC (bootstrap, paired): pairs with p<0.05\n');
    for s = 1:nS
        fprintf(fo,'%-14s', STN{s}); Gb = BOOT{s}; anys = false;
        for a = 1:nC-1
            for b = a+1:nC-1
                d = Gb(:,a) - Gb(:,b); p = min(1, 2*min(mean(d<=0), mean(d>=0)));
                if p < 0.05
                    if G(s,a) > G(s,b); hi_ = a; lo_ = b; else; hi_ = b; lo_ = a; end
                    fprintf(fo,' %s>%s(%.2f/%.2f,p=%.3f)', CORR{hi_}, CORR{lo_}, G(s,hi_), G(s,lo_), p); anys = true;
                end
            end
        end
        if ~anys; fprintf(fo,' none'); end; fprintf(fo,'\n');
    end
    fprintf(fo,'\nIB-only coherence leaving out each Welch segment (start date): which window drives the spread\n');
    for s = 1:nS
        fprintf(fo,'%-14s all=%.2f |', STN{s}, G(s,ib));
        for k = 1:Kseg(s), fprintf(fo,' -%s: %.2f |', datestr(SEGT{s}(k),'dd-mmm'), LOO{s}(k)); end
        fprintf(fo,'\n');
    end
end
fclose(fid);
save(fullfile(OUT,'R17b_results.mat'),'G','Kseg','NDeff','Bn','Beff','A_lo','A_hi','A_thr_bin','A_thr_binK', ...
    'S_thr','M_lo','M_hi','M_med','pA_ib','pB_ib','BOOT','LOO','SEGT','STN','CORR');

%% ------------------------------------------------------------------------
function g = cohband(x, y, st, w, band, nf)
    wl = numel(w); Sxx = zeros(nf,1); Syy = Sxx; Sxy = Sxx;
    for k = 1:numel(st)
        idx = st(k) + (0:wl-1);
        Xf = fft(w.*x(idx)); Yf = fft(w.*y(idx)); Xf = Xf(1:nf); Yf = Yf(1:nf);
        Sxx = Sxx + abs(Xf).^2; Syy = Syy + abs(Yf).^2; Sxy = Sxy + conj(Xf).*Yf;
    end
    c = abs(Sxy).^2 ./ (Sxx.*Syy); g = mean(c(band));
end

function o = ternary(c, a, b)
    if c; o = a; else; o = b; end
end

function [in_f, sw_f, dt, t_tr] = prep_series(dataTable, config)
    % verbatim preprocessing of spec_metrics (mslpv1); also returns the time vector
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
