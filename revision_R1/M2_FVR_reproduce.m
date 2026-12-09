%% M2_FVR_reproduce.m  —  Reviewer 2, Major concern 2 (FVR, Eq. S2 / A2; "23 cm")
% [Repository copy, R1 revision] Only the path lines marked [repo] were adapted to the repository
% convention: run from the data root (the folder holding the input files); outputs are written to
% ./output, ./figures or ./tables under that folder. The computation is unchanged.
% Reproduces Figure S1 (FVR, coherence, control correlation) EXACTLY as computed by
% SWOT/asimetria_swot_vs_insituv5.m (the script that produced
% Estadisticas_MSLP/Master_TEST2_Asimetria_Dinamica_v4_MSLP.xlsx, i.e. the submitted values),
% and adds the quantities needed to (i) state the formula that was actually implemented and
% (ii) identify how the "approximately 23 cm of added variability" was obtained.
%
% Implemented FVR (v5, line 131-132):
%   FVR = 100*(1 - var(SSHA_DAC)/var(SSHA_IB))
%   on residual series (tide-removed with FES2022b, IB- or DAC-corrected) sampled at the SWOT
%   overpass times, outlier-cleaned, mean-removed, intersected, interpolated (pchip) to a
%   uniform ~daily grid and linearly detrended. NOT band-pass filtered.
%
% Extra diagnostics (cm units):
%   s2_ib, s2_dac      variances (cm^2)          ds2 = s2_dac - s2_ib (cm^2)
%   s_ib, s_dac        std (cm)                  ds  = s_dac - s_ib   (cm)
%   sq_ds2             sqrt(|ds2|) (cm)          s_D = std(eta_dyn)   (cm)
%   FVRb               band-limited FVR, 2-10 d: 1 - int(P_dac)/int(P_ib) over 2-10 d
%                      (Welch, same 30-d Hann window and 50% overlap as the coherence)
%
% Run:  matlab -batch "run('<this file>')"
clear; close all; clc;
HERE = pwd;   % [repo] was: fileparts(mfilename('fullpath'))
ROOT = pwd;   % [repo] data root; was: extractBefore(HERE, [filesep 'Paper_2026a'])
OUT  = fullfile(HERE,'output'); if ~exist(OUT,'dir'); mkdir(OUT); end
cd(ROOT); input_dir = '.';

estaciones = {'SBE26','PDESEADO','LANDER','CARINA','VEGA'};   % N -> S
nombres    = {'G. San Matias','P. Deseado','Lander','Carina','Vega-Pleyade'};
dacs       = {'Trad','CalVal','MSAS','SIROCCO','ERA5'};
config.max_homogeneity_iterations = 5;

R = table();   % long-format results
modes = {'v5_exact','tol_1h','tol_noJun'};   % v5: intersect on round(t*86400); tol: nearest pass within 1 h; tol_noJun: tol_1h without the 8-11 Jun 2023 storm surge (sensitivity)
for im = 1:numel(modes)
mode = modes{im};
for i = 1:numel(estaciones)
    est = estaciones{i};
    f_ib = fullfile(input_dir,'series_FES2022vsFES2022_DACMSLPERA5', sprintf('%s_FES2022vsFES2022_DACMSLPERA5.xlsx', est));
    [t_ib, in_ib, sw_ib] = load_and_clean(f_ib, '', false, config);
    for j = 1:numel(dacs)
        dac = dacs{j};
        switch dac
            case {'Trad','CalVal','MSAS'}
                f_d = fullfile(input_dir,'Paper_2025a','FES2022vsFES2022', sprintf('%s_FES2022vFES2022.xlsx', est));
                [t_d, in_d, sw_d] = load_and_clean(f_d, dac, true, config);
            case 'SIROCCO'
                f_d = fullfile(input_dir,'series_FES2022vsFES2022', sprintf('%s_FES2022vsFES2022.xlsx', est));
                [t_d, in_d, sw_d] = load_and_clean(f_d, '', false, config);
            case 'ERA5'
                f_d = fullfile(input_dir,'series_FES2022vsFES2022_DACERA5', sprintf('%s_FES2022vsFES2022_DACERA5.xlsx', est));
                [t_d, in_d, sw_d] = load_and_clean(f_d, '', false, config);
        end
        if isempty(t_d) || isempty(t_ib); continue; end
        % ---- identical to v5 -------------------------------------------------
        if strcmp(mode,'v5_exact')
            key_ib = round(t_ib*86400); key_d = round(t_d*86400);
            [~, ia, ibx] = intersect(key_ib, key_d);
        else   % 'tol_1h' and 'tol_noJun'
            [ia, ibx] = match_tol(t_ib, t_d, 1/24);
        end
        nmatch = numel(ia);
        if numel(ia) < 30 && numel(t_ib) == numel(t_d)
            ia = (1:numel(t_ib))'; ibx = ia;
        elseif numel(ia) < 30
            continue;
        end
        tA = t_ib(ia);
        M  = [in_ib(ia), sw_ib(ia), in_d(ibx), sw_d(ibx)];
        ok = all(~isnan(M),2);
        if strcmp(mode,'tol_noJun'); ok(tA >= datenum(2023,6,8) & tA < datenum(2023,6,12)) = false; end
        if sum(ok) < 30; continue; end
        i1 = find(ok,1,'first'); i2 = find(ok,1,'last');
        tA = tA(i1:i2); M = M(i1:i2,:); ok = ok(i1:i2);
        maxgap = max(diff(tA(ok))); nok = sum(ok);
        dt = median(diff(tA(ok)));
        tu = (tA(1):dt:tA(end))';
        Fu = nan(numel(tu),4);
        for c = 1:4; Fu(:,c) = interp1(tA(ok), M(ok,c), tu, 'pchip'); end
        Fu = detrend(Fu);
        in_ibU = Fu(:,1); sw_ibU = Fu(:,2); in_dU = Fu(:,3); sw_dU = Fu(:,4);
        D_in = in_ibU - in_dU;  D_sw = sw_ibU - sw_dU;
        fs = 1/dt; wl = round(30/dt); if wl > numel(tu); wl = numel(tu); end
        nov = round(wl/2); win = hanning(wl);
        [c_sw, fq] = mscohere(D_sw, sw_ibU, win, nov, wl, fs);
        [c_in, ~ ] = mscohere(D_in, in_ibU, win, nov, wl, fs);
        band = (1./fq >= 2) & (1./fq <= 10);
        [pxy_sw,~] = cpsd(D_sw, sw_ibU, win, nov, wl, fs); [pxy_in,~] = cpsd(D_in, in_ibU, win, nov, wl, fs);
        lag_sw = (angle(pxy_sw)*(180/pi))./(360*fq)*24; lag_in = (angle(pxy_in)*(180/pi))./(360*fq)*24;
        LW_sw = sum(abs(lag_sw(band)).*c_sw(band)/sum(c_sw(band))); LW_in = sum(abs(lag_in(band)).*c_in(band)/sum(c_in(band)));
        % ---- band-limited variances (Welch, same window) -----------------------
        [P, f2] = pwelch([in_ibU in_dU sw_ibU sw_dU], win, nov, wl, fs);
        b2 = (1./f2 >= 2) & (1./f2 <= 10); df = f2(2)-f2(1);
        Vb = sum(P(b2,:),1)*df*1e4;                       % cm^2 in 2-10 d
        for side = 1:2
            if side==1, s='SWOT'; ib=sw_ibU; dd=sw_dU; DD=D_sw; g2=mean(c_sw(band)); lw=LW_sw; vbi=Vb(3); vbd=Vb(4);
            else,       s='InSitu'; ib=in_ibU; dd=in_dU; DD=D_in; g2=mean(c_in(band)); lw=LW_in; vbi=Vb(1); vbd=Vb(2); end
            s2i = var(ib)*1e4; s2d = var(dd)*1e4;          % cm^2
            row = table(string(mode), string(nombres{i}), string(dac), string(s), nmatch, nok, maxgap, numel(tu), dt, ...
                100*(1 - s2d/s2i), 100*(1 - vbd/vbi), g2, lw, corr(D_sw,D_in), ...
                s2i, s2d, s2d - s2i, sqrt(abs(s2d - s2i)), sqrt(s2i), sqrt(s2d), sqrt(s2d)-sqrt(s2i), std(DD)*100, ...
                vbi, vbd, ...
                'VariableNames', {'Mode','Station','DAC','Side','N_matched','N_valid','maxgap_d','N','dt_d', ...
                'FVR_pct','FVRband_2_10d_pct','gamma2_Deta_IB','lagw_h','ctrl_corr', ...
                's2_IB_cm2','s2_DAC_cm2','ds2_cm2','sqrt_abs_ds2_cm','s_IB_cm','s_DAC_cm','ds_cm','s_etadyn_cm', ...
                'Vband_IB_cm2','Vband_DAC_cm2'});
            R = [R; row]; %#ok<AGROW>
        end
    end
end
end
writetable(R, fullfile(OUT,'M2_FVR_reproduce.xlsx'));
fid = fopen(fullfile(OUT,'M2_FVR_reproduce.txt'),'w');
fprintf(fid,'%-8s %-14s %-8s %-6s %4s %4s %6s | %7s %9s %6s %6s %6s | %8s %8s %8s %7s %6s %6s %6s %6s\n','Mode','Station','DAC','Side','Nm','Nok','gap', ...
    'FVR%','FVRb2-10%','g2','lag_h','ctrl','s2IB','s2DAC','ds2','sq|ds2|','sIB','sDAC','ds','s_eta');
for k = 1:height(R)
    fprintf(fid,'%-8s %-14s %-8s %-6s %4d %4d %6.1f | %7.1f %9.1f %6.2f %6.1f %6.3f | %8.1f %8.1f %8.1f %7.1f %6.1f %6.1f %6.1f %6.1f\n', ...
        R.Mode(k), R.Station(k), R.DAC(k), R.Side(k), R.N_matched(k), R.N_valid(k), R.maxgap_d(k), R.FVR_pct(k), R.FVRband_2_10d_pct(k), R.gamma2_Deta_IB(k), R.lagw_h(k), R.ctrl_corr(k), ...
        R.s2_IB_cm2(k), R.s2_DAC_cm2(k), R.ds2_cm2(k), R.sqrt_abs_ds2_cm(k), R.s_IB_cm(k), R.s_DAC_cm(k), R.ds_cm(k), R.s_etadyn_cm(k));
end
fclose(fid); type(fullfile(OUT,'M2_FVR_reproduce.txt'));

%% ================= matching with tolerance (added for M2) =================
function [ia, ib] = match_tol(t1, t2, tol)
    ia = []; ib = [];
    for k = 1:numel(t1)
        [d, j] = min(abs(t2 - t1(k)));
        if d <= tol; ia(end+1,1) = k; ib(end+1,1) = j; end %#ok<AGROW>
    end
end
%% ================= local functions copied verbatim from asimetria_swot_vs_insituv5.m =================
function [t, insitu, swot] = load_and_clean(ruta, sheet, multis, config)
    t = []; insitu = []; swot = [];
    if ~exist(ruta,'file'); warning('No encontrado: %s', ruta); return; end
    try
        if multis
            opts = detectImportOptions(ruta,'Sheet',sheet,'ReadVariableNames',true);
        else
            opts = detectImportOptions(ruta,'ReadVariableNames',true);
        end
        for k = 2:numel(opts.VariableNames)
            opts = setvartype(opts, opts.VariableNames{k}, 'double');
        end
        T = readtable(ruta, opts);
    catch
        warning('No se pudo leer: %s', ruta); return;
    end

    [T, ~] = intelligent_outlier_removal(T, [2 3], config);

    m  = ~isnan(T{:,2}) & ~isnan(T{:,3});
    i1 = find(m, 1, 'first');
    if ~isempty(i1); T{i1,2} = NaN; T{i1,3} = NaN; end

    m = ~isnan(T{:,2}) & ~isnan(T{:,3});
    if sum(m) > 2
        T{:,2} = T{:,2} - mean(T{m,2});
        T{:,3} = T{:,3} - mean(T{m,3});
    end

    d = abs(T{:,3} - T{:,2}); bad = d > 0.8;
    T{bad,2} = NaN; T{bad,3} = NaN;

    traw = T{:,1};
    if isdatetime(traw); t = datenum(traw); else; t = traw; end
    insitu = T{:,2}; swot = T{:,3};
end

function cm = seq_cmap()
    a = [68 1 84; 59 82 139; 33 145 140; 94 201 98; 253 231 37]/255;
    x = linspace(0,1,size(a,1)); xi = linspace(0,1,256);
    cm = [interp1(x,a(:,1),xi)' interp1(x,a(:,2),xi)' interp1(x,a(:,3),xi)'];
end

function [dataTable, outlier_info_table] = intelligent_outlier_removal(dataTable, cols_to_check, config)
    dataTable_cleaned  = dataTable;
    outlier_candidates = table('Size',[0,3],'VariableTypes',{'double','double','double'}, ...
                               'VariableNames',{'RowIndex','ColIndex','DeviationValue'});
    last_removed_deviation = inf; halt_due_to_homogeneity = false;
    outlier_info_table = table();
    var_names = dataTable.Properties.VariableNames;

    for iter = 1:config.max_homogeneity_iterations + 1
        max_dev_this_pass = -1; candidate_row_idx = -1; candidate_col_idx = -1;
        for k = 1:length(cols_to_check)
            current_col  = cols_to_check(k);
            current_data = dataTable_cleaned{:, current_col};
            valid_mask   = ~isnan(current_data);
            if sum(valid_mask) < 3; continue; end
            data_clean   = current_data(valid_mask);
            data_mean    = mean(data_clean); data_std = std(data_clean);
            deviations   = abs(current_data - data_mean);
            [current_max_dev, current_idx] = max(deviations);
            if current_max_dev > (2*data_std) && current_max_dev > max_dev_this_pass
                max_dev_this_pass = current_max_dev;
                candidate_row_idx = current_idx; candidate_col_idx = current_col;
            end
        end
        if candidate_row_idx == -1; break; end
        if iter > 1 && (max_dev_this_pass <= (2/3)*last_removed_deviation); break; end
        if iter > config.max_homogeneity_iterations; halt_due_to_homogeneity = true; break; end

        outlier_candidates = [outlier_candidates; {candidate_row_idx, candidate_col_idx, max_dev_this_pass}]; %#ok<AGROW>
        last_removed_deviation = max_dev_this_pass;
        dataTable_cleaned{candidate_row_idx, candidate_col_idx} = NaN;
    end

    if ~halt_due_to_homogeneity && ~isempty(outlier_candidates)
        outlier_info_table = table('Size',[0,3],'VariableTypes',{'string','string','double'}, ...
                                   'VariableNames',{'Date','Variable','Deviation'});
        for k = 1:height(outlier_candidates)
            row_to_remove = outlier_candidates.RowIndex(k);
            col_to_remove = outlier_candidates.ColIndex(k);
            dev_value     = outlier_candidates.DeviationValue(k);
            outlier_date  = dataTable{row_to_remove, 1};
            variable_name = var_names{col_to_remove};
            if isnumeric(outlier_date)
                date_str = datestr(outlier_date, 'dd-mm-yyyy');
            else
                date_str = char(outlier_date);
            end
            outlier_info_table = [outlier_info_table; {date_str, variable_name, dev_value}]; %#ok<AGROW>
            dataTable{row_to_remove, col_to_remove} = NaN;
        end
    end
end