%% R22_FigS_insitu_alias.m -- DRAFT supplementary / appendix figure (reply to comment 22)
% [Repository copy, R1 revision] Only the path lines marked [repo] were adapted to the repository
% convention: run from the data root (the folder holding the input files); outputs are written to
% ./output, ./figures or ./tables under that folder. The computation is unchanged.
% (a-e) Power spectra of the continuous in situ sea level (tides removed with FES2022b, no atmospheric
%       correction), one panel per station (manuscript order, north -> south), with the AR(1) red-noise
%       spectrum and its 95% confidence interval, the 2-10 d band, the 4.56-d SWOT period and the two
%       nearest periods that alias onto 4.56 d with the 0.99349-d revisit (30.5 h and 19.6 h).
%       Spectral method as in ../../Major/05_Poli2025_Positioning/FrequencySpectra_InSitu_SWOT (Welch, Tukey 0.5, 50% overlap,
%       AR(1) red noise with chi-square 95% CI and effective DOF), here with 30-day segments.
% (f)   Time-distance diagram: lag of maximum correlation (2-10 d band, hourly) of each station behind
%       Vega-Pleyade (southernmost) vs its distance from it, with the SWOT phase speed (12.86 +- 3.46 m/s)
%       drawn as in Fig. 6b. All south->north pairs (11-16 m/s) are written to the values file.
% Style : Times New Roman; station colours of the Fig. 1 map legend; SWOT mean/std as in Fig. 6b.
% Input : ../../Major/05_Poli2025_Positioning/FrequencySpectra_InSitu_SWOT/output/Spectra_series_and_PSD.mat (V1_TidesOnly)
% Output: figures/FigS_insitu_alias.png (+ .pdf), output/FigS_insitu_alias_values.txt
clear; clc; close all;
HERE = pwd;   % [repo] was: fileparts(mfilename('fullpath'))
S = load(fullfile(HERE, 'output', 'Spectra_series_and_PSD.mat'));   % [repo] was: ../../Major/05_Poli2025_Positioning/FrequencySpectra_InSitu_SWOT/output/
V = S.SER.V1_TidesOnly; st = S.st;
FIG = fullfile(HERE, 'figures'); OUT = fullfile(HERE, 'output');
FONT = 'Times New Roman'; FS = 10;
% station colours sampled from the Fig. 1 map legend of the manuscript
col = containers.Map({'San Matias', 'P. Deseado', 'Lander', 'Carina', 'Vega-Pleyade'}, ...
    {[255 95 0]/255, [0 193 122]/255, [130 41 207]/255, [255 42 38]/255, [0 132 255]/255});
ttl = containers.Map({'San Matias', 'P. Deseado', 'Lander', 'Carina', 'Vega-Pleyade'}, ...
    {'G. San Matías', 'P. Deseado', 'Lander', 'Carina', 'Vega-Pleyade'});
short = containers.Map({'San Matias', 'P. Deseado', 'Lander', 'Carina', 'Vega-Pleyade'}, {'SM', 'PD', 'LA', 'CA', 'VP'});
cRN = [0.15 0.15 0.15];                                                  % red-noise lines (black: Carina is red)
fsr = 1/0.99349; fa = 1/4.56; falias = [fsr - fa, fsr + fa];             % 0.787 and 1.226 cpd
SEG = 30; OVL = 0.5; ALPHA = 0.5;                                          % days, overlap, Tukey parameter
% ---- hourly series, Welch spectra, AR(1) red noise
H = struct([]);
for k = 1:numel(V)
    tc = V(k).tc(:); xc = V(k).xc(:); ok = ~isnan(tc) & ~isnan(xc);
    th = (ceil(min(tc(ok))*24):floor(max(tc(ok))*24))'/24; dt = 1/24;
    xh = detrend(fillmissing(interp1(tc(ok), xc(ok), th), 'linear'));
    nseg = round(SEG/dt); nov = round(OVL*nseg); w = tukeywin(nseg, ALPHA);
    [P, f] = pwelch(xh, w, nov, 2^14, 1/dt);                        % zero-padded for display
    dof = effective_dof(w, nseg, nov, numel(xh));
    % AR(1) fitted to DAILY MEANS (subtidal; as ../02, dt = 1 d). The hourly lag-1 autocorrelation is set by
    % residual tidal/high-frequency variability (r1 = 0.84-0.95) and gives an almost white null.
    nd = floor(numel(xh)/24); xd = mean(reshape(xh(1:24*nd), 24, nd), 1)'; xd = xd - mean(xd);
    r1 = sum(xd(1:end-1).*xd(2:end))/sum(xd(1:end-1).^2); rho = r1^dt;  % daily lag-1 -> hourly step
    rn = (2*dt)*var(xd, 1)*(1 - rho^2)./(1 - 2*rho*cos(2*pi*f*dt) + rho^2);
    H(k).name = V(k).name; H(k).t = th; H(k).x = xh; H(k).P = P; H(k).f = f; H(k).rn = rn;
    H(k).dof = dof; H(k).r1 = r1; H(k).ndays = th(end) - th(1); H(k).lat = st(k).lat; H(k).lon = st(k).lon;
end
qL = chi2inv(0.025, [H.dof])./[H.dof]; qU = chi2inv(0.975, [H.dof])./[H.dof];
[~, o] = sort([H.lat], 'descend'); H = H(o); qL = qL(o); qU = qU(o);   % manuscript order, north -> south
fig = figure('Units', 'centimeters', 'Position', [2 2 19 13], 'Color', 'w');
set(fig, 'DefaultAxesFontName', FONT, 'DefaultTextFontName', FONT, 'DefaultLegendFontName', FONT);
xw = 0.25; yh = 0.355; X = [0.075 0.40 0.725]; Y = [0.585 0.105];      % equal gaps (room for the y-label of f)
pos = {[X(1) Y(1)], [X(2) Y(1)], [X(3) Y(1)], [X(1) Y(2)], [X(2) Y(2)]};
lab = 'abcdef'; xl = [1/15 1.6]; yl = [1e-5 10]; cV = [0.45 0.45 0.45];   % vertical period lines (grey)
fid = fopen(fullfile(OUT, 'FigS_insitu_alias_values.txt'), 'w');
fprintf(fid, ['Welch, Tukey %.1f, %d-d segments, %d%% overlap; AR(1) red noise fitted to daily means; 95%% CI (chi2, effective DOF)\n' ...
    'Band averages +-0.03 cpd around 0.219 (4.56 d), 0.787 (30.5 h) and 1.226 cpd (19.6 h)\n' ...
    'station | days | DOF | r1(daily means) | PSD(4.56 d)/RN | PSD(4.56 d)/RN95up | max PSD/RN95up in 4-5.5 d | PSD(30.5 h)/PSD(4.56 d) | PSD(19.6 h)/PSD(4.56 d)\n'], ALPHA, SEG, 100*OVL);
for k = 1:numel(H)
    ax = axes('Position', [pos{k} xw yh]); hold(ax, 'on'); box(ax, 'on');
    hB = patch(ax, [1/10 1/2 1/2 1/10], [yl(1) yl(1) yl(2) yl(2)], [0.92 0.92 0.92], 'EdgeColor', 'none');
    b = H(k).f >= xl(1)*0.9 & H(k).f <= xl(2)*1.1;
    hR = plot(ax, H(k).f(b), H(k).rn(b), '--', 'Color', cRN, 'LineWidth', 0.9);
    hC = plot(ax, H(k).f(b), H(k).rn(b)*qU(k), ':', 'Color', cRN, 'LineWidth', 0.9);
    plot(ax, H(k).f(b), H(k).rn(b)*qL(k), ':', 'Color', cRN, 'LineWidth', 0.9, 'HandleVisibility', 'off');
    hS = plot(ax, H(k).f(b), H(k).P(b), '-', 'Color', col(H(k).name), 'LineWidth', 1.4);
    xline(ax, fa, '-', 'Color', cV, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    xline(ax, falias, '-.', 'Color', cV, 'LineWidth', 0.9, 'HandleVisibility', 'off');
    set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', xl, 'YLim', yl, 'Layer', 'top', 'TickDir', 'in', ...
        'XTick', 1./[10 5 2 1], 'XTickLabel', {'10 d', '5 d', '2 d', '1 d'}, 'YTick', 10.^(-5:1), ...
        'FontName', FONT, 'FontSize', FS, 'XMinorTick', 'off', 'YMinorTick', 'off');
    grid(ax, 'on'); ax.GridAlpha = 0.12; ax.MinorGridAlpha = 0;
    if ismember(k, [1 4]), ylabel(ax, 'PSD [m^2/cpd]'); else, set(ax, 'YTickLabel', []); end
    if k >= 4, xlabel(ax, 'Period'); end
    text(ax, 0, 1.0, sprintf('(%s) %s', lab(k), ttl(H(k).name)), 'Units', 'normalized', ...
        'VerticalAlignment', 'bottom', 'FontSize', FS + 1, 'FontName', FONT);
    if k == 1
        lp = {'FontSize', FS - 2, 'Rotation', 90, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Color', [0.3 0.3 0.3]};
        text(ax, fa*0.97, 8, '4.56 d', lp{:});
        text(ax, falias(1)*0.97, 8, '30.5 h', lp{:});
        text(ax, falias(2)*0.97, 8, '19.6 h', lp{:});
        hK = plot(ax, nan, nan, 'k-', 'LineWidth', 1.4);                   % generic legend key (colour = station)
        legend(ax, [hK hR hC hB], {'In situ', 'Red noise (AR1)', '95% CI', '2–10 d band'}, 'Location', 'southwest', ...
            'FontSize', FS - 2, 'FontName', FONT, 'Box', 'off', 'Color', 'none');
    end
    bp = @(Q, fc) mean(Q(H(k).f > fc - 0.03 & H(k).f < fc + 0.03));
    pk = H(k).f >= 1/5.5 & H(k).f <= 1/4;
    fprintf(fid, '%-12s | %.0f | %.0f | %.4f | %.1f | %.2f | %.2f | %.3f | %.3f\n', H(k).name, H(k).ndays, H(k).dof, H(k).r1, ...
        bp(H(k).P, fa)/bp(H(k).rn, fa), bp(H(k).P, fa)/(bp(H(k).rn, fa)*qU(k)), max(H(k).P(pk)./(H(k).rn(pk)*qU(k))), ...
        bp(H(k).P, falias(1))/bp(H(k).P, fa), bp(H(k).P, falias(2))/bp(H(k).P, fa));
end
fclose(fid);
% ---- (f) lag vs distance (south -> north pairs; 2-10 d Butterworth band, hourly)
ax2 = axes('Position', [X(3) Y(2) xw yh]); hold(ax2, 'on'); box(ax2, 'on');
[bb, aa] = butter(4, [1/10 1/2]/12, 'bandpass');
north = {'P. Deseado', 'San Matias'}; R = []; names = {}; src = {}; dst = {};
for i = 1:numel(H)
    for j = 1:numel(H)
        if H(j).lat <= H(i).lat || ~any(strcmp(H(j).name, north)); continue; end
        [~, ia, ib] = intersect(round(H(i).t*24), round(H(j).t*24));
        a = filtfilt(bb, aa, H(i).x(ia)); c = filtfilt(bb, aa, H(j).x(ib));
        [r, lags] = xcorr(a - mean(a), c - mean(c), 72, 'coeff'); lagh = -lags; [rm, im] = max(r);
        dkm = deg2km(distance(H(i).lat, H(i).lon, H(j).lat, H(j).lon));
        R(end+1, :) = [dkm lagh(im) rm]; names{end+1} = [short(H(i).name) '-' short(H(j).name)]; %#ok<AGROW,SAGROW>
        src{end+1} = H(i).name; dst{end+1} = H(j).name; %#ok<AGROW,SAGROW>
    end
end
% time-distance diagram (as the Hovmoller of Fig. 6a): each station's lag behind Vega-Pleyade, the
% southernmost station, against its distance from it. The slope of the points is the phase speed.
iv = find(strcmp({H.name}, 'Vega-Pleyade')); L = nan(numel(H), 3);   % [distance km, lag h, r]
for j = 1:numel(H)
    if j == iv, L(j, :) = [0 0 1]; continue; end
    [~, ia, ib] = intersect(round(H(iv).t*24), round(H(j).t*24));
    a = filtfilt(bb, aa, H(iv).x(ia)); c = filtfilt(bb, aa, H(j).x(ib));
    [r, lags] = xcorr(a - mean(a), c - mean(c), 72, 'coeff'); lagh = -lags; [rm, im] = max(r);
    L(j, :) = [deg2km(distance(H(iv).lat, H(iv).lon, H(j).lat, H(j).lon)), lagh(im), rm];
end
c0 = 12.86; dc = 3.46; t = linspace(0, 40, 50);                       % SWOT phase speed (Fig. 6b), km/h = 3.6 m/s
fill(ax2, [t fliplr(t)], [t*3.6*(c0 + dc) fliplr(t*3.6*(c0 - dc))], [0.85 0.85 0.85], 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(ax2, t, t*3.6*c0, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');
hP = gobjects(numel(H), 1);
for j = 1:numel(H)                                                     % north -> south, legend in map order
    hP(j) = plot(ax2, L(j, 2), L(j, 1), 'o', 'MarkerSize', 7, 'MarkerFaceColor', col(H(j).name), ...
        'MarkerEdgeColor', [0.1 0.1 0.1], 'LineWidth', 0.7);
end
set(ax2, 'XLim', [-1.5 35], 'YLim', [-60 1500], 'XTick', 0:10:30, 'YTick', 0:500:1500, ...
    'FontName', FONT, 'FontSize', FS, 'TickDir', 'in', 'Layer', 'top');
grid(ax2, 'on'); ax2.GridAlpha = 0.12;
xlabel(ax2, 'Lag behind Vega-Pleyade [h]'); ylabel(ax2, 'Distance northward [km]');
text(ax2, 0, 1.0, '(f) Arrival of the 2–10 d signal', 'Units', 'normalized', 'VerticalAlignment', 'bottom', 'FontSize', FS + 1);
lg = legend(ax2, hP, cellfun(@(n) ttl(n), {H.name}, 'UniformOutput', false), 'Location', 'northwest', ...
    'FontSize', FS - 2, 'FontName', FONT, 'Box', 'off');
lg.ItemTokenSize = [8 8]; drawnow;                                       % narrow keys, pinned to the left edge
lg.Position(1:2) = [ax2.Position(1) + 0.002, ax2.Position(2) + ax2.Position(4) - lg.Position(4) - 0.006];
text(ax2, 0.97, 0.04, {'Dashed line and grey band:', 'SWOT, 12.86 ± 3.46 m/s'}, 'Units', 'normalized', 'FontSize', FS - 2.5, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Color', [0.3 0.3 0.3]);
fid = fopen(fullfile(OUT, 'FigS_insitu_alias_values.txt'), 'a');
fprintf(fid, '\nPanel f: lag behind Vega-Pleyade (2-10 d band, hourly)\nstation | distance km | lag h | r | speed m/s\n');
for j = 1:numel(H)   % speed only where the lag exceeds the 1-h resolution
    if L(j, 2) > 1, sp = sprintf('%.1f', L(j, 1)*1e3/(L(j, 2)*3600)); else, sp = '- (lag <= 1 h resolution)'; end
    fprintf(fid, '%s | %.0f | %d | %.2f | %s\n', H(j).name, L(j, 1), L(j, 2), L(j, 3), sp);
end
fprintf(fid, '\nAll south -> north pairs (cited in the response: 11-16 m/s)\npair | distance km | lag h | r | speed m/s\n');
for n = 1:size(R, 1); fprintf(fid, '%s | %.0f | %d | %.2f | %.1f\n', names{n}, R(n, 1), R(n, 2), R(n, 3), R(n, 1)*1e3/(R(n, 2)*3600)); end
fclose(fid);
exportgraphics(fig, fullfile(FIG, 'FigS_insitu_alias.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(FIG, 'FigS_insitu_alias.pdf'), 'ContentType', 'vector');

function dof = effective_dof(w, nperseg, nov, n)   % same as ../02 (Welch effective DOF)
    step = nperseg - nov;
    if step <= 0 || n < nperseg, dof = 2; return; end
    K = max(1, 1 + floor((n - nperseg)/step));
    if K == 1 || nov == 0, dof = max(2, 2*K); return; end
    E = sum(w.^2); st_ = 0;
    for m = 1:(K-1)
        lag = m*step; if lag >= nperseg, break; end
        c = sum(w(1:end-lag).*w(1+lag:end))/E; st_ = st_ + (1-m/K)*c^2;
    end
    dof = max(2, 2*max(1, min(K, K/(1+2*st_))));
end
