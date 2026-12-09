%% FigB1_Hovmoller_DACs.m -- Figure B1: latitude-time Hovmoller diagrams of high-pass-filtered (< 10 d)
% SWOT SSHA along pass 007 corrected with (a) DAC-Trad, (b) DAC-CalVal, (c) DAC-MSAS, (d) DAC-ERA5, (e) DAC-SIROCCO.
% Panel titles as in the revised manuscript.
% Run from the data root (the .mat files are loaded by relative name); the figure is written to ./figures.
% =========================================================================
% SCRIPT UNIFICADO: HOVMÖLLER COMPARATIVO DE 5 PANALES DE SSHA FILTRADO (R2024a PERFECT SCALE)
% =========================================================================
clear all; close all; clc;

% Añadir la ruta de la librería m_map si es necesario
try
    addpath("../../m_map1.4f");
catch
end

fprintf('=== INICIANDO CONFIGURACIÓN PARA HOVMÖLLERS DE 5 PANALES ===\n');

%% 1. CARGA DE DATOS DESDE LOS DIFERENTES ARCHIVOS .MAT
disp('Cargando datos de las 5 configuraciones de corrección...');

% A) Cargar datos de CalVal
calval_data = load('swot007L3_processed_re_na.mat');
sla_calval = calval_data.swot_re.sla;
long = calval_data.swot_re.lon; 
lat  = calval_data.swot_re.lat;
time_calval = calval_data.swot_re.t;
clear calval_data;

% B) Cargar datos de Default (baseline) y SIROCCO (florent)
florent_data = load('swot007L3_processed_reflorent_na.mat');
sla_default = florent_data.swot_na.sla; % Baseline tradicional
sla_florent = florent_data.swot_re.sla; % SIROCCO
time_base = florent_data.swot_na.t;
clear florent_data;

% C) Cargar datos de MSAS (Dinapoli et al., 2025)
msas_data = load('swot007L3_processed_reMSAS_na.mat');
sla_msas = msas_data.swot_re.sla; 
time_msas = msas_data.swot_re.t;
clear msas_data;

% D) Cargar datos de DAC-ERA5
era5_data = load('swot007L3_processed_reDACERA5_na.mat');
sla_era5 = era5_data.swot_re.sla;
time_era5 = era5_data.swot_re.t;
clear era5_data;

fprintf('Todos los conjuntos de datos han sido cargados con éxito.\n');

%% 2. MASKING COMÚN (Basado en el porcentaje de NaNs del campo Default)
fprintf('\n--- Aplicando Máscara Común por porcentaje de NaNs (Umbral 10%%) ---\n');
ntime = size(sla_default, 1);
for t = 1:ntime
    if t == 1
        nan_count = squeeze(isnan(sla_default(t,:,:)));   % [ny x nx]
    else
        nan_count = nan_count + squeeze(isnan(sla_default(t,:,:)));
    end
end
nan_pct = (nan_count / ntime) * 100;
nan_pct(nan_pct >= 10) = NaN; 
nan_pct = nan_pct .* 0 + 1;

% Aplicar la máscara común paso a paso a las 5 serie temporales completas
for t = 1:size(sla_default, 1)
    sla_default(t,:,:) = squeeze(sla_default(t,:,:)) .* nan_pct;
    sla_florent(t,:,:) = squeeze(sla_florent(t,:,:)) .* nan_pct;
end
for t = 1:size(sla_calval, 1)
    sla_calval(t,:,:) = squeeze(sla_calval(t,:,:)) .* nan_pct;
end
for t = 1:size(sla_msas, 1)
    sla_msas(t,:,:) = squeeze(sla_msas(t,:,:)) .* nan_pct;
end
for t = 1:size(sla_era5, 1)
    sla_era5(t,:,:) = squeeze(sla_era5(t,:,:)) .* nan_pct;
end

%% 3. FILTRADO TEMPORAL PASA-ALTO (10 DÍAS)
fprintf('\n--- Aplicando Filtros Temporales a los 5 conjuntos ---\n');
dt_days = nanmean(diff(time_base));
fs = 1 / dt_days; 
cutoff_freq = 1 / 10; % Corte a 10 días

sla_default_f = apply_filtering_methodology(sla_default, time_base, cutoff_freq, fs);
sla_calval_f  = apply_filtering_methodology(sla_calval, time_calval, cutoff_freq, fs);
sla_msas_f    = apply_filtering_methodology(sla_msas, time_msas, cutoff_freq, fs);
sla_era5_f    = apply_filtering_methodology(sla_era5, time_era5, cutoff_freq, fs);
sla_florent_f = apply_filtering_methodology(sla_florent, time_base, cutoff_freq, fs);

%% 4. COLAPSADO DE SWATH (PROMEDIO CROSS-TRACK)
fprintf('\n--- Reduciendo dimensión Cross-Track (Promedio) ---\n');
sla_default_track = squeeze(nanmean(sla_default_f, 2));
sla_calval_track  = squeeze(nanmean(sla_calval_f, 2));
sla_msas_track    = squeeze(nanmean(sla_msas_f, 2));
sla_era5_track    = squeeze(nanmean(sla_era5_f, 2));
sla_florent_track = squeeze(nanmean(sla_florent_f, 2));

lat_slice = squeeze(nanmean(lat, 1))';
common_lat = lat_slice(:);

%% 5. REGULARIZACIÓN TEMPORAL E INTERPOLACIÓN PARA HOVMÖLLER
fprintf('\n--- Gridando matrices temporales para visualización ---\n');
% Definir un vector de tiempo maestro regular basado en la referencia base
valid_idx_master = find(~all(isnan(sla_default_track), 2));
time_subset_master = time_base(valid_idx_master);
regular_time_vec = floor(time_subset_master(1)):1:ceil(time_subset_master(end));

% Configuración de celdas para automatizar las 5 regularizaciones
cell_sla = {sla_default_track, sla_calval_track, sla_msas_track, sla_era5_track, sla_florent_track};
cell_time = {time_base, time_calval, time_msas, time_era5, time_base};
HOV_cells = cell(5,1);

for k = 1:5
    current_sla = cell_sla{k};
    current_time = cell_time{k};
    
    valid_idx = find(~all(isnan(current_sla), 2));
    hov_irreg = current_sla(valid_idx, :);
    time_subset_k = current_time(valid_idx);
    
    [~, time_indices] = ismember(round(time_subset_k), regular_time_vec);
    HOV_disp_k = nan(length(common_lat), length(regular_time_vec));
    
    for ii = 1:length(time_indices)
        if time_indices(ii) > 0
            HOV_disp_k(:, time_indices(ii)) = hov_irreg(ii, :);
        end
    end
    HOV_cells{k} = HOV_disp_k;
end

% Extraer matrices de despliegue finales
HOV_default = HOV_cells{1};
HOV_calval  = HOV_cells{2};
HOV_msas    = HOV_cells{3};
HOV_era5    = HOV_cells{4};
HOV_florent = HOV_cells{5};

%% 6. CONSTRUCCIÓN DEL LIENZO GRÁFICO (MANUAL MODE - OPTIMIZED SCALE)
fprintf('\n=== Generando Gráfica de 5 Paneles ===\n');

scr = get(groot,'ScreenSize');
fig = figure('Visible','off','Color','w','Units','pixels','Position',[1 1 scr(3) scr(4)]);
set(fig, 'PaperPositionMode', 'manual');
set(fig, 'PaperUnits', 'inches');
set(fig, 'PaperPosition', [0 0 15 15]);

color_limits_sla = [-0.3 0.3];  
% Construcción del Colormap personalizado divergente
aux1 = [0 0 139; 0 0 203; 80 80 254; 141 141 254; 223 223 254; 254 254 254; 254 254 24; 254 146 24; 254 75 24; 203 0 0; 139 0 0]/255;
aux2 = linspace(1,100,size(aux1,1)); aux3 = 1:100;
R = interp1(aux2,aux1(:,1),aux3,'v5cubic'); G = interp1(aux2,aux1(:,2),aux3,'v5cubic'); B = interp1(aux2,aux1(:,3),aux3,'v5cubic');
cmap = [R' G' B']; cmap(cmap>1)=1; cmap(cmap<0)=0;
clear aux1 aux2 aux3 R G B;

% Malla general de graficación
[T1, Y1] = meshgrid(regular_time_vec, common_lat);  

% --- DEFINICIÓN MANUAL DE LA GRILLA OPTIMIZADA ---
n_panels   = 5;
left_marg  = 0.12;   
right_marg = 0.15;   
top_marg   = 0.04;   
bot_marg   = 0.08;   
gap        = 0.035;  

panel_w = 1 - left_marg - right_marg;
panel_h = (1 - top_marg - bot_marg - gap*(n_panels-1)) / n_panels;

panel_pos = cell(n_panels,1);
for k = 1:n_panels
    bottom_k = bot_marg + (n_panels - k) * (panel_h + gap);
    panel_pos{k} = [left_marg, bottom_k, panel_w, panel_h];
end

% Datos y metadata de cada panel
HOV_list   = {HOV_default, HOV_calval, HOV_msas, HOV_era5, HOV_florent};
title_list = {'(a) DAC-Trad', '(b) DAC-CalVal', ...
              '(c) DAC-MSAS', '(d) DAC-ERA5', '(e) DAC-SIROCCO'};
ax_list = gobjects(n_panels,1);

for k = 1:n_panels
    ax_list(k) = axes('Position', panel_pos{k}); 
    pcolor(ax_list(k), T1, Y1, HOV_list{k}); shading(ax_list(k),'interp');
    hold(ax_list(k),'on');
    contour(ax_list(k), T1, Y1, HOV_list{k}, [0 0], 'k:', 'LineWidth', 0.8);
    hold(ax_list(k),'off');
    
    title(ax_list(k), title_list{k}, 'FontName','Times New Roman','FontSize',20);
    ylabel(ax_list(k), ['Latitude (' char(176) 'S)'], 'FontName','Times New Roman','FontSize',20);
    xlim(ax_list(k), [regular_time_vec(1) regular_time_vec(end)]);
    ylim(ax_list(k), [-53 -41.15]);
    caxis(ax_list(k), color_limits_sla);
    colormap(ax_list(k), cmap);
    
    hcb = colorbar(ax_list(k));
    set(hcb,'FontName','Times New Roman','FontSize',20);
    ylabel(hcb,'SSHA [m]', 'FontName','Times New Roman','FontSize',20);
    
    % Configurar ticks explícitos en la colorbar incluyendo los límites min/max redondeados
    cbar_ticks = [round(color_limits_sla(1), 2), -0.2, -0.1, 0, 0.1, 0.2, round(color_limits_sla(2), 2)];
    set(hcb, 'Ticks', unique(cbar_ticks));
    
    set_axes_style(ax_list(k));
    % Forzar geometría inmediatamente después de invocar la colorbar
    set(ax_list(k), 'Position', panel_pos{k});
end
drawnow;

% --- GESTIÓN DE EJE COMÚN (FECHAS SÓLO EN EL PANEL DEL FONDO) ---
for k = 1:n_panels
    datetick(ax_list(k), 'x', 'dd/mm', 'keepticks');
    if k < n_panels
        set(ax_list(k), 'XTickLabel', []);
    else
        ax_list(k).XAxis.TickLabelRotation = 45;
    end
end
drawnow;

% Re-forzado final de las posiciones para blindar el diseño contra efectos secundarios de datetick
for k = 1:n_panels
    set(ax_list(k), 'Position', panel_pos{k}); 
end
drawnow;

%% --- GUARDADO EN ALTA DEFINICIÓN ---
if ~exist('figures','dir'), mkdir('figures'); end   % [repo]
fig_filename = fullfile('figures', 'FigureB1.png');   % [repo]
print(fig, '-dpng', fig_filename, '-r600');
fprintf('¡Proceso unificado completado! Figura comparativa de 5 paneles guardada como: %s\n', fig_filename);

% =========================================================================
% FUNCIONES LOCALES (Ubicadas estrictamente al final del archivo script)
% =========================================================================
function filtered_data = apply_filtering_methodology(data, time_vector, cutoff_freq, fs)
    [T, nlon, nlat] = size(data);
    filtered_data = nan(T, nlon, nlat);
    t_days = time_vector - time_vector(1);
    
    for i = 1:nlon
        for j = 1:nlat
            ts = squeeze(data(:, i, j));
            ts = ts(:);
            valid_idx = ~isnan(ts);
            
            if sum(valid_idx) < 20
                continue;
            end
            ts_filtered = ts;
            
            % 1. Tendencia lineal
            if sum(valid_idx) >= 10
                p = polyfit(t_days(valid_idx), ts(valid_idx), 1);
                trend = polyval(p, t_days);
                trend = trend(:);
                ts_filtered = ts - trend;
            end
            
            % 2. Baja frecuencia
            if sum(valid_idx) >= 15
                A = [ones(T, 1)];
                if T >= 30
                    omega_30 = 2*pi/30;
                    A = [A, cos(omega_30 * t_days(:)), sin(omega_30 * t_days(:))];
                end
                if ~isempty(A)
                    A_valid = A(valid_idx, :);
                    ts_valid = ts_filtered(valid_idx);
                    if size(A_valid, 1) > size(A_valid, 2) 
                        coef = A_valid \ ts_valid;
                        seasonal_component = A * coef;
                        seasonal_component = seasonal_component(:);
                        ts_filtered = ts_filtered - seasonal_component;
                    end
                end
            end
            
            % 3. Interanual (media mensual)
            if sum(valid_idx) >= 10
                date_vec = datevec(time_vector);
                months = date_vec(:, 2);
                unique_months = unique(months);
                for m = unique_months'
                    month_idx = (months == m) & valid_idx;
                    if sum(month_idx) >= 3
                        monthly_mean = nanmean(ts_filtered(month_idx));
                        ts_filtered(month_idx) = ts_filtered(month_idx) - monthly_mean;
                    end
                end
            end
            
            % 4. Pasa-alto temporal
            if sum(valid_idx) >= 30
                ts_interp = ts_filtered;
                if any(~valid_idx)
                    ts_interp(~valid_idx) = interp1(t_days(valid_idx), ...
                        ts_filtered(valid_idx), t_days(~valid_idx), 'linear', 'extrap');
                end
                try
                    [b, a] = butter(2, cutoff_freq/(fs/2), 'high');
                    ts_filtered_final = filtfilt(b, a, ts_interp);
                    ts_filtered_final = ts_filtered_final(:);
                    ts_filtered_final(~valid_idx) = NaN;
                    ts_filtered = ts_filtered_final;
                catch
                end
            end
            
            filtered_data(:, i, j) = ts_filtered;
        end
    end
end

function set_axes_style(ax)
    ax.Layer   = 'top';
    ax.TickDir = 'in';
    box(ax, 'on'); 
    ax.FontName = 'Times New Roman';
    ax.FontSize = 20;
    
    % Configuración explícita en orden ascendente (valores negativos por Hemisferio Sur)
    ax.YTick = [-53, -51, -49, -47, -45, -43, -41.15];
    % Mostrar el valor absoluto para quitar el signo menos de la etiqueta
    ax.YTickLabel = abs(ax.YTick);
end