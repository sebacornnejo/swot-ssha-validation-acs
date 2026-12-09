# C1_DACtrad_motor.py -- input of Figure C1 (geostrophic velocities vs Aquadopp, SWOT SSHA corrected
# with tides and the operational DAC, DAC-Trad = native L3 DAC channel u/v_geo_na).
# Same engine as the DAC comparison of Appendix C: Aquadopp de-tided with pyFES, Ekman layer from ERA5
# winds, barotropic reference layer fixed at 71%, Gaussian temporal filter 2-20 d, along-track cutoffs
# 30-150 km, nearest pixel (near) and nine-pixel average (n9).
# Path lines marked [repo] assume the script is run from the data root; outputs are written to ./output.
import os
CONV_LOG = []
import warnings
import numpy as np
import pandas as pd
import matplotlib.dates as mdates
from scipy import signal
from scipy.interpolate import interp1d
from scipy.io import savemat
try:
    from tqdm import tqdm
except ImportError:
    def tqdm(iterable, **kwargs):
        return iterable
try:
    import pyfes
except ImportError as e:
    raise ImportError("pyfes es obligatorio para remover la marea del ADCP.") from e
warnings.filterwarnings('ignore')

print("=== MOTOR UNIFICADO DAC (raiz): NEAR + N9 | ESPACIAL x TEMPORAL x S1 ===")

# --- Estacion / fisica ---
LAT_STATION = -52.14
LON_STATION = -66.67
DEPTHS_TO_DISCARD = [5.0, 9.0]

# --- Outliers ADCP (percentil, por nivel/componente) ---
P_LOW  = 2.5
P_HIGH = 97.5

# --- Rangos de barrido ---
TEMPORAL_RANGE = np.arange(2, 21, 1)
PCT_RANGE = np.array([0.71])   # fixed barotropic layer (71%)
SPATIAL_LIST_KM = [30, 60, 90, 120, 150]   # <-- 0 km removido del analisis

# --- Archivos (DAC / raiz) ---
ADCP_FILE  = './ADCP/SWOT02.csv'
WIND_FILES = ['./DATA/WINDs/uv_wind_Y2023.nc', './DATA/WINDs/uv_wind_Y2024.nc']
BASE_DIR   = './outputs_IB/'   # [repo] along-track velocity series (native L3 channel = DAC-Trad)
OUTPUT_MAT = os.path.join('output', 'C1_DACtrad_motor.mat')   # [repo]
OUTPUT_CSV = os.path.join('output', 'C1_DACtrad_motor.csv')   # [repo]
os.makedirs('output', exist_ok=True)   # [repo]
MIN_POINTS = 15
TO_CMS = 100.0

def resolve_swot_file(mode, km):
    if mode == 'near':
        if km == 0:
            return 'series_sla_velgeo_lander_original.csv'
        return f'series_sla_velgeo_lander_filtrado_{km}km.csv'
    elif mode == 'n9':
        if km == 0:
            return 'series_sla_velgeo_lander_filtrado_0km_n09_v3.csv'
        return f'series_sla_velgeo_lander_filtrado_{km}km_n09_v3.csv'
    raise ValueError(mode)

# ==============================================================================
# 1. FILTRADO
# ==============================================================================
def remove_outliers_percentile(data, p_low=P_LOW, p_high=P_HIGH):
    if np.all(np.isnan(data)):
        return data
    low, high = np.nanpercentile(data, [p_low, p_high])
    clean = data.copy()
    clean[(data < low) | (data > high)] = np.nan
    return clean

def apply_butterworth_filter(data, cutoff_days, dt_sec, order=2):
    fs = 1.0 / dt_sec
    nyquist = 0.5 * fs
    cutoff_freq = 1.0 / (cutoff_days * 86400.0)
    if cutoff_freq / nyquist >= 0.99:
        return data
    b, a = signal.butter(order, cutoff_freq / nyquist, btype='low')
    series = pd.Series(data)
    if series.isna().any():
        series = series.interpolate(limit_direction='both').fillna(method='bfill').fillna(method='ffill')
    try:
        return signal.filtfilt(b, a, series.values)
    except Exception:
        return data

def apply_gaussian_filter(data, window_days, dt_sec):
    window_points = int(window_days * 86400 / dt_sec)
    if window_points < 3:
        return np.asarray(data, dtype=float)
    std_points = window_points / 6.0
    series = pd.Series(np.asarray(data, dtype=float))
    if series.isna().any():
        series = series.interpolate(limit_direction='both').fillna(method='bfill').fillna(method='ffill')
    return series.rolling(window=window_points, win_type='gaussian',
                          center=True).mean(std=std_points).values

# ==============================================================================
# 2. AUXILIARES (ADCP / MAREA / EKMAN / S1)  [SIN CAMBIOS]
# ==============================================================================
def tidal_analysis_removal(dates, u, v):
    """Remueve marea con pyfes >= 2026.x (API nueva DARWIN, sin leap seconds)."""
    u_int = np.asarray(pd.Series(u).interpolate(limit=5).bfill().ffill().values, dtype='float64')
    v_int = np.asarray(pd.Series(v).interpolate(limit=5).bfill().ffill().values, dtype='float64')
    timestamps = dates.values.astype('datetime64[us]')
    constituents = ['Mm', 'Mf', 'Mtm', 'Msqm', '2Q1', 'Sigma1', 'Q1', 'Rho1', 'O1', 'MP1',
        'M11', 'M12', 'M13', 'Chi1', 'Pi1', 'P1', 'S1', 'K1', 'Psi1', 'Phi1',
        'Theta1', 'J1', 'OO1', 'MNS2', 'Eps2', '2N2', 'Mu2', '2MS2', 'N2', 'Nu2',
        'M2', 'MKS2', 'Lambda2', 'L2', '2MN2', 'T2', 'S2', 'R2', 'K2', 'MSN2',
        'Eta2', '2SM2', 'MO3', '2MK3', 'M3', 'MK3', 'N4', 'MN4', 'M4', 'SN4',
        'MS4', 'MK4', 'S4', 'SK4', 'R4', '2MN6', 'M6', 'MSN6', '2MS6', '2MK6',
        '2SM6', 'MSK6', 'S6', 'M8', 'MSf', 'Ssa', 'Sa']
    wt = pyfes.wave_table_factory(pyfes.DARWIN, constituents)
    f_nodal, vu_nodal = wt.compute_nodal_modulations(timestamps)
    w_u = wt.harmonic_analysis(u_int, f_nodal, vu_nodal)
    w_v = wt.harmonic_analysis(v_int, f_nodal, vu_nodal)
    u_tide = wt.tide_from_tide_series(timestamps, w_u)
    v_tide = wt.tide_from_tide_series(timestamps, w_v)
    return u - u_tide, v - v_tide

def calculate_ekman_depth_series(dates, lat, wind_files):
    try:
        import xarray as xr
        ds = xr.open_mfdataset(wind_files, combine='by_coords')
        w_point = ds.sel(longitude=LON_STATION, latitude=LAT_STATION, method='nearest')
        t_wind = pd.to_datetime(w_point['valid_time'].values)
        u10, v10 = w_point['u10'].values, w_point['v10'].values
        dt_wind = (t_wind[1] - t_wind[0]).total_seconds()
        u10_filt = apply_butterworth_filter(u10, 2, dt_wind)
        v10_filt = apply_butterworth_filter(v10, 2, dt_wind)
        w_speed = np.sqrt(u10_filt ** 2 + v10_filt ** 2)
        t_adcp_nums = mdates.date2num(dates)
        t_wind_nums = mdates.date2num(t_wind)
        w_speed_on_adcp = interp1d(t_wind_nums, w_speed, bounds_error=False,
                                   fill_value="extrapolate")(t_adcp_nums)
        lat_rad = np.abs(np.deg2rad(lat))
        ekman_depth = (7.6 * w_speed_on_adcp) / np.sqrt(np.sin(lat_rad))
        return np.clip(ekman_depth, 10, 150)
    except Exception as e:
        print(f"  Aviso: fallo Ekman ({e}). Uso 35 m constante.")
        return np.full(len(dates), 35.0)

def compute_reference_velocity(u_res_dict, v_res_dict, ekman_series, params, avail_depths):
    """Esquema S1 barotropico: promedia capas con profundidad > Ekman(t) y <= max_depth*pct."""
    n_times = len(ekman_series)
    max_depth = max(avail_depths)
    sorted_depths = sorted(avail_depths)
    u_ref = np.full(n_times, np.nan)
    v_ref = np.full(n_times, np.nan)
    limit = max_depth * params['pct']
    for i in range(n_times):
        d_ek = ekman_series[i]
        v_bins = [d for d in sorted_depths if d > d_ek and d <= limit]
        if v_bins:
            u_vals = [u_res_dict[d][i] for d in v_bins]
            v_vals = [v_res_dict[d][i] for d in v_bins]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                u_ref[i] = np.nanmean(u_vals)
                v_ref[i] = np.nanmean(v_vals)
    return u_ref, v_ref

def to_matlab_datenum(t_seconds, base_time):
    t_dt = base_time + pd.to_timedelta(np.asarray(t_seconds, dtype=float), unit='s')
    days = (t_dt - pd.Timestamp('1970-01-01')) / pd.Timedelta(days=1)
    return 719529.0 + np.asarray(days, dtype=float)

# ==============================================================================
# 3. CARGA Y PROCESAMIENTO ADCP  [SIN CAMBIOS salvo outliers 2.5/97.5]
# ==============================================================================
print("\n--- 1. CARGA ADCP ---")
if not os.path.exists(ADCP_FILE):
    raise FileNotFoundError(f"Falta {ADCP_FILE}")
df = pd.read_csv(ADCP_FILE, delimiter=';')
df.columns = df.columns.str.strip()
df['DateTime'] = pd.to_datetime(df['DateTime'], format='%d-%m-%Y %H:%M:%S', errors='coerce')
df.dropna(subset=['DateTime'], inplace=True)
df = df.iloc[24:-1080].reset_index(drop=True)
print(f"Filas tras limpiar: {len(df)}")
speed_cols = [c for c in df.columns if c.startswith('Speed#')]
print(f"Columnas 'Speed#': {len(speed_cols)}")
if len(speed_cols) == 0:
    raise RuntimeError("No hay columnas 'Speed#'. Revisa el delimitador del ADCP.")

u_res_dict, v_res_dict, valid_depths_list = {}, {}, []
n_fail = 0
for col in speed_cols:
    try:
        d = float(col.split('(')[1].split('m')[0])
    except Exception:
        continue
    if d < 3.0:
        continue
    if any(np.isclose(d, disc, atol=0.1) for disc in DEPTHS_TO_DISCARD):
        continue
    dir_col = col.replace('Speed', 'Dir')
    if dir_col not in df.columns:
        continue
    try:
        s = df[col].values
        rad = np.deg2rad(df[dir_col].values)
        u_raw, v_raw = s * np.sin(rad), s * np.cos(rad)
        u_cl = remove_outliers_percentile(u_raw)   # 2.5 / 97.5
        v_cl = remove_outliers_percentile(v_raw)
        u_r, v_r = tidal_analysis_removal(df['DateTime'], u_cl, v_cl)
        u_res_dict[d], v_res_dict[d] = u_r, v_r
        valid_depths_list.append(d)
    except Exception as e:
        n_fail += 1
        print(f"  [FALLO] {d} m: {type(e).__name__}: {e}")
valid_depths_list.sort()
print(f"Profundidades validas ({len(valid_depths_list)}): {valid_depths_list} | fallos: {n_fail}")
print(f"Outliers ADCP: percentil {P_LOW} / {P_HIGH}")
if not valid_depths_list:
    raise RuntimeError("valid_depths_list vacia.")

ekman_series = calculate_ekman_depth_series(df['DateTime'], LAT_STATION, WIND_FILES)
dt_adcp   = (df['DateTime'].iloc[1] - df['DateTime'].iloc[0]).total_seconds()
base_time = df['DateTime'].min()
t_adcp_sec = (df['DateTime'] - base_time).dt.total_seconds().values

# ==============================================================================
# 4. CACHE S1 + ADCP FILTRADO  [SIN CAMBIOS]
# ==============================================================================
print("\n--- 2. S1 por pct ---")
s1_raw_store = {}
for pct in tqdm(PCT_RANGE, desc="S1 cache"):
    u_r, v_r = compute_reference_velocity(u_res_dict, v_res_dict, ekman_series,
                                          {'pct': pct}, valid_depths_list)
    s1_raw_store[round(float(pct), 4)] = (u_r, v_r)

print("--- 3. ADCP filtrado por (pct, dias) ---")
adcp_filt_cache = {}
for pct in tqdm(PCT_RANGE, desc="ADCP filt"):
    key_pct = round(float(pct), 4)
    u_r, v_r = s1_raw_store[key_pct]
    for days in TEMPORAL_RANGE:
        u_f = apply_gaussian_filter(u_r, days, dt_adcp)
        v_f = apply_gaussian_filter(v_r, days, dt_adcp)
        adcp_filt_cache[(key_pct, int(days))] = (u_f, v_f)

# ==============================================================================
# 5. BARRIDO POR MODO (NEAR / N9)
# ==============================================================================
def process_mode(mode):
    print(f"\n=== MODO: {mode.upper()} ===")
    num_days = len(TEMPORAL_RANGE)
    num_spat = len(SPATIAL_LIST_KM)
    sens_matrix = np.full((num_days, num_spat), np.nan)
    best = {'score': -np.inf}
    summary_rows = []
    for s_idx, km in enumerate(SPATIAL_LIST_KM):
        fname = resolve_swot_file(mode, km)
        fpath = os.path.join(BASE_DIR, fname)
        if not os.path.exists(fpath):
            print(f"  [{km} km] NO encontrado: {fname}")
            continue
        print(f"  [{km} km] {fname}")
        df_swot = pd.read_csv(fpath)
        t_swot = pd.to_datetime(df_swot['time_datenum'] - 719529, unit='D', origin='unix')
        t_swot_sec = (t_swot - base_time).dt.total_seconds().values
        dt_fine = 6 * 3600
        t_fine = np.arange((t_swot.min() - base_time).total_seconds(),
                           (t_swot.max() - base_time).total_seconds(), dt_fine)
        # *** canal DAC (re) ***
        u_geo_fine = interp1d(t_swot_sec, df_swot['u_geo_na'],
                              bounds_error=False, fill_value=np.nan)(t_fine)
        v_geo_fine = interp1d(t_swot_sec, df_swot['v_geo_na'],
                              bounds_error=False, fill_value=np.nan)(t_fine)

        for d_idx, days in enumerate(TEMPORAL_RANGE):
            days = int(days)
            u_swot_f = apply_gaussian_filter(u_geo_fine, days, dt_fine)
            v_swot_f = apply_gaussian_filter(v_geo_fine, days, dt_fine)
            best_pct_score = -np.inf
            for pct in PCT_RANGE:
                key_pct = round(float(pct), 4)
                u_a_nat, v_a_nat = adcp_filt_cache[(key_pct, days)]
                u_a = interp1d(t_adcp_sec, u_a_nat, bounds_error=False)(t_fine)
                v_a = interp1d(t_adcp_sec, v_a_nat, bounds_error=False)(t_fine)
                mask = (~np.isnan(u_a) & ~np.isnan(u_swot_f) &
                        ~np.isnan(v_a) & ~np.isnan(v_swot_f))
                if np.sum(mask) < MIN_POINTS:
                    continue
                ua = u_a[mask] - np.mean(u_a[mask])
                us = u_swot_f[mask] - np.mean(u_swot_f[mask])
                va = v_a[mask] - np.mean(v_a[mask])
                vs = v_swot_f[mask] - np.mean(v_swot_f[mask])
                if (np.std(ua) == 0 or np.std(us) == 0 or
                        np.std(va) == 0 or np.std(vs) == 0):
                    continue
                r_u = np.corrcoef(ua, us)[0, 1]
                r_v = np.corrcoef(va, vs)[0, 1]
                score = (r_u + r_v) / 2.0
                # registro con N_eff (Bretherton et al., 1999)
                def _neff(a, b):
                    a = (a - a.mean()) / a.std(); b = (b - b.mean()) / b.std(); n_ = len(a)
                    ra = np.correlate(a, a, 'full')[n_ - 1:] / n_; rb = np.correlate(b, b, 'full')[n_ - 1:] / n_
                    k0 = n_ // 2
                    for k in range(1, n_ // 2):
                        if ra[k] <= 0 or rb[k] <= 0: k0 = k; break
                    return n_ / max(1.0 + 2.0 * np.sum(ra[1:k0] * rb[1:k0]), 1.0)
                CONV_LOG.append((mode, km, days, float(pct), float(r_u), float(r_v), int(np.sum(mask)), _neff(ua, us), _neff(va, vs)))
                if score > best_pct_score:
                    best_pct_score = score
                if score > best['score']:
                    rmse_u = np.sqrt(np.mean((ua - us) ** 2)) * TO_CMS
                    rmse_v = np.sqrt(np.mean((va - vs) ** 2)) * TO_CMS
                    u_adcp_full = np.full_like(u_a, np.nan)
                    u_swot_full = np.full_like(u_a, np.nan)
                    v_adcp_full = np.full_like(u_a, np.nan)
                    v_swot_full = np.full_like(u_a, np.nan)
                    u_adcp_full[mask] = ua * TO_CMS
                    u_swot_full[mask] = us * TO_CMS
                    v_adcp_full[mask] = va * TO_CMS
                    v_swot_full[mask] = vs * TO_CMS
                    t_dn = to_matlab_datenum(t_fine, base_time)
                    valid_dn = t_dn[mask]
                    best = {
                        'score': score,
                        't': t_dn.reshape(-1, 1),
                        'u_adcp': u_adcp_full.reshape(-1, 1),
                        'u_swot': u_swot_full.reshape(-1, 1),
                        'v_adcp': v_adcp_full.reshape(-1, 1),
                        'v_swot': v_swot_full.reshape(-1, 1),
                        'r_u': float(r_u), 'r_v': float(r_v),
                        'rmse_u': float(rmse_u), 'rmse_v': float(rmse_v),
                        'km': float(km), 'days': float(days), 'pct': float(pct),
                        'xlim_min': float(valid_dn.min()),
                        'xlim_max': float(valid_dn.max()),
                    }
            sens_matrix[d_idx, s_idx] = best_pct_score if best_pct_score > -np.inf else np.nan
        col = sens_matrix[:, s_idx]
        if np.any(np.isfinite(col)):
            d_best = int(TEMPORAL_RANGE[np.nanargmax(col)])
            summary_rows.append({'Modo': mode, 'km': km,
                                 'Mejor_dia': d_best, 'Mejor_score': np.nanmax(col)})
    if best['score'] == -np.inf:
        raise RuntimeError(f"Sin resultados para '{mode}'. Revisa {BASE_DIR}.")
    print(f"  -> OPTIMO {mode}: {best['km']:.0f} km | {best['days']:.0f} d | "
          f"{best['pct']*100:.0f}% Baro | score={best['score']:.3f} "
          f"(r_u={best['r_u']:.3f}, r_v={best['r_v']:.3f})")
    best.pop('score', None)
    return {'sens_matrix': sens_matrix, 'best': best}, summary_rows

results = {}
all_summary = []
for mode in ['near', 'n9']:
    results[mode], rows = process_mode(mode)
    all_summary.extend(rows)

# ==============================================================================
# 6. EXPORTACION
# ==============================================================================
mat_dict = {
    'spatial_list': np.asarray(SPATIAL_LIST_KM, dtype=float).reshape(-1, 1),
    'temporal_range': np.asarray(TEMPORAL_RANGE, dtype=float).reshape(-1, 1),
    'near': results['near'],
    'n9': results['n9'],
}
savemat(OUTPUT_MAT, mat_dict, long_field_names=True)
print(f"\nGuardado: {OUTPUT_MAT}")
pd.DataFrame(all_summary).to_csv(OUTPUT_CSV, index=False)
print(f"Guardado: {OUTPUT_CSV}")
print("\nListo. Corre ahora el figure builder MATLAB (version DAC raiz).")
pd.DataFrame(CONV_LOG, columns=['mode','km','days','pct','r_u','r_v','n','neff_u','neff_v']).to_csv(os.path.join('output', 'C1_DACtrad_grid.csv'), index=False)
