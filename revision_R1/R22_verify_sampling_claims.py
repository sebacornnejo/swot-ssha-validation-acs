# R22_verify_sampling_claims.py -- re-verification (27-nov-2026, night) of every sampling claim used in the
# [Repository copy, R1 revision] Only the path lines marked [repo] were adapted to the repository
# convention: run from the data root (the folder holding the input files); outputs are written to
# ./output under that folder. The computation is unchanged.
# reply and in Text S5, from the data actually used in Fig. 6 (not from the nominal pass list).
#   1) valid passes of the Fig. 6 field (swot007L3_processed_IB_filtered_track_line.mat), intervals and gaps
#   2) spectral window |W(f)|^2 of the VALID pass times (peaks, largest value in 0.05-0.95 cpd)
#   3) phase advance of a 4.56-d wave per interval type
#   4) the 19 crest pairs behind 12.86 +- 3.46 m/s (parsed from gif_hovL3_CTW_SWOTIB_ASO_04.m): duration and
#      whether any pair spans a 2-d or the 4-d gap, or an empty pass
#   5) time base of the continuous in situ series (V1, FES2022b removed): residual M2 amplitude
#      (a clock offset of a few hours would leave a large semidiurnal residual)
import os, re, h5py, numpy as np, scipy.io as sio, datetime as dt
HERE = os.getcwd(); R = os.path.join(HERE, '')   # [repo] data root (run from it); was: script folder / SWOT root
os.makedirs(os.path.join(HERE, 'output'), exist_ok=True)   # [repo] output folder under the data root
out = open(os.path.join(HERE, 'output', 'R22_verify_sampling_claims.txt'), 'w', encoding='utf-8')
def P(*a):
    s = ' '.join(str(v) for v in a); print(s, flush=True); out.write(s + '\n')
def d(x): return (dt.datetime.fromordinal(int(x)) + dt.timedelta(days=x % 1) - dt.timedelta(days=366)).strftime('%Y-%m-%d %H:%M')
# 1) valid passes
with h5py.File(R + 'swot007L3_processed_IB_filtered_track_line.mat', 'r') as f:
    lat = f['swot_filtered/lat'][:].ravel(); t = f['swot_filtered/t'][:].ravel(); Y = f['swot_filtered/sla'][:][:, 0, :].T
sel = np.isfinite(lat) & (lat <= -41.15) & (lat >= -53)
o = np.argsort(t); t = t[o]; fr = np.isfinite(Y[o][:, sel]).mean(axis=1)
tv = t[fr > 0.5]; g = np.diff(tv); rev = np.median(g[g < 1.5])
P('1) Fig. 6 field: nominal passes %d | valid passes (>50%% finite, 41.15-53 S) %d | empty: %s' % (len(t), len(tv), ', '.join(d(x) for x in t[fr <= 0.5])))
P('   intervals between valid passes: %d | one revisit: %d (%.0f%%) | two revisits: %d | four revisits: %d | median revisit %.5f d'
  % (len(g), (g < 1.5).sum(), 100*(g < 1.5).mean(), ((g > 1.5) & (g < 2.5)).sum(), ((g > 3.5) & (g < 4.5)).sum(), rev))
for k in np.where(g >= 1.5)[0]: P('   gap %s -> %s : %.2f d' % (d(tv[k]), d(tv[k+1]), g[k]))
P('   all valid passes on the revisit grid: max |(t - t0)/rev - round| = %.4f' % np.max(abs((tv - tv[0])/rev - np.round((tv - tv[0])/rev))))
# 2) spectral window
f_ = np.linspace(0, 2.2, 22001); W = np.abs(np.exp(-2j*np.pi*np.outer(f_, tv - tv[0])).sum(1)/len(tv))**2
m = (f_ >= 0.05) & (f_ <= 0.95); fs = 1/rev
P('2) spectral window of the %d valid times: |W|^2 at fs=%.4f cpd: %.4f, at 2fs: %.4f | largest in 0.05-0.95 cpd: %.4f at %.3f cpd'
  % (len(tv), fs, W[np.argmin(abs(f_ - fs))], W[np.argmin(abs(f_ - 2*fs))], W[m].max(), f_[m][np.argmax(W[m])]))
# 3) phase advance
for lab, dd in (('one revisit', rev), ('two revisits', 2*rev), ('four revisits', 4*rev)):
    P('3) 4.56-d wave across %s (%.2f d): %.0f deg' % (lab, dd, 360*dd/4.56))
# 4) crest pairs
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figures', 'Fig06.m'), encoding='utf-8', errors='ignore').read()   # [repo] was: R + 'gif_hovL3_CTW_SWOTIB_ASO_04.m'; figures/Fig06.m holds the same 19 crest pairs (x_coords/y_coords)
xs = np.array([float(v) for v in re.findall(r'[\d.]+e\+05', src[src.index('x_coords = ['):src.index('y_coords = [')])])
ys = np.array([float(v) for v in re.findall(r'-?\d+\.\d+', src[src.index('y_coords = ['):src.index('x_pairs')])])
xp = xs.reshape(-1, 2); yp = ys.reshape(-1, 2); dur = xp[:, 1] - xp[:, 0]
v = (yp[:, 1] - yp[:, 0])*np.pi/180*6371000/(dur*86400)
P('4) crest pairs: %d | speed %.2f +- %.2f m/s (reproduces the manuscript) | duration %.2f-%.2f d (median %.2f)' % (len(xp), v.mean(), v.std(ddof=1), dur.min(), dur.max(), np.median(dur)))
gaps = [(tv[k], tv[k+1], g[k]) for k in np.where(g >= 1.5)[0]]
for i, (a, b) in enumerate(xp):
    span = [gg for gg in gaps if a < gg[1] and b > gg[0]]
    note = '; '.join('overlaps %.0f-d gap %s->%s' % (gg[2], d(gg[0]), d(gg[1])) for gg in span) or 'within regular sampling'
    P('   pair %2d: %s -> %s (%.2f d), %+.1f m/s | %s' % (i + 1, d(a), d(b), b - a, v[i], note))
# 5) in situ time base
h = h5py.File(os.path.join(HERE, 'output', 'Spectra_series_and_PSD.mat'), 'r')   # [repo] was: ../../Major/05_Poli2025_Positioning/FrequencySpectra_InSitu_SWOT/output/
V = h['SER/V1_TidesOnly']
for k in range(V['tc'].shape[0]):
    name = ''.join(chr(c) for c in np.array(h[V['name'][k, 0]]).ravel())
    tc = np.array(h[V['tc'][k, 0]], float).ravel(); xc = np.array(h[V['xc'][k, 0]], float).ravel()
    ok = np.isfinite(tc) & np.isfinite(xc); tc, xc = tc[ok], xc[ok]
    class _S: pass
    s = _S(); s.name = name
    amp = {}
    for nm, per_h in (('M2', 12.4206012), ('S2', 12.0), ('K1', 23.9344697), ('O1', 25.8193417)):
        w = 2*np.pi*24/per_h; A = np.c_[np.cos(w*tc), np.sin(w*tc), np.ones(tc.size), tc - tc.mean()]
        c = np.linalg.lstsq(A, xc, rcond=None)[0]; amp[nm] = np.hypot(c[0], c[1])
    P('5) %-13s residual tidal amplitude after FES2022b (m): M2 %.3f, S2 %.3f, K1 %.3f, O1 %.3f | std of series %.3f'
      % (s.name, amp['M2'], amp['S2'], amp['K1'], amp['O1'], np.std(xc)))
out.close()
