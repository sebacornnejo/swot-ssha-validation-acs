# R22_pass_timing.py -- pass times of SWOT track 007 (CalVal phase) and sweep time of one pass.
# [Repository copy, R1 revision] Only the path lines marked [repo] were adapted to the repository
# convention: run from the data root (the folder holding the input files); outputs are written to
# ./output under that folder. The computation is unchanged.
# 1) Writes output/swot_pass_times.csv (98 MATLAB datenums) from the field of Fig. 6
#    (swot007L3_processed_IB_filtered_track_line.mat, swot_filtered/t). Other R22 scripts read this file.
# 2) Prints the intervals between passes (one revisit vs gaps).
# 3) Prints the time a pass needs to sweep 41.15-53 S (swotL2_pata007.mat, centre line).
import os, h5py, numpy as np, scipy.io as sio
HERE = os.getcwd()   # [repo] data root (run from it); was: os.path.dirname(os.path.abspath(__file__))
R = HERE             # [repo] was: HERE.split(os.sep + 'Paper_2026a')[0]  (SWOT/)
os.makedirs(os.path.join(HERE, 'output'), exist_ok=True)   # [repo] output folder under the data root
with h5py.File(os.path.join(R, 'swot007L3_processed_IB_filtered_track_line.mat'), 'r') as f:
    pt = np.sort(f['swot_filtered/t'][:].ravel())
np.savetxt(os.path.join(HERE, 'output', 'swot_pass_times.csv'), pt, fmt='%.8f')
dt = np.diff(pt)
print('passes', len(pt), 'intervals', len(dt), 'one revisit (<1.5 d):', (dt < 1.5).sum(),
      'median revisit %.5f d' % np.median(dt[dt < 1.5]), 'gaps (d):', np.round(dt[dt >= 1.5], 2))
sw = sio.loadmat(os.path.join(R, 'swotL2_pata007.mat'), squeeze_me=True, struct_as_record=False)['swot']
dur = []
for s in sw:
    la = s.lat[14, :]; t = np.atleast_1d(s.t)
    k = (la <= -41.15) & (la >= -53) & np.isfinite(t)
    if k.sum() > 10 and len(t) == la.size: dur.append((np.nanmax(t[k]) - np.nanmin(t[k]))*24*60)
dur = np.array(dur); print('time to sweep 41.15-53S (min): median %.1f, max %.1f, n=%d' % (np.median(dur), dur.max(), len(dur)))
