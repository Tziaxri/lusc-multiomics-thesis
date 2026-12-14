"""Robustness (code v7): fit one MOFA model with mofapy2 0.7.5 on the views written by prep_mofa.py.

Settings of the 11 Dec 2026 reconstruction (5 seeds): K=15, spike-and-slab + ARD weights, dropR2=0.01, convergence
'medium', freqELBO=5. (The thesis fit used convergence 'slow', freqELBO=1, scale_views=True; see node03a.)
Usage: python fit_mofa.py <views_npz> <K> <seed> <dropR2> <out_prefix> [spikeslab=1] [convergence=fast] [freqELBO=5]
"""
import sys, os, json, time, numpy as np, h5py
npz, K, seed, drop, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
ss = (sys.argv[6] != '0') if len(sys.argv) > 6 else True
conv = sys.argv[7] if len(sys.argv) > 7 else 'fast'
freq = int(sys.argv[8]) if len(sys.argv) > 8 else 5
from mofapy2.run.entry_point import entry_point
D = np.load(npz, allow_pickle=True)
views = list(D['views']); samples = list(D['samples'])
data = [[D[f'X_{v}']] for v in views]
feats = [list(D[f'F_{v}']) for v in views]
ent = entry_point()
ent.set_data_options(scale_views=False, scale_groups=False, center_groups=True)
ent.set_data_matrix(data, likelihoods=['gaussian'] * len(views), views_names=views, groups_names=['tumours'],
                    samples_names=[samples], features_names=feats)
ent.set_model_options(factors=K, spikeslab_weights=ss, ard_weights=True, ard_factors=False)
ent.set_train_options(iter=5000, convergence_mode=conv, dropR2=(drop if drop > 0 else None), seed=seed,
                      verbose=False, startELBO=1, freqELBO=freq, gpu_mode=False)
t = time.time()
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    ent.build(); ent.run()
    ent.save(out + '.hdf5', save_data=False, expectations=['Z', 'W'])
with h5py.File(out + '.hdf5', 'r') as f:
    Z = f['expectations/Z/tumours'][()].T
    r2 = {v: f[f'variance_explained/r2_per_factor/tumours'][()][i].tolist() for i, v in enumerate(views)} if 'variance_explained' in f else {}
    elbo = f['training_stats/elbo'][()] if 'training_stats/elbo' in f else None
    W = {v: f[f'expectations/W/{v}'][()].T for v in views}
np.savez_compressed(out + '_fit.npz', Z=Z, samples=np.array(samples), **{f'W_{v}': W[v] for v in views},
                    **{f'F_{v}': np.array(feats[i]) for i, v in enumerate(views)})
iters = int(np.max(np.where(np.isfinite(elbo) & (elbo != 0))[0]) + 1) if elbo is not None else -1
fin = float(elbo[np.isfinite(elbo)][-1]) if elbo is not None else float('nan')
json.dump({'K_init': K, 'conv': conv, 'freqELBO': freq, 'seed': seed, 'drop': drop, 'spikeslab': ss, 'K_active': int(Z.shape[1]), 'iters': iters, 'elbo': fin,
           'r2': r2, 'secs': round(time.time() - t, 1)}, open(out + '_meta.json', 'w'))
os.remove(out + '.hdf5')
print(out, Z.shape, iters, round(time.time() - t, 1))
