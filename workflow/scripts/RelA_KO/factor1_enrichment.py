import numpy as np
import pandas as pd
import decoupler as dc

# Use snakemake inputs when available, otherwise fall back to repo defaults
if 'snakemake' in locals():
    tmm_path = snakemake.input['tmm']
    loadings_path = snakemake.input['loadings']
    out_path = snakemake.output['factor1_enrichment']
else:
    tmm_path = 'data/RelA_KO/post_TMM.txt'
    loadings_path = 'results/MCFA/loadings~hvg~5.csv'
    out_path = 'results/RelA_KO/factor1_enrichment.csv'

# Read TMM
tmm = pd.read_csv(tmm_path, sep='\t', index_col=0)

# EC_AA (non-targeting) and EC_AB (RelA KO) replicates
tmm = tmm[['EC_AA_REP1', 'EC_AA_REP2', 'EC_AA_REP3', 'EC_AB_REP1', 'EC_AB_REP2', 'EC_AB_REP3']]

# Drop rows where all values are zero
tmm = tmm[(tmm != 0).any(axis=1)]
# %% Log-transform the TMM values and centre each gene across samples without
# scaling to unit variance, as MOFA does for the MCFA input
lognorm = np.log1p(tmm)
centred = lognorm.subtract(lognorm.mean(axis=1), axis=0)
# %% Load factor PT loadings
loadings = pd.read_csv(loadings_path, index_col=0)
# %%
factor_view_loadings = loadings[(loadings['Factor'] == 'Factor1') & (loadings['view'] == 'PT')]
# %%
net = factor_view_loadings.rename(columns={'Loading':'weight', 'Factor': 'source', 'variable': 'target'})
mat = centred.T
tf_acts, tf_padj = dc.mt.ulm(data=mat, net=net, tmin=5)
df = pd.concat(
    [tf_padj.rename(columns={'Factor1': 'padj'}),
    tf_acts.rename(columns={'Factor1': 'act'})],
    axis=1)
df = df.rename_axis('sample').reset_index()
df.to_csv(out_path, index=False)
