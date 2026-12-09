"""MARK Exp1 - shared definitions: subtype annotation, marker panels, the
super-clone definition, the post-hoc re-expressed/CagA clone table and the
pre-specified gene modules.

Imported once at the top of the analysis notebook:   import figdefs as fd
"""
import pandas as pd

# ------------------------------------------------------------ subtype naming
SUBTYPE_ORDER = ['Gastric CD8 TRM','Gastric CD4 Th17','SI CD8 IEL','SI CD4 Th17',
                 'Colonic CD8 IEL','Colonic CD4 Tmem','Gut CD8 Gzmk+','Gut Treg',
                 'Gut Naive/Tcm','SLO Tcm/Tfh','PP CD8 IEL','Proliferating']
SUBTYPE_SHORT = {                      # compact labels for crowded legends
    'Gastric CD8 TRM':'gCD8 TRM',  'Gastric CD4 Th17':'gCD4 Th17',
    'SI CD8 IEL':'siCD8 IEL',      'SI CD4 Th17':'siCD4 Th17',
    'Colonic CD8 IEL':'cCD8 IEL',  'Colonic CD4 Tmem':'cCD4 Tmem',
    'Gut CD8 Gzmk+':'CD8 Gzmk+',   'Gut Treg':'Treg',
    'Gut Naive/Tcm':'Naive/Tcm',   'SLO Tcm/Tfh':'SLO Tcm/Tfh',
    'PP CD8 IEL':'PP CD8 IEL',     'Proliferating':'Prolif.',
}

ORGAN_ORDER = ['STO','INT','COL','PP','MLN']
MICE        = ['mouse_1','mouse_2','mouse_3','mouse_4']

# =====================================================================
#  2.  ANNOTATION
# =====================================================================
# Top-level Leiden (res 0.4) -> subtype.  Leiden 1 is NOT a single population:
# a within-cluster Leiden (res 0.3) + Wilcoxon DGE splits it into three, so it
# is resolved by `subcluster_leiden1()` below and mapped via LEIDEN1_SUB.
LEIDEN_TO_SUBTYPE = {
    '0':'Gastric CD8 TRM',   # 99% STO, 92% CD8; Zfp683/Klrc1/Cd101/Itgae/Pdcd1
    '4':'Gastric CD4 Th17',  # 98% STO, 90% CD4; Rorc/Il17a/Ctla4/Cxcr6/Cd69
    '2':'SI CD8 IEL',        # 96% INT, 65% CD8 + 22% DPT, 46% IEL; Itgae/Itga1/Gzma/Cd160
    '7':'SI CD4 Th17',       # 95% INT, 93% CD4; Ccr6/Rorc/Cd40lg/Il7r
    '5':'Gut Treg',          # 67% COL, 95% CD4; Foxp3/Il2ra/Ikzf2/Tigit/Il10
    '6':'Gut Naive/Tcm',     # 57% COL + 36% INT; Lef1/Ccr7/Sell/S1pr1; median clone = 1
    '3':'SLO Tcm/Tfh',       # 53% MLN + 43% PP; see SUBCLUSTER_NOTES
    '9':'PP CD8 IEL',        # 97% PP, 76% CD8, 100% IEL; Gzma/Gzmb/Prf1/Itgae
    '8':'Proliferating',     # 63% STO, mixed; Mki67/Top2a/Stmn1
}
LEIDEN1_SUB = {  # within-cluster Leiden of parent cluster 1 (res 0.3, seed 0)
    '0':'Colonic CD4 Tmem',  # 95% CD4, 96% COL, 92% LPL; Cd40lg/Cd4/Cd5/Cd28/Il7r
    '1':'Colonic CD8 IEL',   # 95% CD8, 98% COL, 39% IEL; Itgae/Cd160/Itga1/Xcl1/Trgv2
    '2':'Gut CD8 Gzmk+',     # 82% CD8, 45% COL + 44% INT, 83% LPL; Gzmk/Nkg7/Ccl5
}
SUBCLUSTER_NOTES = {
 '1': ("Leiden 1 is not one population. Within-cluster Leiden (res 0.3) splits it "
       "into a CD4 lamina-propria memory population (Cd40lg/Cd5/Cd28/Il7r -- NOTE: "
       "no Th17 program, no Rorc/Ccr6/Il17a), a colonic CD8 IEL population "
       "(Itgae/Cd160/Itga1/Xcl1/Trgv2) and a Gzmk+ CD8 effector-memory population "
       "spread over colon and small intestine. Split accordingly."),
 '3': ("Leiden 3 (SLO) splits into 5: CD8 Tcm (n=879, Sell/Klf2/Lef1), CD4 Tfh "
       "(n=768, 62% PP, Izumo1r/Maf/Ctla4), CD4 Tcm (n=519, 75% MLN, Ccr7/Klf2/"
       "S1pr1), a PP CD8 IEL-like group (n=249, 80% IEL, Cd160/Itgae) and a small "
       "blasting group (n=172, Ptma/Ran/Mif). Kept as one label because every part "
       "is a resting/central-memory SLO population; 'SLO Tcm/Tfh' covers it."),
 '6': ("Leiden 6 splits only by organ (94% COL vs 83% INT) with no phenotypic "
       "difference -- both are ribosomal-high, immediate-early-high, median clone "
       "size 1. Confirms a single naive/central-memory population: 'Gut Naive/Tcm'."),
}

MARKERS = {
    'lineage'   : ['Cd4','Cd8a','Cd8b1'],
    'naive/Tcm' : ['Sell','Ccr7','Lef1','S1pr1','Klf2'],
    'Tfh'       : ['Cxcr5','Tcf7','Bcl6'],
    'Treg'      : ['Foxp3','Il2ra','Ikzf2','Ctla4'],
    'Th17'      : ['Rorc','Ccr6','Il17a','Il7r'],
    'cytotox.'  : ['Gzma','Gzmb','Gzmk','Prf1','Nkg7','Ccl5','Ifng'],
    'residency' : ['Cd69','Itgae','Itga1','Zfp683','Cxcr6','Prdm1','Cd160'],
    'NK-like'   : ['Klrc1','Klrc2','Klrb1'],
    'exhaust.'  : ['Pdcd1','Lag3','Tox','Havcr2'],
    'cycling'   : ['Mki67','Top2a','Stmn1'],
}

def subcluster_leiden1(adata, parent='1', resolution=0.30, seed=0, key='leiden'):
    """Within-cluster Leiden of the colonic cluster; returns a cell->label Series."""
    import scanpy as sc
    s = adata[adata.obs[key] == parent].copy()
    sc.pp.neighbors(s, n_neighbors=15, random_state=seed)
    sc.tl.leiden(s, resolution=resolution, key_added='sub', random_state=seed)
    return s.obs['sub'].astype(str).map(LEIDEN1_SUB)

def annotate(adata, key='leiden'):
    """Write `subtype` (ordered categorical) into adata.obs."""
    lab = adata.obs[key].astype(str).map(LEIDEN_TO_SUBTYPE)
    lab.update(subcluster_leiden1(adata, key=key))
    adata.obs['subtype'] = pd.Categorical(lab, categories=SUBTYPE_ORDER, ordered=True)
    adata.obs['subtype_short'] = pd.Categorical(
        lab.map(SUBTYPE_SHORT), categories=[SUBTYPE_SHORT[s] for s in SUBTYPE_ORDER],
        ordered=True)
    return adata

# =====================================================================
#  3.  SUPER-CLONES
# =====================================================================
SUPER_MIN_PCT_STO, SUPER_LINEAGE = 5.0, 'CD8'

def define_superclones(freq, clones, min_pct=SUPER_MIN_PCT_STO, lineage=SUPER_LINEAGE):
    """CD8 clones occupying >= `min_pct` of their own mouse's stomach.

    Preferred over a fixed top-N because the number of dominant clones really
    does differ between mice (1, 2, 2, 1): a fixed top-3 would pad mouse_1 and
    mouse_4 with 3-cell clones, a fixed top-1 would drop the genuine second
    clone of mouse_2 and mouse_3.
    """
    sto = freq[freq.organ == 'STO'].copy()
    sto['lineage'] = sto.clone_id.map(clones['lineage'])
    sup = (sto[(sto.lineage == lineage) & (sto.pct >= min_pct)]
             .sort_values(['mouse','pct'], ascending=[True,False]).reset_index(drop=True))
    sup['super_label'] = [f"{m.replace('mouse_','M')}·{c}"
                          for m, c in zip(sup['mouse'], sup['clone_id'])]
    return sup[['mouse','clone_id','super_label','n_cells','pct','rank']]

# =====================================================================
#  4.  RE-EXPRESSED CLONES  (post-hoc, see notebook note)
# =====================================================================
# CDR3 pairs from TCR_Sequences/Results*.xlsx; specificity determined AFTER the
# scRNAseq analysis by re-expressing the TCRs. `old_clone_id` is the clone
# numbering of the ORIGINAL export, which does not match the current clone_id.
REEXPRESSED = pd.DataFrame([
 # old_id, CDR3a_aa,           CDR3b_aa,                 specificity,                   affinity
 (   1,'CATAGTGGYKVVF',       'CASSLERGVFF',            'CagA-specific',              'high'),
 (   4,'CATDAPGSWQLIF',       'CASSQDRGVRYEQYF',        'CagA-specific',              'high'),
 (   7,'CALSHNYAQGLTF',       'CASSQTGVNSDYTF',         'CagA-specific',              'high'),
 (  13,'CAMTASSSFSKLVF',      'CASSRGDPNERLFF',         'CagA-specific',              'lower'),
 (  15,'CALNSNQGGSAKLIF',     'CASSLAYWGGKDTQYF',       'CagA-specific',              'high'),
 (  29,'CALSPGSWQLIF',        'CASSLAGLGGLVSRGQNTLYF',  'CagA-specific',              'lower'),
 ( 720,'CAARGTASLGKLQF',      'CASSLSGGGAETLYF',        'not CagA-specific',           None),
 ( 778,'CALSMITEGADRLTF',     'CASQTNTGQLYF',           'not CagA-specific',           None),
 (1033,'CAMREGLNNAGAKLTF',    'CASRGTSSNERLFF',         're-expression unsuccessful',  None),
 (1159,'CATEGASGSWQLIF',      'CASTSLGSQNTLYF',         'not CagA-specific',           None),
], columns=['old_clone_id','cdr3_a_aa','cdr3_b_aa','specificity','affinity'])

def link_reexpressed(adata):
    """Match the re-expressed TCRs to the current clone_id by CDR3 alpha+beta AA
    and write `re_expressed_as` and `CagA_specificity` into adata.obs.
    Returns the per-clone link table."""
    import scirpy as ir
    aa = ir.get.airr(adata, 'junction_aa', ['VJ_1','VDJ_1'])
    key = aa['VJ_1_junction_aa'].astype(str) + '|' + aa['VDJ_1_junction_aa'].astype(str)
    ref = REEXPRESSED.set_index(REEXPRESSED.cdr3_a_aa + '|' + REEXPRESSED.cdr3_b_aa)

    old = key.map(ref['old_clone_id'])
    adata.obs['re_expressed_as'] = pd.Categorical(
        old.map(lambda v: '' if pd.isna(v) else f"clone {int(v)}").fillna(''))
    adata.obs['CagA_specificity'] = pd.Categorical(key.map(ref['specificity']).fillna('not tested'))

    link = (pd.DataFrame({'old_clone_id':old,
                          'clone_id':adata.obs['clone_id'].astype(str).values,
                          'mouse':adata.obs['mouse_corrected'].astype(str).values})
              .dropna(subset=['old_clone_id'])
              .groupby(['old_clone_id','clone_id','mouse']).size()
              .rename('n_cells').reset_index())
    link['specificity'] = link.old_clone_id.map(REEXPRESSED.set_index('old_clone_id')['specificity'])
    link['affinity']    = link.old_clone_id.map(REEXPRESSED.set_index('old_clone_id')['affinity'])
    return link.sort_values('n_cells', ascending=False).reset_index(drop=True)


# =====================================================================
#  5.  PRE-SPECIFIED GENE MODULES
# =====================================================================
# Taken from the literature before these cells were scored, so the module
# comparison is not a re-test of genes picked out of the differential
# expression run on the same cells (which would be circular).
SITE_MODULES = {
    # NOTE the split of what is usually lumped together as "immediate-early".
    # In this dataset the two halves move in OPPOSITE directions between
    # stomach and gut, so a combined IEG module cancels itself out and looks
    # null. They are separated on purpose:
    #   * NFAT/TCR-specific (Nr4a family, Egr2/3, Irf4, Tnfaip3, Rgs16) report
    #     TCR signal strength;
    #   * AP-1 / stress (Fos, Jun, Dusp1, Zfp36, Hspa1a/b) is the classic
    #     tissue-dissociation artefact signature and must not be read as TCR
    #     signalling in a cross-tissue comparison.
    'TCR-induced (NFAT)'  : ['Nr4a1','Nr4a2','Nr4a3','Egr2','Egr3','Irf4',
                             'Tnfaip3','Rgs16','Bhlhe40'],
    'AP-1 / stress'       : ['Fos','Fosb','Jun','Junb','Jund','Dusp1','Dusp2',
                             'Egr1','Ier2','Zfp36','Hspa1a','Hspa1b'],
    'costim / checkpoint' : ['Ctla4','Icos','Pdcd1','Havcr2','Lag3','Tigit','Tnfrsf9'],
    'cytotoxicity'        : ['Gzma','Gzmb','Gzmk','Prf1','Nkg7','Ifng','Ccl3','Ccl4'],
    'tissue residency'    : ['Cd69','Itgae','Itga1','Zfp683','Cxcr6','Prdm1','Cd160'],
    'resting'             : ['Sell','Ccr7','Lef1','S1pr1','Klf2','Tcf7'],
    'proliferation'       : ['Mki67','Top2a','Stmn1','Birc5','Pclaf'],
}
SITE_MAP    = {'STO':'stomach','INT':'gut','COL':'gut'}
