# DCGS model training, endpoint OS
generated 2026-12-14 17:39

## Frozen gene sets

- DCGS: 20 genes (significant with the same direction in all discovery cohorts)
- DCGS_LS: 1 genes (genes selected in >= 3/5 LOCO folds)
- DCGS_FS: 2 genes (union across LOCO folds (no gene met >= 3/5))

## Data

  cohort     split  n_expr  n_clinical  genes_absent_from_cohort  events  median_followup_y
   FUSCC Discovery     258         258                         0      30           5.641667
GSE58812 Discovery     107         107                         0      29           5.551913
METABRIC Discovery     319         319                         0     168           7.911111
   SCANB Discovery     326         326                         0     103           8.202186
    TCGA Discovery     152         152                         0      25           2.573333
 JBordet  External      91          91                       100      21           7.520548

## Final models

status
skipped    4
ok         2

## Published-signature refits

status
ok    124

## Nested LOCO models

status
skipped    16
ok         14

## External validation (cohort-level numbers: benchmark/unified_metrics.csv)

Top 15 by n-weighted mean C-index:

          design                   family       signature           model weighting  n_cohorts  total_n  c_mean_unweighted  c_mean_n_weighted  c_mean_iv_weighted    c_min    c_max  auc3_mean  auc5_mean  ibs_mean
           final Published_gene_set_refit  YanjunHu_Sig27           CoxPH      none          1       91           0.765314           0.765314            0.765314 0.765314 0.765314   0.783783   0.787112  0.078201
           final Published_gene_set_refit      Qiong_Sig5        DeepSurv      none          1       91           0.763838           0.763838            0.763838 0.763838 0.763838   0.898750   0.881203  0.076077
           final Published_gene_set_refit      Qiong_Sig5           CoxPH      none          1       91           0.758672           0.758672            0.758672 0.758672 0.758672   0.902895   0.882362  0.079584
           final              DCGS_family            DCGS           CoxPH      none          1       91           0.733579           0.733579            0.733579 0.733579 0.733579   0.912961   0.767125  0.076295
score_no_fitting    DCGS_family_SingScore            DCGS       SingScore       NaN          1       91           0.724723           0.724723            0.724723 0.724723 0.724723   0.897566   0.753117       NaN
score_no_fitting       DCGS_family_ssGSEA            DCGS          ssGSEA       NaN          1       91           0.715867           0.715867            0.715867 0.715867 0.715867   0.882401   0.735593       NaN
           final Published_gene_set_refit  ZeyuXing_Sig23           CoxPH      none          1       91           0.715129           0.715129            0.715129 0.715129 0.715129   0.885000   0.758437  0.080142
           final Published_gene_set_refit XiaoFenLi_Sig21           CoxPH      none          1       91           0.711439           0.711439            0.711439 0.711439 0.711439   0.778010   0.715315  0.078428
           final Published_gene_set_refit LigangBao_Sig47           CoxPH      none          1       91           0.705535           0.705535            0.705535 0.705535 0.705535   0.728668   0.729437  0.081832
           final Published_gene_set_refit   HanWang_Sig41           CoxPH      none          1       91           0.701845           0.701845            0.701845 0.701845 0.701845   0.940411   0.843230  0.080927
           final              DCGS_family            DCGS        DeepSurv      none          1       91           0.701845           0.701845            0.701845 0.701845 0.701845   0.879671   0.740784  0.073659
           final Published_gene_set_refit     Maoni_Sig10        DeepSurv      none          1       91           0.700369           0.700369            0.700369 0.700369 0.700369   0.877845   0.727711  0.077306
           final Published_gene_set_refit     JiLiu_Sig20           CoxPH      none          1       91           0.696679           0.696679            0.696679 0.696679 0.696679   0.889095   0.740359  0.078231
score_no_fitting                RiskScore  YanjunHu_Sig27 published_score       NaN          1       91           0.695941           0.695941            0.695941 0.695941 0.695941   0.690625   0.665385       NaN
           final Published_gene_set_refit     Maoni_Sig10           CoxPH      none          1       91           0.694465           0.694465            0.694465 0.694465 0.694465   0.851974   0.720668  0.079984

DCGS family:

design      family signature    model weighting  n_cohorts  total_n  c_mean_unweighted  c_mean_n_weighted  c_mean_iv_weighted    c_min    c_max  auc3_mean  auc5_mean  ibs_mean
 final DCGS_family      DCGS    CoxPH      none          1       91           0.733579           0.733579            0.733579 0.733579 0.733579   0.912961   0.767125  0.076295
 final DCGS_family      DCGS DeepSurv      none          1       91           0.701845           0.701845            0.701845 0.701845 0.701845   0.879671   0.740784  0.073659
