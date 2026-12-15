# DCGS model training, endpoint EFS
generated 2026-12-14 17:25

## Frozen gene sets

- DCGS: 15 genes (significant with the same direction in all discovery cohorts)
- DCGS_LS: 10 genes (genes selected in >= 3/6 LOCO folds)
- DCGS_FS: 2 genes (union across LOCO folds (no gene met >= 3/6))

## Data

  cohort     split  n_expr  n_clinical  genes_absent_from_cohort  events  median_followup_y
   FUSCC Discovery     358         358                         0      49           3.775000
GSE21653 Discovery      83          83                         0      25           3.274167
GSE58812 Discovery     107         107                         0      31           5.532787
METABRIC Discovery     319         319                         0     131           7.236667
   SCANB Discovery     320         320                         0      61           5.513661
    TCGA Discovery     141         141                         0      23           2.242500
GSE19615  External      28          28                        43       5           4.208333
 JBordet  External      91          91                       100      27           7.065753

## Final models

status
ok (reused)    4
skipped        2

## Published-signature refits

status
ok (reused)    124

## Nested LOCO models

status
ok (reused)    24
skipped        12

## External validation (cohort-level numbers: benchmark/unified_metrics.csv)

Top 15 by n-weighted mean C-index:

          design                   family           signature           model weighting  n_cohorts  total_n  c_mean_unweighted  c_mean_n_weighted  c_mean_iv_weighted    c_min    c_max  auc3_mean  auc5_mean  ibs_mean
           final Published_gene_set_refit         Maoni_Sig10        DeepSurv      none          2      119           0.775006           0.753304            0.750957 0.734012 0.816000   0.830050   0.767916  0.117183
           final Published_gene_set_refit         Maoni_Sig10           CoxPH      none          2      119           0.773385           0.742354            0.738896 0.714771 0.832000   0.825610   0.797878  0.123623
           final              DCGS_family             DCGS_LS        DeepSurv      none          2      119           0.749913           0.736102            0.733084 0.723826 0.776000   0.816433   0.817942  0.103421
           final              DCGS_family                DCGS           CoxPH      none          2      119           0.761141           0.732098            0.733138 0.706282 0.816000   0.823565   0.817794  0.119418
           final              DCGS_family             DCGS_LS           CoxPH      none          2      119           0.756858           0.729783            0.726892 0.705716 0.808000   0.823055   0.824657  0.117110
           final              DCGS_family                DCGS        DeepSurv      none          2      119           0.746311           0.722123            0.718926 0.700623 0.792000   0.807341   0.822158  0.110765
           final Published_gene_set_refit         JiLiu_Sig20           CoxPH      none          2      119           0.757295           0.713510            0.727973 0.674590 0.840000   0.810089   0.728497  0.124173
           final Published_gene_set_refit          Qiong_Sig5           CoxPH      none          2      119           0.687572           0.712757            0.719288 0.640000 0.735144   0.716936   0.633918  0.125835
score_no_fitting    DCGS_family_SingScore                DCGS       SingScore       NaN          2      119           0.756446           0.712211            0.708066 0.672892 0.840000   0.815990   0.797529       NaN
           final Published_gene_set_refit         JiLiu_Sig20        DeepSurv      none          2      119           0.761050           0.710783            0.734792 0.666101 0.856000   0.813590   0.780359  0.115911
score_no_fitting       DCGS_family_ssGSEA                DCGS          ssGSEA       NaN          2      119           0.754182           0.708749            0.707586 0.668364 0.840000   0.811961   0.796861       NaN
score_no_fitting                RiskScore         Maoni_Sig10 published_score       NaN          2      119           0.720896           0.708665            0.709733 0.697793 0.744000   0.754275   0.762663       NaN
score_no_fitting    DCGS_family_SingScore             DCGS_LS       SingScore       NaN          2      119           0.744163           0.706132            0.693162 0.672326 0.816000   0.798822   0.782875       NaN
score_no_fitting       DCGS_family_ssGSEA             DCGS_LS          ssGSEA       NaN          2      119           0.743031           0.704401            0.692195 0.670062 0.816000   0.801359   0.803031       NaN
           final Published_gene_set_refit ShaoquanZheng_Sig38           CoxPH      none          2      119           0.725822           0.703493            0.696394 0.683645 0.768000   0.791522   0.778414  0.124946

DCGS family:

design      family signature    model weighting  n_cohorts  total_n  c_mean_unweighted  c_mean_n_weighted  c_mean_iv_weighted    c_min  c_max  auc3_mean  auc5_mean  ibs_mean
 final DCGS_family   DCGS_LS DeepSurv      none          2      119           0.749913           0.736102            0.733084 0.723826  0.776   0.816433   0.817942  0.103421
 final DCGS_family      DCGS    CoxPH      none          2      119           0.761141           0.732098            0.733138 0.706282  0.816   0.823565   0.817794  0.119418
 final DCGS_family   DCGS_LS    CoxPH      none          2      119           0.756858           0.729783            0.726892 0.705716  0.808   0.823055   0.824657  0.117110
 final DCGS_family      DCGS DeepSurv      none          2      119           0.746311           0.722123            0.718926 0.700623  0.792   0.807341   0.822158  0.110765
