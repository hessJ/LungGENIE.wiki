```setwd(path_of_lunggenie_repo)

source("lunggenie_methods.R")

# --- Load blood transcriptome for new sample that you want to impute brain region transcriptome
new_dat = data.frame(fread("blood_transcriptome_data.txt"))

# --- LungGENIE functions

# load paired blood-brain transcriptome data for GTExv8
load_expr_data(path_to_data = full_path_to_paired_lung_blood_data_from_gtex)

# re-train LR models using genes from new samples 
n_comps_lunggenie = 20

retrain_gtex(gene_list = colnames(new_dat), output = "~/Documents/BrainGENIE/", ncomps = n_comps_lunggenie, 
             prop_for_test_set = 0.0, n_folds = 5)

# load LR prediction performance from cross-validation
perf = load_cv_performance()

# filter genes that were significantly predicted via cross-validation
perf = perf[(perf$Cor >= 0.1 & perf$fdr < 0.05), ]

# run PCA on full GTEx data
blood.pca = fit_pca(gene_list = colnames(new_dat))

# train LR models using full GTEx data
trained.models = fit_lr_weights_in_gtex(pca_model = blood.pca, gene_list = perf$gene, n_comps = n_comps_lunggenie)

# obtain PCs in new samples based on PCA solution from GTEx
fit.pca.to.new.samples = predict_pca(dat = new_dat, pca_model = blood.pca)

# run imputation step on the PCA solution in new samples based on LR model weights obtained from full GTEx
imputed = impute_gxp(pca_in_new_sample = fit.pca.to.new.samples, trained_model = trained.models, scale = TRUE)
```