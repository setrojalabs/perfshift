# Public longitudinal clinical follow-up from survival::pbcseq.
# This is a paired, observed-follow-up target. Attrition is not corrected.
library(survival)
library(perfshift)
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[1] else 'results/pbc'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- survival::pbcseq
base <- d[d$day == 0, ]
follow <- d[d$day >= 270 & d$day <= 540, ]
follow <- follow[order(follow$id, abs(follow$day-365)), ]
follow <- follow[!duplicated(follow$id), ]
needed <- c('id','bili','albumin','age','sex')
base <- base[stats::complete.cases(base[needed]), ]
follow <- follow[stats::complete.cases(follow[needed]), ]
ids <- intersect(base$id,follow$id)
frames <- lapply(list(base,follow),function(z) {
  z <- z[match(ids,z$id), ]
  z$high_bilirubin <- as.integer(z$bili >= 2)
  z$age20 <- (z$age-50)/20; z$albumin1 <- z$albumin-3.5
  # A prespecified illustrative rule, not estimated on either evaluation wave.
  z$risk <- plogis(-0.5 + 0.3*z$age20 - z$albumin1)
  z
})
design <- perfshift_cohort(frames[[1]],frames[[2]],psu='id',relation='linked')
fit <- perfshift_fit(design,~risk,~high_bilirubin,~age20+albumin1,folds=1)
dec <- perfshift_decompose(fit,c('auc','brier','logloss'))
inf <- perfshift_infer(dec,method='bootstrap',B=499,seed=20261130)
write.csv(dec$cells,file.path(out,'pbc_cells.csv'))
write.csv(dec$components,file.path(out,'pbc_components.csv'))
write.csv(inf$table,file.path(out,'pbc_intervals.csv'),row.names=FALSE)
write.csv(inf$failures,file.path(out,'pbc_failures.csv'),row.names=FALSE)
metadata <- c('Public data: survival::pbcseq; follow-up laboratory data from the Mayo Clinic PBC study.',
  paste('Installed survival version:',packageVersion('survival')),
  paste('Paired complete-case subjects:',length(ids)),
  paste('Baseline events:',sum(frames[[1]]$high_bilirubin)),
  paste('Follow-up events:',sum(frames[[2]]$high_bilirubin)),
  paste('Failed replicates:',nrow(inf$failures)),
  'Follow-up visit: nearest day 365 within days 270-540; baseline day 0.',
  'Target: subjects observed with complete measurements at both selected visits.',
  'Missingness is potentially informative. This analysis does not correct selection/attrition.',
  'This is longitudinal clinical follow-up, not a representative population aging study.',
  'Rule: expit(-0.5 + 0.3*(age-50)/20 - (albumin-3.5)); prespecified illustrative rule.',
  'Reference: Therneau and Grambsch (2000), Modeling Survival Data: Extending the Cox Model.',
  'Documentation: https://stat.ethz.ch/R-manual/R-devel/library/survival/html/pbcseq.html')
writeLines(metadata,file.path(out,'pbc_provenance.txt'))
cat(paste(metadata[2:6],collapse='\n'),'\n')
