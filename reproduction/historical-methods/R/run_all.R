# Run from the project root: Rscript --vanilla R/run_all.R tests|simulation|applied|all
args<-commandArgs(TRUE);mode<-if(length(args))args[1] else 'tests'
allowed<-c('tests','simulation','applied','all');if(!mode%in%allowed)stop('Choose tests, simulation, applied or all')
for(p in c('audit','logs','data/local','data/synthetic','results/applied','results/simulation','figures'))dir.create(p,recursive=TRUE,showWarnings=FALSE)
pkgs<-c('Matrix','survey','haven','dplyr','tidyselect','tibble','digest','jsonlite','ranger');missing<-pkgs[!vapply(pkgs,requireNamespace,TRUE,quietly=TRUE)];if(length(missing))stop('Install required packages: ',paste(missing,collapse=', '))
run<-function(script,args=character()){log<-paste0('logs/reproduce_',tools::file_path_sans_ext(basename(script)),'.log');cat('Running',script,paste(args,collapse=' '),'\n');code<-system2(file.path(R.home('bin'),'Rscript'),c('--vanilla',shQuote(script),args),stdout=log,stderr=log);if(code!=0)stop('Stage failed: ',script,'; inspect ',log)}
if(mode%in%c('tests','all')){
 for(s in c('verify_blueprint.R','test_metrics.R','test_cell_engine.R','test_three_factor.R','test_iid_comparison.R','test_quadrature.R','test_calibration_solver.R','test_exact_auc_remainder.R','test_nuisance_cache.R','test_fast.R','test_design_comparison.R','test_performance_summary.R'))run(paste0('tests/',s))
 run('R/make_synthetic_example.R')
 run('tests/test_calibration_feasibility.R')
}
if(mode%in%c('simulation','all')){
 run('R/run_simulation.R','pilot');run('R/summarize_simulation.R','pilot')
 run('R/run_simulation.R','production');run('R/summarize_simulation.R','production')
 run('R/run_design_comparison.R');run('R/summarize_design_comparison.R')
}
if(mode%in%c('applied','all')){
 run('R/run_applied.R');run('tests/test_applied_points.R');run('tests/test_survey_reference.R')
 run('R/run_applied_bootstrap.R','1000');run('R/summarize_applied.R')
 run('R/run_applied_sensitivity.R');run('R/run_applied_mi.R')
 run('R/run_log_interval_sensitivity.R');run('R/summarize_log_interval.R')
 run('R/run_applied_jackknife.R');run('R/summarize_jackknife.R')
 run('R/export_applied_metadata.R')
 run('R/export_restricted_analysis_data.R')
}
writeLines(capture.output(sessionInfo()),'audit/session_info.txt');cat('Requested stages completed\n')
