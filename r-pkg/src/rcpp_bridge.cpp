// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include "perfshift_core.hpp"
using namespace Rcpp;
// [[Rcpp::export]]
List cpp_auc(NumericVector score,NumericVector cases,NumericVector controls){auto z=perfshift::compute_auc_exact({as<perfshift::Vec>(score),as<perfshift::Vec>(cases),as<perfshift::Vec>(controls)});return List::create(_["estimate"]=z.estimate,_["grad_A"]=z.grad_A,_["grad_B"]=z.grad_B);}
// [[Rcpp::export]]
List cpp_calibration_feasibility(NumericVector score,NumericVector cases,NumericVector controls){auto z=perfshift::check_calibration_feasibility({as<perfshift::Vec>(score),as<perfshift::Vec>(cases),as<perfshift::Vec>(controls)});return List::create(_["feasible"]=z.is_feasible,_["prevalence"]=z.prevalence_mu,_["moment"]=z.observed_moment_tau,_["lower"]=z.lower_bound_T_minus,_["upper"]=z.upper_bound_T_plus,_["margin"]=z.boundary_margin);}
// [[Rcpp::export]]
NumericVector cpp_calibration(NumericVector score,NumericVector cases,NumericVector controls,bool fixed_slope=false){auto z=perfshift::compute_calibration_params({as<perfshift::Vec>(score),as<perfshift::Vec>(cases),as<perfshift::Vec>(controls)},fixed_slope);return NumericVector::create(z.first,z.second);}
// [[Rcpp::export]]
List cpp_cluster_covariance(IntegerVector strata,IntegerVector cluster,NumericMatrix influence){std::size_t p=influence.ncol();perfshift::Vec v;for(int i=0;i<influence.nrow();++i)for(int j=0;j<influence.ncol();++j)v.push_back(influence(i,j));auto z=perfshift::compute_cluster_covariance(as<std::vector<int>>(strata),as<std::vector<int>>(cluster),v,p);NumericMatrix out(p,p);for(std::size_t j=0;j<p;++j)for(std::size_t k=0;k<p;++k)out(j,k)=z.covariance[j*p+k];return List::create(_["covariance"]=out,_["df"]=z.degrees_of_freedom,_["clusters"]=z.clusters);}
// [[Rcpp::export]]
NumericVector cpp_bootstrap(IntegerVector strata,IntegerVector cluster,double seed,double stream=0){return wrap(perfshift::generate_rescaled_bootstrap_multipliers(as<std::vector<int>>(strata),as<std::vector<int>>(cluster),static_cast<std::uint64_t>(seed),static_cast<std::uint64_t>(stream)));}
// [[Rcpp::export]]
NumericVector cpp_regression(NumericMatrix X,NumericVector y,NumericVector weights,bool logistic){perfshift::Vec v;for(int i=0;i<X.nrow();++i)for(int j=0;j<X.ncol();++j)v.push_back(X(i,j));return wrap(perfshift::weighted_regression(v,as<perfshift::Vec>(y),as<perfshift::Vec>(weights),X.ncol(),logistic));}
// [[Rcpp::export]]
NumericVector cpp_shapley(NumericVector game){return wrap(perfshift::shapley(as<perfshift::Vec>(game)));}
// [[Rcpp::export]]
NumericVector cpp_contrasts(NumericVector cells){return wrap(perfshift::contrasts(as<perfshift::Vec>(cells)));}
// [[Rcpp::export]]
double cpp_pr_auc(NumericVector score,NumericVector cases,NumericVector controls){return perfshift::pr_auc({as<perfshift::Vec>(score),as<perfshift::Vec>(cases),as<perfshift::Vec>(controls)});}
// [[Rcpp::export]]
double cpp_partial_auc(NumericVector score,NumericVector cases,NumericVector controls,double max_fpr){return perfshift::partial_auc({as<perfshift::Vec>(score),as<perfshift::Vec>(cases),as<perfshift::Vec>(controls)},max_fpr);}
// [[Rcpp::export]]
NumericVector cpp_uniform(double seed,double stream,int n){perfshift::require(n>=0,"Negative RNG length");perfshift::CMRG rng(static_cast<std::uint64_t>(seed),static_cast<std::uint64_t>(stream));NumericVector out(n);for(auto& x:out)x=rng.uniform();return out;}
// [[Rcpp::export]]
NumericVector cpp_three_factor(NumericVector cells){return wrap(perfshift::three_factor(as<perfshift::Vec>(cells)));}
// [[Rcpp::export]]
List cpp_project(NumericVector mass,NumericVector baseline,NumericMatrix basis,NumericVector target,int max_iter=200,double tol=1e-10){perfshift::Vec v;for(int i=0;i<basis.nrow();++i)for(int j=0;j<basis.ncol();++j)v.push_back(basis(i,j));auto z=perfshift::project_nonnegative_kl(as<perfshift::Vec>(mass),as<perfshift::Vec>(baseline),v,as<perfshift::Vec>(target),max_iter,tol);return List::create(_["cases"]=z.cases,_["controls"]=z.controls,_["lambda"]=z.lambda,_["converged"]=z.converged,_["iterations"]=z.iterations,_["max_moment_error"]=z.max_moment_error,_["independent_columns"]=z.independent_columns,_["status"]=z.status);}
