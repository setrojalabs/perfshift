#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "perfshift_core.hpp"
namespace py=pybind11;
using namespace perfshift;
PYBIND11_MODULE(_core,m){
 m.doc()="Shared perfshift C++17 numerical core";
 m.def("auc",[](Vec s,Vec a,Vec b){auto z=compute_auc_exact({s,a,b});return py::make_tuple(z.estimate,z.grad_A,z.grad_B);});
 m.def("calibration_feasibility",[](Vec s,Vec a,Vec b){auto z=check_calibration_feasibility({s,a,b});py::dict d;d["feasible"]=z.is_feasible;d["prevalence"]=z.prevalence_mu;d["moment"]=z.observed_moment_tau;d["lower"]=z.lower_bound_T_minus;d["upper"]=z.upper_bound_T_plus;d["margin"]=z.boundary_margin;return d;});
 m.def("calibration",[](Vec s,Vec a,Vec b,bool fixed){return compute_calibration_params({s,a,b},fixed);},py::arg("score"),py::arg("cases"),py::arg("controls"),py::arg("fixed_slope")=false);
 m.def("cluster_covariance",[](std::vector<int> s,std::vector<int> c,Vec v,std::size_t p){auto z=compute_cluster_covariance(s,c,v,p);return py::make_tuple(z.covariance,z.degrees_of_freedom,z.clusters);});
 m.def("bootstrap",&generate_rescaled_bootstrap_multipliers,py::arg("strata"),py::arg("cluster"),py::arg("seed"),py::arg("stream")=0);
 m.def("regression",&weighted_regression);
 m.def("predict",&predict);
 m.def("shapley",&shapley);
 m.def("contrasts",&contrasts);
 m.def("three_factor",&three_factor);
 m.def("project",[](Vec p,Vec base,Vec phi,Vec target,int max_iter,double tol){auto z=project_nonnegative_kl(p,base,phi,target,max_iter,tol);py::dict out;out["cases"]=z.cases;out["controls"]=z.controls;out["lambda"]=z.lambda;out["converged"]=z.converged;out["iterations"]=z.iterations;out["max_moment_error"]=z.max_moment_error;out["independent_columns"]=z.independent_columns;out["status"]=z.status;return out;},py::arg("mass"),py::arg("baseline"),py::arg("basis"),py::arg("target"),py::arg("max_iter")=200,py::arg("tol")=1e-10);
 m.def("pr_auc",[](Vec s,Vec a,Vec b){return pr_auc({s,a,b});});
 m.def("partial_auc",[](Vec s,Vec a,Vec b,double fpr){return partial_auc({s,a,b},fpr);});
 m.def("uniform",[](std::uint64_t seed,std::uint64_t stream,int n){require(n>=0,"Negative RNG length");CMRG rng(seed,stream);Vec v(n);for(auto& x:v)x=rng.uniform();return v;});
}
