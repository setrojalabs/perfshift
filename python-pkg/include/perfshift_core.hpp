// Copyright (C) 2026 Sunday A. Adetunji and Oluwatimileyin C. Adetunji
// SPDX-License-Identifier: GPL-3.0-only
#ifndef PERFSHIFT_CORE_HPP
#define PERFSHIFT_CORE_HPP
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace perfshift {
using Vec=std::vector<double>;
inline void require(bool ok,const std::string& msg){if(!ok)throw std::invalid_argument(msg);}
inline double sum(const Vec& x){return std::accumulate(x.begin(),x.end(),0.0);}
inline void finite(const Vec& x){for(double z:x)require(std::isfinite(z),"Non-finite numerical input");}
inline double expit(double x){return x>=0?1/(1+std::exp(-x)):std::exp(x)/(1+std::exp(x));}
struct SignedMeasure {Vec scores,case_mass,control_mass;};
struct AucResult {double estimate;Vec grad_A,grad_B;};
struct CalibrationFeasibility {bool is_feasible;double prevalence_mu,observed_moment_tau,lower_bound_T_minus,upper_bound_T_plus,boundary_margin;};
struct CovarianceResult {Vec covariance;int degrees_of_freedom;std::size_t clusters;};
inline void check(const SignedMeasure& x){require(!x.scores.empty()&&x.scores.size()==x.case_mass.size()&&x.scores.size()==x.control_mass.size(),"Incompatible signed-measure vectors");finite(x.scores);finite(x.case_mass);finite(x.control_mass);require(sum(x.case_mass)>0&&sum(x.control_mass)>0,"Nonpositive case or control mass");}
inline std::vector<std::size_t> ordering(const Vec& p){std::vector<std::size_t> o(p.size());std::iota(o.begin(),o.end(),0);std::stable_sort(o.begin(),o.end(),[&](std::size_t i,std::size_t j){return p[i]<p[j];});return o;}

inline AucResult compute_auc_exact(const SignedMeasure& x){
 check(x);const auto n=x.scores.size();auto o=ordering(x.scores);double ma=sum(x.case_mass),mb=sum(x.control_mass),num=0,ca=0,cb=0;Vec da(n),db(n);
 for(std::size_t l=0;l<n;){std::size_t r=l+1;while(r<n&&x.scores[o[r]]==x.scores[o[l]])++r;double a=0,b=0;for(auto k=l;k<r;++k){a+=x.case_mass[o[k]];b+=x.control_mass[o[k]];}num+=a*(cb+b/2);for(auto k=l;k<r;++k){da[o[k]]=cb+b/2;db[o[k]]=ma-ca-a/2;}ca+=a;cb+=b;l=r;}
 double est=num/(ma*mb);for(auto& z:da)z=z/(ma*mb)-est/ma;for(auto& z:db)z=z/(ma*mb)-est/mb;return {est,da,db};
}
inline CalibrationFeasibility check_calibration_feasibility(const SignedMeasure& x){
 check(x);Vec p(x.scores.size()),L(p.size());double total=sum(x.case_mass)+sum(x.control_mass),mu=sum(x.case_mass)/total,tau=0;
 for(std::size_t i=0;i<p.size();++i){require(x.scores[i]>0&&x.scores[i]<1,"Calibration scores must lie strictly inside (0,1)");p[i]=(x.case_mass[i]+x.control_mass[i])/total;require(p[i]>=-1e-12,"Negative covariate mass");p[i]=std::max(0.0,p[i]);L[i]=std::log(x.scores[i]/(1-x.scores[i]));tau+=x.case_mass[i]*L[i]/total;}
 auto o=ordering(L);auto bound=[&](bool rev){double left=mu,value=0;for(std::size_t j=0;j<o.size();++j){auto i=o[rev?o.size()-1-j:j];double take=std::min(p[i],std::max(0.0,left));value+=take*L[i];left-=take;}return value;};
 double lo=bound(false),hi=bound(true),margin=std::min(tau-lo,hi-tau);bool varied=false;double first=0;bool seen=false;for(std::size_t i=0;i<p.size();++i)if(p[i]>0){if(seen&&L[i]!=first)varied=true;first=L[i];seen=true;}
 return {varied&&mu>0&&mu<1&&tau>lo&&tau<hi,mu,tau,lo,hi,margin};
}
inline std::pair<double,double> compute_calibration_params(const SignedMeasure& x,bool fixed_slope=false){
 check(x);auto feas=check_calibration_feasibility(x);if(!fixed_slope)require(feas.is_feasible,"Calibration root outside the strict finite-root feasibility region");
 Vec L(x.scores.size()),P(L.size());double total=sum(x.case_mass)+sum(x.control_mass);for(std::size_t i=0;i<L.size();++i){L[i]=std::log(x.scores[i]/(1-x.scores[i]));P[i]=x.case_mass[i]+x.control_mass[i];}
 double a=std::log(feas.prevalence_mu/(1-feas.prevalence_mu)),b=fixed_slope?1:0;
 auto objective=[&](double aa,double bb){double v=0;for(std::size_t i=0;i<L.size();++i){double e=aa+bb*L[i];v+=x.case_mass[i]*e-P[i]*(std::max(e,0.0)+std::log1p(std::exp(-std::abs(e))));}return v;};
 for(int it=0;it<200;++it){double s0=0,s1=0,h00=0,h01=0,h11=0;for(std::size_t i=0;i<L.size();++i){double p=expit(a+b*L[i]),s=x.case_mass[i]-P[i]*p,v=P[i]*p*(1-p);s0+=s;s1+=s*L[i];h00+=v;h01+=v*L[i];h11+=v*L[i]*L[i];}if(std::max(std::abs(s0),fixed_slope?0:std::abs(s1))<1e-10*total)return {a,b};double det=h00*h11-h01*h01;require(h00>0&&(fixed_slope||det>1e-20*total*total),"Singular calibration derivative");double d0=fixed_slope?s0/h00:(h11*s0-h01*s1)/det,d1=fixed_slope?0:(h00*s1-h01*s0)/det;double scale=std::min(1.0,5/std::max(std::abs(d0),std::abs(d1)));d0*=scale;d1*=scale;double rate=1,val=objective(a,b);while(rate>1e-10&&objective(a+rate*d0,b+rate*d1)<val-1e-13*total)rate/=2;a+=rate*d0;b+=rate*d1;}
 throw std::runtime_error("Calibration solver did not converge");
}
inline CovarianceResult compute_cluster_covariance(const std::vector<int>& strata,const std::vector<int>& cluster,const Vec& influence,std::size_t p){
 require(p>0&&strata.size()==cluster.size()&&influence.size()==strata.size()*p,"Incompatible cluster covariance dimensions");finite(influence);
 std::map<std::pair<int,int>,Vec> agg;for(std::size_t i=0;i<strata.size();++i){auto& a=agg[{strata[i],cluster[i]}];if(a.empty())a.assign(p,0);for(std::size_t j=0;j<p;++j)a[j]+=influence[i*p+j];}
 std::map<int,std::vector<Vec>> groups;for(auto& x:agg)groups[x.first.first].push_back(x.second);Vec cov(p*p,0);int df=0;
 for(auto& pair:groups){auto& g=pair.second;std::size_t n=g.size();require(n>=2,"At least two independent clusters per variance stratum required");df+=static_cast<int>(n)-1;Vec m(p,0);for(auto& a:g)for(std::size_t j=0;j<p;++j)m[j]+=a[j]/n;for(auto& a:g)for(std::size_t j=0;j<p;++j)for(std::size_t k=0;k<p;++k)cov[j*p+k]+=double(n)/(n-1)*(a[j]-m[j])*(a[k]-m[k]);}
 return {cov,df,agg.size()};
}

// MRG32k3a (L'Ecuyer combined multiple-recursive generator). Stream jumps
// follow the published 2^127 transition matrices; no thread-order RNG state.
class CMRG {
 std::array<std::uint64_t,3> s1,s2;
 static constexpr std::uint64_t m1=4294967087ULL,m2=4294944443ULL;
 static std::uint64_t mul(std::uint64_t a,std::uint64_t b,std::uint64_t m){std::uint64_t z=0;while(b){if(b&1)z=(z+a)%m;a=(2*a)%m;b>>=1;}return z;}
 static std::array<std::uint64_t,3> jump(const std::array<std::uint64_t,3>& s,const std::array<std::array<std::uint64_t,3>,3>& a,std::uint64_t m){std::array<std::uint64_t,3> z{};for(int i=0;i<3;++i)for(int j=0;j<3;++j)z[i]=(z[i]+mul(a[i][j],s[j],m))%m;return z;}
 public:
 explicit CMRG(std::uint64_t seed=1,std::uint64_t stream=0){std::uint64_t z=seed;auto nextseed=[&](){z+=0x9e3779b97f4a7c15ULL;auto v=z;v=(v^(v>>30))*0xbf58476d1ce4e5b9ULL;v=(v^(v>>27))*0x94d049bb133111ebULL;return v^(v>>31);};for(int j=0;j<3;++j){s1[j]=1+nextseed()%(m1-1);s2[j]=1+nextseed()%(m2-1);}require(stream<1000000,"Stream index exceeds supported jump budget");for(std::uint64_t k=0;k<stream;++k){s1=jump(s1,{{{{2427906178,3580155704,949770784}},{{226153695,1230515664,3580155704}},{{1988835001,986791581,1230515664}}}},m1);s2=jump(s2,{{{{1464411153,277697599,1610723613}},{{32183930,1464411153,1022607788}},{{2824425944,32183930,2093834863}}}},m2);}}
 double uniform(){auto p1=(1403580*s1[1]%m1+m1-810728*s1[0]%m1)%m1;auto p2=(527612*s2[2]%m2+m2-1370589*s2[0]%m2)%m2;s1={s1[1],s1[2],p1};s2={s2[1],s2[2],p2};return double(p1>p2?p1-p2:p1+m1-p2)/double(m1+1);}
};
inline Vec generate_rescaled_bootstrap_multipliers(const std::vector<int>& strata,const std::vector<int>& cluster,std::uint64_t seed,std::uint64_t stream=0){
 require(strata.size()==cluster.size(),"Cluster vectors differ in length");std::map<int,std::vector<int>> groups;for(std::size_t i=0;i<strata.size();++i)groups[strata[i]].push_back(cluster[i]);std::map<std::pair<int,int>,double> values;CMRG rng(seed,stream);for(auto& pr:groups){auto& g=pr.second;std::sort(g.begin(),g.end());g.erase(std::unique(g.begin(),g.end()),g.end());require(g.size()>1,"Singleton variance stratum");for(int id:g)values[{pr.first,id}]=0;for(std::size_t k=0;k<g.size()-1;++k){auto j=std::min(g.size()-1,static_cast<std::size_t>(rng.uniform()*g.size()));values[{pr.first,g[j]}]+=double(g.size())/(g.size()-1);}}Vec out(strata.size());for(std::size_t i=0;i<out.size();++i)out[i]=values[{strata[i],cluster[i]}];return out;
}
inline Vec solve(Vec A,Vec b){std::size_t p=b.size();require(A.size()==p*p,"Incompatible linear system");double mx=0;for(auto x:A)mx=std::max(mx,std::abs(x));for(std::size_t j=0;j<p;++j){auto pivot=j;for(auto i=j+1;i<p;++i)if(std::abs(A[i*p+j])>std::abs(A[pivot*p+j]))pivot=i;require(std::abs(A[pivot*p+j])>std::max(1e-14,1e-12*mx),"Rank-deficient nuisance design");for(std::size_t k=j;k<p;++k)std::swap(A[j*p+k],A[pivot*p+k]);std::swap(b[j],b[pivot]);for(auto i=j+1;i<p;++i){double r=A[i*p+j]/A[j*p+j];for(auto k=j;k<p;++k)A[i*p+k]-=r*A[j*p+k];b[i]-=r*b[j];}}Vec beta(p);for(std::size_t jj=p;jj>0;--jj){auto j=jj-1;double v=b[j];for(auto k=j+1;k<p;++k)v-=A[j*p+k]*beta[k];beta[j]=v/A[j*p+j];}return beta;}
inline Vec weighted_regression(const Vec& X,const Vec& y,const Vec& w,std::size_t p,bool logistic){
 require(p>0&&y.size()==w.size()&&X.size()==y.size()*p,"Incompatible nuisance model dimensions");finite(X);finite(y);finite(w);double W=sum(w);require(W>0,"Empty nuisance training fold");for(auto wi:w)require(wi>=0,"Negative nuisance weight");if(logistic)for(auto yi:y)require(yi>=0&&yi<=1,"Logistic response outside [0,1]");Vec beta(p,0);if(logistic){double mu=0;for(std::size_t i=0;i<y.size();++i)mu+=w[i]*y[i]/W;require(mu>0&&mu<1,"Training fold lacks both classes");}
 auto obj=[&](const Vec& b){double out=0;for(std::size_t i=0;i<y.size();++i){double e=0;for(std::size_t j=0;j<p;++j)e+=X[i*p+j]*b[j];out+=w[i]*(logistic?(y[i]*e-std::max(e,0.0)-std::log1p(std::exp(-std::abs(e)))):-.5*(y[i]-e)*(y[i]-e))/W;}return out;};
 for(int it=0;it<150;++it){Vec s(p,0),H(p*p,0);for(std::size_t i=0;i<y.size();++i){double e=0;for(std::size_t j=0;j<p;++j)e+=X[i*p+j]*beta[j];double m=logistic?expit(e):e,v=logistic?m*(1-m):1;for(std::size_t j=0;j<p;++j){s[j]+=w[i]/W*X[i*p+j]*(y[i]-m);for(std::size_t k=0;k<p;++k)H[j*p+k]+=w[i]/W*v*X[i*p+j]*X[i*p+k];}}double norm=0;for(auto v:s)norm=std::max(norm,std::abs(v));if(norm<1e-11)return beta;Vec step=solve(H,s);double scale=1,old=obj(beta);Vec next(p);while(scale>1e-10){for(std::size_t j=0;j<p;++j)next[j]=beta[j]+scale*step[j];if(obj(next)>=old-1e-14)break;scale/=2;}beta=next;}
 throw std::runtime_error("Nuisance regression did not converge");
}
inline Vec predict(const Vec& X,const Vec& beta,bool logistic){require(!beta.empty()&&X.size()%beta.size()==0,"Prediction matrix mismatch");finite(X);finite(beta);Vec out(X.size()/beta.size());for(std::size_t i=0;i<out.size();++i){double e=0;for(std::size_t j=0;j<beta.size();++j)e+=X[i*beta.size()+j]*beta[j];out[i]=logistic?expit(e):e;}return out;}
inline Vec shapley(const Vec& game){std::size_t n=game.size(),d=0;while((std::size_t(1)<<d)<n)++d;require(d>0&&d<=20&&(std::size_t(1)<<d)==n,"Shapley game needs 2^d values, 1<=d<=20");finite(game);Vec fact(d+1,1),out(d,0);for(std::size_t i=1;i<=d;++i)fact[i]=fact[i-1]*i;for(std::size_t k=0;k<d;++k)for(std::size_t s=0;s<n;++s)if(!(s&(std::size_t(1)<<k))){std::size_t z=s,size=0;while(z){size+=z&1;z>>=1;}out[k]+=fact[size]*fact[d-size-1]/fact[d]*(game[s|(std::size_t(1)<<k)]-game[s]);}return out;}
inline Vec contrasts(const Vec& cells){require(cells.size()==4,"Cell order must be 00,01,10,11");double d=cells[3]-cells[0],cm=.5*(cells[2]-cells[0]+cells[3]-cells[1]);return {d,cm,d-cm,cells[3]-cells[2]-cells[1]+cells[0],2*cm-d};}
inline double pr_auc(const SignedMeasure& x){check(x);auto o=ordering(x.scores);double A=sum(x.case_mass),tp=0,fp=0,area=0;for(std::size_t end=o.size();end>0;){std::size_t start=end-1;while(start>0&&x.scores[o[start-1]]==x.scores[o[end-1]])--start;double da=0,db=0;for(auto j=start;j<end;++j){da+=x.case_mass[o[j]];db+=x.control_mass[o[j]];}require(da>=-1e-12&&db>=-1e-12,"PR-AUC requires nonnegative grouped masses; signed laws can be inadmissible");tp+=da;fp+=db;if(tp+fp>0)area+=da/A*tp/(tp+fp);else require(std::abs(da)<1e-12&&std::abs(db)<1e-12,"Undefined precision");end=start;}return area;}
inline double partial_auc(const SignedMeasure& x,double max_fpr){check(x);require(max_fpr>0&&max_fpr<=1,"max_fpr must be in (0,1]");auto o=ordering(x.scores);double A=sum(x.case_mass),B=sum(x.control_mass),tp=0,fp=0,area=0;for(std::size_t end=o.size();end>0&&fp<max_fpr;){std::size_t start=end-1;while(start>0&&x.scores[o[start-1]]==x.scores[o[end-1]])--start;double da=0,db=0;for(auto j=start;j<end;++j){da+=x.case_mass[o[j]]/A;db+=x.control_mass[o[j]]/B;}require(da>=-1e-12&&db>=-1e-12,"Partial AUC requires nondecreasing ROC masses");if(db>0){double dx=std::min(db,max_fpr-fp);area+=dx*(tp+.5*da*dx/db);}tp+=da;fp+=db;end=start;}return area;}
struct ProjectionResult {Vec cases,controls,lambda;bool converged;int iterations;double max_moment_error;std::vector<int> independent_columns;std::string status;};
inline ProjectionResult project_nonnegative_kl(const Vec& P,const Vec& base,const Vec& phi,const Vec& target,int max_iter=200,double tol=1e-10){
 const std::size_t n=P.size(),q=target.size();require(n>0&&q>0&&base.size()==n&&phi.size()==n*q,"Projection dimensions mismatch");finite(P);finite(base);finite(phi);finite(target);require(sum(P)>0&&max_iter>0&&tol>0,"Invalid projection controls");for(std::size_t i=0;i<n;++i){require(P[i]>=0,"Negative covariate mass cannot be silently clipped");require(base[i]>0&&base[i]<1,"Baseline risk must be interior");}
 std::vector<int> selected;std::vector<Vec> orth;Vec scales;
 for(std::size_t j=0;j<q;++j){Vec z(n);double norm=0;for(std::size_t i=0;i<n;++i){z[i]=std::sqrt(P[i])*phi[i*q+j];norm+=z[i]*z[i];}double original=std::sqrt(norm);for(int pass=0;pass<2;++pass)for(auto& u:orth){double v=0;for(std::size_t i=0;i<n;++i)v+=z[i]*u[i];for(std::size_t i=0;i<n;++i)z[i]-=v*u[i];}norm=0;for(auto v:z)norm+=v*v;norm=std::sqrt(norm);if(norm>1e-10*std::max(1.0,original)){for(auto& v:z)v/=norm;orth.push_back(z);selected.push_back(static_cast<int>(j));scales.push_back(original);}}
 require(!selected.empty(),"Projection basis has zero rank");const std::size_t r=selected.size();Vec X(n*r),tau(r),offset(n),lambda(r,0),A(n),B(n);for(std::size_t j=0;j<r;++j){tau[j]=target[selected[j]]/scales[j];for(std::size_t i=0;i<n;++i)X[i*r+j]=phi[i*q+selected[j]]/scales[j];}for(std::size_t i=0;i<n;++i)offset[i]=std::log(base[i]/(1-base[i]));
 auto objective=[&](const Vec& lam){double out=0;for(std::size_t i=0;i<n;++i){double z=offset[i];for(std::size_t j=0;j<r;++j)z+=X[i*r+j]*lam[j];out+=P[i]*(std::max(z,0.0)+std::log1p(std::exp(-std::abs(z))));}for(std::size_t j=0;j<r;++j)out-=tau[j]*lam[j];return out;};
 double error=std::numeric_limits<double>::infinity();int iteration=0;bool converged=false;std::string status="iteration_limit";
 for(;iteration<max_iter;++iteration){Vec g(r,0),H(r*r,0);for(std::size_t i=0;i<n;++i){double z=offset[i];for(std::size_t j=0;j<r;++j)z+=X[i*r+j]*lambda[j];double pr=expit(z);A[i]=P[i]*pr;B[i]=P[i]-A[i];for(std::size_t j=0;j<r;++j){g[j]+=A[i]*X[i*r+j];for(std::size_t k=0;k<r;++k)H[j*r+k]+=P[i]*pr*(1-pr)*X[i*r+j]*X[i*r+k];}}error=0;for(std::size_t j=0;j<q;++j){double v=-target[j];for(std::size_t i=0;i<n;++i)v+=A[i]*phi[i*q+j];error=std::max(error,std::abs(v));}if(error<=tol){converged=true;status="moment_matched";break;}for(std::size_t j=0;j<r;++j)g[j]-=tau[j];Vec step;try{step=solve(H,g);}catch(const std::exception&){status="singular_dual_or_boundary";break;}double rate=1,old=objective(lambda);Vec next(r);while(rate>1e-12){for(std::size_t j=0;j<r;++j)next[j]=lambda[j]-rate*step[j];if(objective(next)<old)break;rate/=2;}if(rate<=1e-12){status="no_certified_solution";break;}lambda=next;}
 Vec full(q,0);for(std::size_t j=0;j<r;++j)full[selected[j]]=lambda[j]/scales[j];return {A,B,full,converged,iteration,error,selected,status};
}
inline Vec three_factor(const Vec& cells){require(cells.size()==8,"Expected eight cells in lexicographic abc order");Vec game(8);for(int s=0;s<8;++s)game[s]=cells[((s&1)?4:0)+((s&2)?2:0)+((s&4)?1:0)];return shapley(game);}
} // namespace perfshift
#endif
