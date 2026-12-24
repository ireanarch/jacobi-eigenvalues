#include "jacobi.h"
#include <algorithm>
#include <cmath>
#include <omp.h>
// Cache the maximum in each row. Recompute only invalidated rows.
bool jacobi_max_pivot(int n, std::vector<double>& a, std::vector<double>& x, double eps, std::string& error) {
    if(n<1 || a.size()!=size_t(n)*n || !std::isfinite(eps) || eps<=0) { error="Invalid arguments"; return false; }
    auto at=[&](int i,int j)->double& {return a[size_t(i)*n+j];};
    std::vector<int> best(n,-1);
    auto scan=[&](int i){ int b=-1; for(int j=0;j<n;++j) if(j!=i && (b<0 || std::abs(at(i,j))>std::abs(at(i,b)))) b=j; best[i]=b; };
    int p=0,q=0; double c=1,s=0,t=0; bool done=false,failed=false;
    long long count=0, limit=std::max(1000LL,100LL*n*n);
    #pragma omp parallel if(n>=64)
    {
        #pragma omp for schedule(static)
        for(int i=0;i<n;++i) scan(i);
        while(true){
            #pragma omp single
            {
                double mx=0;
                for(int i=0;i<n;++i) if(best[i]>=0 && std::abs(at(i,best[i]))>mx){mx=std::abs(at(i,best[i]));p=i;q=best[i];}
                done=mx<=eps/std::max(1,n-1);
                failed=!done && count>=limit;
                if(!done && !failed){
                    long double d=(static_cast<long double>(at(q,q))-at(p,p))/2;
                    long double b=at(p,q);
                    long double h=std::hypot(d,b);
                    t=static_cast<double>(std::abs(d)<=0.0L ? 1.L : b/(d+std::copysign(h,d)));
                    c=1/std::hypot(1.,t); s=t*c;
                    at(p,p)-=t*at(p,q); at(q,q)+=t*at(p,q); at(p,q)=at(q,p)=0;
                    ++count;
                }
            }
            if(done || failed) break;
            #pragma omp for schedule(static)
            for(int i=0;i<n;++i) if(i!=p && i!=q){double u=at(i,p),v=at(i,q);at(i,p)=at(p,i)=c*u-s*v;at(i,q)=at(q,i)=s*u+c*v;}
            #pragma omp for schedule(static)
            for(int i=0;i<n;++i){
                int b=best[i];
                if(i==p || i==q || b==p || b==q || b<0) scan(i);
                else {if(std::abs(at(i,p))>std::abs(at(i,b))) b=p; if(std::abs(at(i,q))>std::abs(at(i,b))) b=q; best[i]=b;}
            }
        }
    }
    if(failed){error="Rotation limit reached";return false;}
    x.resize(n);for(int i=0;i<n;++i){x[i]=at(i,i);if(!std::isfinite(x[i])){error="Numerical overflow";return false;}}return true;
}
