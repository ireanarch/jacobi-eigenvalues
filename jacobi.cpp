#include "jacobi.h"
#include <pthread.h>
#include <algorithm>
#include <cmath>
#include <limits>
namespace {
struct State {
    int n, threads; double eps; std::vector<double>& a;
    std::vector<int> best;
    pthread_barrier_t barrier;
    pthread_mutex_t gate;
    bool abort=false, done=false, failed=false;
    int p=0,q=0; double c=1,s=0;
    long long count=0,limit;
    double& at(int i,int j){return a[static_cast<size_t>(i)*n+j];}
    void scan(int i){int b=-1; for(int j=0;j<n;++j) if(j!=i && (b<0 || std::abs(at(i,j))>std::abs(at(i,b)))) b=j; best[i]=b;}
};
struct Arg {State* state; int id;};
void* worker(void* raw){
    auto& arg=*static_cast<Arg*>(raw); auto& z=*arg.state;
    pthread_mutex_lock(&z.gate); bool abort=z.abort; pthread_mutex_unlock(&z.gate);
    if(abort)return nullptr;
    const int n=z.n, id=arg.id, stride=z.threads;
    for(int i=id;i<n;i+=stride)z.scan(i);
    pthread_barrier_wait(&z.barrier);
    while(true){
        if(id==0){
            double mx=0;
            for(int i=0;i<n;++i)if(z.best[i]>=0){double v=std::abs(z.at(i,z.best[i]));if(!std::isfinite(v))z.failed=true; if(v>mx){mx=v;z.p=i;z.q=z.best[i];}}
            z.done=mx<=z.eps/std::max(1,n-1);
            z.failed=z.failed||(!z.done&&z.count>=z.limit);
            if(!z.done&&!z.failed){
                int p=z.p,q=z.q; long double d=(static_cast<long double>(z.at(q,q))-z.at(p,p))/2, b=z.at(p,q);
                double t=static_cast<double>(d<=0.0L?1.L:b/(d+std::copysign(std::hypot(d,b),d)));
                z.c=1/std::hypot(1.,t);z.s=t*z.c;
                z.at(p,p)-=t*z.at(p,q);z.at(q,q)+=t*z.at(p,q);z.at(p,q)=z.at(q,p)=0;++z.count;
            }
        }
        pthread_barrier_wait(&z.barrier);
        if(z.done||z.failed)break;
        int p=z.p,q=z.q;
        for(int i=id;i<n;i+=stride)if(i!=p&&i!=q){double u=z.at(i,p),v=z.at(i,q);z.at(i,p)=z.at(p,i)=z.c*u-z.s*v;z.at(i,q)=z.at(q,i)=z.s*u+z.c*v;}
        pthread_barrier_wait(&z.barrier);
        for(int i=id;i<n;i+=stride){int b=z.best[i];if(i==p||i==q||b==p||b==q||b<0)z.scan(i);else{if(std::abs(z.at(i,p))>std::abs(z.at(i,b)))b=p;if(std::abs(z.at(i,q))>std::abs(z.at(i,b)))b=q;z.best[i]=b;}}
        pthread_barrier_wait(&z.barrier);
    }
    return nullptr;
}
}
bool jacobi_max_pivot(int n,std::vector<double>& a,std::vector<double>& x,double eps,int threads,std::string& error){
    if(n<1||a.size()!=static_cast<size_t>(n)*n||!std::isfinite(eps)||eps<=0||threads<1){error="Invalid arguments";return false;}
    threads=std::min(n,threads);
    State z{n,threads,eps,a,std::vector<int>(n,-1),{}, {},false,false,false,0,0,1,0,0, std::max(1000LL,100LL*n*n)};
    std::vector<pthread_t> ids(threads);std::vector<Arg> args(threads);
    if(pthread_mutex_init(&z.gate,nullptr)){error="Mutex initialization failed";return false;}
    if(pthread_barrier_init(&z.barrier,nullptr,threads)){pthread_mutex_destroy(&z.gate);error="Barrier initialization failed";return false;}
    pthread_mutex_lock(&z.gate);
    int created=0;
    for(;created<threads;++created){args[created]={&z,created};if(pthread_create(&ids[created],nullptr,worker,&args[created]))break;}
    z.abort=created!=threads;pthread_mutex_unlock(&z.gate);
    for(int i=0;i<created;++i)pthread_join(ids[i],nullptr);
    pthread_barrier_destroy(&z.barrier);pthread_mutex_destroy(&z.gate);
    if(z.abort||z.failed){error=z.abort?"Thread creation failed":"Rotation limit or numerical overflow";return false;}
    x.resize(n);for(int i=0;i<n;++i){x[i]=z.at(i,i);if(!std::isfinite(x[i])){error="Numerical overflow";return false;}}return true;
}
