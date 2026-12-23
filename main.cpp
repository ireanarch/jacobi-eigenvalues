#include <pthread.h>
#include "matrix.h"
#include "jacobi.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cerrno>
#include <climits>
#include <exception>
#include <chrono>
static double now(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}
static bool integer(const char* s,int& x){char* e;errno=0;long v=strtol(s,&e,10);if(errno||e==s||*e||v<0||v>INT_MAX)return false;x=int(v);return true;}
static void print_matrix(const double* a,int l,int n,int m){for(int i=0;i<std::min(l,m);++i){for(int j=0;j<std::min(n,m);++j)printf(" %10.3e",a[size_t(i)*n+j]);puts("");}}
struct SumTask { const double* a; int rows, cols, id, threads; bool matrix; long double sum=0, squares=0; };
static void* sum_worker(void* raw) {
    auto& t=*static_cast<SumTask*>(raw);
    for(int i=t.id;i<t.rows;i+=t.threads) {
        if(t.matrix) t.sum+=t.a[size_t(i)*t.cols+i];
        for(int j=0;j<t.cols;++j) {
            long double v=t.a[size_t(i)*t.cols+j];
            if(!t.matrix) t.sum+=v;
            t.squares+=v*v;
        }
    }
    return nullptr;
}
static void sums(const double* a,int rows,int cols,bool matrix,int threads,long double& sum,long double& squares) {
    threads=std::min(rows,threads);
    std::vector<SumTask> tasks(threads);
    std::vector<pthread_t> ids(threads);
    std::vector<unsigned char> started(threads,0);
    for(int r=0;r<threads;++r) tasks[r]={a,rows,cols,r,threads,matrix,0,0};
    for(auto& t:tasks) t.matrix=matrix;
    for(int r=1;r<threads;++r) {
        if(pthread_create(&ids[r],nullptr,sum_worker,&tasks[r])==0) started[r]=1;
        else sum_worker(&tasks[r]);
    }
    sum_worker(&tasks[0]);
    for(int r=1;r<threads;++r) if(started[r]) pthread_join(ids[r],nullptr);
    sum=squares=0;
    for(const auto& t:tasks){sum+=t.sum;squares+=t.squares;}
}
static void residuals(long double tr,long double sq,long double sum,long double squares,long double& r1,long double& r2){r1=std::abs(tr-sum);r2=std::abs(sq-squares);}
int main(int argc,char** argv){
    const double total_start=now();
    try{
    int n,m,k,threads=1;char* end; if(argc<5||argc>7||!integer(argv[1],n)||!integer(argv[2],m)||!integer(argv[4],k)||n<1||m<1||k>4||(argc!=(k==0?6:5)&&argc!=(k==0?7:6))){fprintf(stderr,"Usage: %s n m eps k [filename] [threads]\n",argv[0]);return 1;}
    if(argc==(k==0?7:6)&&(!integer(argv[argc-1],threads)||threads<1)){fprintf(stderr,"Invalid threads\n");return 1;}
    errno=0;double eps=strtod(argv[3],&end);if(errno||end==argv[3]||*end||!std::isfinite(eps)||eps<=0){fprintf(stderr,"Invalid eps\n");return 1;}
    std::vector<double>a,x;std::string error;if(!(k?generate_matrix(n,k,a,error):read_matrix(argv[5],n,a,error))){fprintf(stderr,"%s\n",error.c_str());return 1;}
    puts("Matrix:");print_matrix(a.data(),n,n,m);long double tr,sq; double inv_start=now(); sums(a.data(),n,n,true,threads,tr,sq); double inv_time=now()-inv_start;
    double start=now();bool ok=jacobi_max_pivot(n,a,x,eps,threads,error);double elapsed=now()-start;
    if(!ok){fprintf(stderr,"%s\n",error.c_str());return 2;}std::sort(x.rbegin(),x.rend());puts("Eigenvalues:");print_matrix(x.data(),1,n,m);double res_start=now(); long double sum,squares; sums(x.data(),n,1,false,threads,sum,squares); long double r1,r2; residuals(tr,sq,sum,squares,r1,r2); double res_time=now()-res_start;
    printf("Residual 1: %.6Le\nResidual 2: %.6Le\n",r1,r2);
    printf("Time: %.6f s\nResidual time: %.6f s\n",elapsed,inv_time+res_time);
    fflush(stdout);
    const double total_time=now()-total_start;
    printf("Total time: %.6f s\n",total_time);
    return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
