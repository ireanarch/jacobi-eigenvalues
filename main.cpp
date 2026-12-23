#include "matrix.h"
#include "jacobi.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cerrno>
#include <climits>
#include <exception>
#include <omp.h>
static bool integer(const char* s,int& x){char* e;errno=0;long v=strtol(s,&e,10);if(errno||e==s||*e||v<0||v>INT_MAX)return false;x=int(v);return true;}
static void print_matrix(const double* a,int l,int n,int m){for(int i=0;i<std::min(l,m);++i){for(int j=0;j<std::min(n,m);++j)printf(" %10.3e",a[size_t(i)*n+j]);puts("");}}
static void sums(const double* a,int rows,int cols,bool matrix,long double& sum,long double& squares) {
    long double s=0,q=0;
    #pragma omp parallel for reduction(+:s,q) schedule(static)
    for(int i=0;i<rows;++i) {
        if(matrix) s+=a[size_t(i)*cols+i];
        for(int j=0;j<cols;++j){long double v=a[size_t(i)*cols+j];if(!matrix)s+=v;q+=v*v;}
    }
    sum=s;squares=q;
}
static void residuals(long double tr,long double sq,long double sum,long double squares,long double& r1,long double& r2){r1=std::abs(tr-sum);r2=std::abs(sq-squares);}
int main(int argc,char** argv){
    const double total_start=omp_get_wtime();
    try{
    int n,m,k;char* end; if(argc<5||argc>6||!integer(argv[1],n)||!integer(argv[2],m)||!integer(argv[4],k)||n<1||m<1||k>4||argc!=(k==0?6:5)){fprintf(stderr,"Usage: %s n m eps k [filename]\n",argv[0]);return 1;}
    errno=0;double eps=strtod(argv[3],&end);if(errno||end==argv[3]||*end||!std::isfinite(eps)||eps<=0){fprintf(stderr,"Invalid eps\n");return 1;}
    std::vector<double>a,x;std::string error;if(!(k?generate_matrix(n,k,a,error):read_matrix(argv[5],n,a,error))){fprintf(stderr,"%s\n",error.c_str());return 1;}
    puts("Matrix:");print_matrix(a.data(),n,n,m);long double tr,sq; double inv_start=omp_get_wtime(); sums(a.data(),n,n,true,tr,sq); double inv_time=omp_get_wtime()-inv_start;
    double start=omp_get_wtime();bool ok=jacobi_max_pivot(n,a,x,eps,error);double elapsed=omp_get_wtime()-start;
    if(!ok){fprintf(stderr,"%s\n",error.c_str());return 2;}std::sort(x.rbegin(),x.rend());puts("Eigenvalues:");print_matrix(x.data(),1,n,m);double res_start=omp_get_wtime(); long double sum,squares; sums(x.data(),n,1,false,sum,squares); long double r1,r2; residuals(tr,sq,sum,squares,r1,r2); double res_time=omp_get_wtime()-res_start;
    printf("Residual 1: %.6Le\nResidual 2: %.6Le\n",r1,r2);
    printf("Time: %.6f s\nResidual time: %.6f s\n",elapsed,inv_time+res_time);
    fflush(stdout);
    const double total_time=omp_get_wtime()-total_start;
    printf("Total time: %.6f s\n",total_time);
    return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
