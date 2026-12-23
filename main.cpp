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
static void invariants(const std::vector<double>& a,int n,long double& tr,long double& sq){tr=sq=0;for(int i=0;i<n;++i)tr+=a[size_t(i)*n+i];for(double v:a)sq+=static_cast<long double>(v)*v;}
static void residuals(const std::vector<double>& x,long double tr,long double sq){long double s=0,q=0;for(double v:x){s+=v;q+=static_cast<long double>(v)*v;}printf("Residual 1: %.6Le\nResidual 2: %.6Le\n",std::abs(tr-s),std::abs(sq-q));}
int main(int argc,char** argv){try{
    int n,m,k,threads=1;char* end; if(argc<5||argc>7||!integer(argv[1],n)||!integer(argv[2],m)||!integer(argv[4],k)||n<1||m<1||k>4||(argc!=(k==0?6:5)&&argc!=(k==0?7:6))){fprintf(stderr,"Usage: %s n m eps k [filename] [threads]\n",argv[0]);return 1;}
    if(argc==(k==0?7:6)&&(!integer(argv[argc-1],threads)||threads<1)){fprintf(stderr,"Invalid threads\n");return 1;}
    errno=0;double eps=strtod(argv[3],&end);if(errno||end==argv[3]||*end||!std::isfinite(eps)||eps<=0){fprintf(stderr,"Invalid eps\n");return 1;}
    std::vector<double>a,x;std::string error;if(!(k?generate_matrix(n,k,a,error):read_matrix(argv[5],n,a,error))){fprintf(stderr,"%s\n",error.c_str());return 1;}
    puts("Matrix:");print_matrix(a.data(),n,n,m);long double tr,sq;invariants(a,n,tr,sq);
    double start=now();bool ok=jacobi_max_pivot(n,a,x,eps,threads,error);double elapsed=now()-start;
    if(!ok){fprintf(stderr,"%s\n",error.c_str());return 2;}std::sort(x.rbegin(),x.rend());puts("Eigenvalues:");print_matrix(x.data(),1,n,m);residuals(x,tr,sq);printf("Time: %.6f s\n",elapsed);return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
