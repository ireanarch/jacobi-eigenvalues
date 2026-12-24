#include "matrix.h"
#include <algorithm>
#include <cmath>
#include <fstream>
double f(int k,int n,int i,int j){
    switch(k){case 1:return n-std::max(i,j)+1;case 2:return i==j?2:std::abs(i-j)==1?-1:0;case 3:return j==n?i:i==n?j:i==j?1:0;case 4:return 1.0/(double(i)+j-1);default:return 0;}
}
bool generate_matrix(int n,int k,std::vector<double>& a,std::string& error){
    if(n<1||k<1||k>4){error="Invalid matrix parameters";return false;}
    a.resize(size_t(n)*n);
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)a[size_t(i)*n+j]=f(k,n,i+1,j+1);
    return true;
}
bool read_matrix(const std::string& filename,int n,std::vector<double>& a,std::string& error){
    std::ifstream in(filename);if(!in){error="Cannot open file";return false;}
    a.resize(size_t(n)*n);for(double& v:a)if(!(in>>v)||!std::isfinite(v)){error="Missing or invalid matrix element";return false;}
    in>>std::ws;if(in.bad()||!in.eof()){error="Extra or invalid data";return false;}
    for(int i=0;i<n;++i) {
        for(int j=i+1;j<n;++j) {
            if(std::abs(a[size_t(i)*n+j]-a[size_t(j)*n+i])>1e-15){error="Matrix must be symmetric";return false;}
        }
    }
    return true;
}
