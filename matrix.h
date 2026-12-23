#pragma once
#include <vector>
#include <string>
double f(int k,int n,int i,int j);
bool generate_matrix(int n,int k,std::vector<double>& a,std::string& error);
bool read_matrix(const std::string& filename,int n,std::vector<double>& a,std::string& error);
