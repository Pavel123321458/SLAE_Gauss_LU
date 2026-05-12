#ifndef SLAU_H
#define SLAU_H

#include <vector>

std::vector<double> gaussNoPivot(const std::vector<std::vector<double>>& A, const std::vector<double>& b);
std::vector<double> gaussWithPivot(const std::vector<std::vector<double>>& A, const std::vector<double>& b);

void luDecomposition(const std::vector<std::vector<double>>& A, 
                     std::vector<std::vector<double>>& L, 
                     std::vector<std::vector<double>>& U);

std::vector<double> forwardSubstitution(const std::vector<std::vector<double>>& L, const std::vector<double>& b);
std::vector<double> backwardSubstitution(const std::vector<std::vector<double>>& U, const std::vector<double>& y);
std::vector<double> solveLU(const std::vector<std::vector<double>>& A, const std::vector<double>& b);

#endif