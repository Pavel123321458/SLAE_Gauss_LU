#ifndef UTILS_H
#define UTILS_H

#include <vector>

// Генерация случайной матрицы
std::vector<std::vector<double>> generateRandomMatrix(int n, unsigned int seed = 42);

// Генерация случайной правой части
std::vector<double> generateRandomRHS(int n, unsigned int seed = 42);

// Матрица Гильберта
std::vector<std::vector<double>> hilbertMatrix(int n);

// Вычисление невязки
double computeResidual(const std::vector<std::vector<double>>& A, 
                       const std::vector<double>& b, 
                       const std::vector<double>& x);

// Норма вектора
double vectorNorm(const std::vector<double>& v);

// Вывод матрицы
void printMatrix(const std::vector<std::vector<double>>& A);

// Вывод вектора
void printVector(const std::vector<double>& v);

#endif