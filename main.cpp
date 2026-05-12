#include "slau.h"
#include "utils.h"
#include <iostream>
#include <chrono>
#include <vector>
#include <cmath>

using namespace std;
using namespace chrono;

int main() {
    cout << "=== Laboratory Work: SLAE ===\n" << endl;
    
    // ===== ТЕСТ 1: Метод Гаусса без выбора =====
    cout << "--- Test 1: Gauss method without pivot ---" << endl;
    vector<vector<double>> A1 = {{2, 1}, {1, 3}};
    vector<double> b1 = {5, 10};
    
    cout << "Matrix A:" << endl;
    printMatrix(A1);
    cout << "Vector b:" << endl;
    printVector(b1);
    
    auto x1 = gaussNoPivot(A1, b1);
    cout << "Solution x: ";
    printVector(x1);
    cout << "Residual norm: " << computeResidual(A1, b1, x1) << endl;
    cout << endl;
    
    // ===== ТЕСТ 2: Метод Гаусса с выбором =====
    cout << "--- Test 2: Gauss method with pivot ---" << endl;
    auto x2 = gaussWithPivot(A1, b1);
    cout << "Solution x: ";
    printVector(x2);
    cout << "Residual norm: " << computeResidual(A1, b1, x2) << endl;
    cout << endl;
    
    // ===== ТЕСТ 3: LU-разложение =====
    cout << "--- Test 3: LU Decomposition ---" << endl;
    vector<vector<double>> A3 = {{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}};
    vector<double> b3 = {8, -11, -3};
    
    cout << "Matrix A:" << endl;
    printMatrix(A3);
    cout << "Vector b:" << endl;
    printVector(b3);
    
    auto x3 = solveLU(A3, b3);
    cout << "Solution x (via LU): ";
    printVector(x3);
    cout << "Residual norm: " << computeResidual(A3, b3, x3) << endl;
    cout << endl;
    
    // ===== ТЕСТ 4: Сравнение методов на одной системе =====
    cout << "--- Test 4: Method comparison ---" << endl;
    vector<vector<double>> A4 = {{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}};
    vector<double> b4 = {8, -11, -3};
    
    auto x_gauss = gaussNoPivot(A4, b4);
    auto x_gauss_pivot = gaussWithPivot(A4, b4);
    auto x_lu = solveLU(A4, b4);
    
    cout << "Gauss without pivot: "; printVector(x_gauss);
    cout << "Gauss with pivot:    "; printVector(x_gauss_pivot);
    cout << "LU:                  "; printVector(x_lu);
    cout << endl;
    
    // ===== ЭКСПЕРИМЕНТ 4.1: Сравнение времени одной системы =====
    cout << "\n=== Experiment 4.1: Performance Comparison (Single System) ===\n" << endl;
    
    vector<int> sizes = {100, 200, 500};
    
    cout << "Size\tGauss NoPivot\tGauss WithPivot\tLU Decomp\tLU Solve" << endl;
    cout << "----\t-------------\t----------------\t----------\t--------" << endl;
    
    for (int n : sizes) {
        // Генерация случайной матрицы и правой части
        auto A_exp = generateRandomMatrix(n, 42);
        auto b_exp = generateRandomRHS(n, 42);
        
        // 1. Метод Гаусса без выбора
        auto start = high_resolution_clock::now();
        auto x_no_pivot = gaussNoPivot(A_exp, b_exp);
        auto end = high_resolution_clock::now();
        double time_no_pivot = duration<double>(end - start).count();
        
        // 2. Метод Гаусса с выбором
        start = high_resolution_clock::now();
        auto x_pivot = gaussWithPivot(A_exp, b_exp);
        end = high_resolution_clock::now();
        double time_pivot = duration<double>(end - start).count();
        
        // 3. LU-разложение (только разложение)
        vector<vector<double>> L, U;
        start = high_resolution_clock::now();
        luDecomposition(A_exp, L, U);
        end = high_resolution_clock::now();
        double time_lu_decomp = duration<double>(end - start).count();
        
        // 4. LU-решение (подстановки)
        start = high_resolution_clock::now();
        auto y = forwardSubstitution(L, b_exp);
        auto x_lu_solve = backwardSubstitution(U, y);
        end = high_resolution_clock::now();
        double time_lu_solve = duration<double>(end - start).count();
        
        // Вывод результатов
        cout << n << "\t"
             << time_no_pivot << "\t\t"
             << time_pivot << "\t\t"
             << time_lu_decomp << "\t\t"
             << time_lu_solve << endl;
    }
    
    // ===== ЭКСПЕРИМЕНТ 4.2: Множественные правые части =====
    cout << "\n=== Experiment 4.2: Multiple Right-Hand Sides ===\n" << endl;
    
    int n_fixed = 500;
    vector<int> ks = {1, 10, 50, 100};
    
    cout << "Matrix size: " << n_fixed << endl;
    cout << "k\tGauss total\tLU total\tLU speedup" << endl;
    cout << "-\t-----------\t--------\t-----------" << endl;
    
    // Генерируем одну матрицу
    auto A_multi = generateRandomMatrix(n_fixed, 42);
    
    for (int k : ks) {
        // Генерируем k правых частей
        vector<vector<double>> B_multi;
        for (int i = 0; i < k; i++) {
            B_multi.push_back(generateRandomRHS(n_fixed, 42 + i));
        }
        
        // 1. Метод Гаусса с выбором (каждая система решается отдельно)
        auto start = high_resolution_clock::now();
        for (int i = 0; i < k; i++) {
            auto x_gauss = gaussWithPivot(A_multi, B_multi[i]);
        }
        auto end = high_resolution_clock::now();
        double time_gauss = duration<double>(end - start).count();
        
        // 2. LU-разложение (одно разложение + k решений)
        start = high_resolution_clock::now();
        vector<vector<double>> L, U;
        luDecomposition(A_multi, L, U);
        
        for (int i = 0; i < k; i++) {
            auto y = forwardSubstitution(L, B_multi[i]);
            auto x_lu = backwardSubstitution(U, y);
        }
        end = high_resolution_clock::now();
        double time_lu = duration<double>(end - start).count();
        
        // 3. Вычисляем ускорение
        double speedup = time_gauss / time_lu;
        
        cout << k << "\t" << time_gauss << "\t\t" << time_lu << "\t\t" << speedup << endl;
    }
    
    // ===== ЭКСПЕРИМЕНТ 4.3: Матрица Гильберта (точность) =====
    cout << "\n=== Experiment 4.3: Hilbert Matrix (Accuracy) ===\n" << endl;
    
    vector<int> hilbert_sizes = {5, 10, 15};
    
    cout << "n\tMethod\t\tRelative Error\t\tResidual Norm" << endl;
    cout << "-\t------\t\t--------------\t\t-------------" << endl;
    
    for (int n : hilbert_sizes) {
        // Строим матрицу Гильберта
        auto H = hilbertMatrix(n);
        
        // Точное решение: все единицы
        vector<double> x_exact(n, 1.0);
        
        // Вычисляем правую часть: b = H * x_exact
        vector<double> b_hilbert(n, 0.0);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                b_hilbert[i] += H[i][j] * x_exact[j];
            }
        }
        
        // Решаем методом Гаусса без выбора
        auto x_no_pivot = gaussNoPivot(H, b_hilbert);
        
        // Решаем методом Гаусса с выбором
        auto x_pivot = gaussWithPivot(H, b_hilbert);
        
        // Вычисляем относительные погрешности
        double error_no_pivot = 0.0, error_pivot = 0.0;
        double norm_x = sqrt(n);  // норма вектора из единиц
        
        for (int i = 0; i < n; i++) {
            error_no_pivot += (x_no_pivot[i] - 1.0) * (x_no_pivot[i] - 1.0);
            error_pivot += (x_pivot[i] - 1.0) * (x_pivot[i] - 1.0);
        }
        error_no_pivot = sqrt(error_no_pivot) / norm_x;
        error_pivot = sqrt(error_pivot) / norm_x;
        
        // Невязки
        double residual_no_pivot = computeResidual(H, b_hilbert, x_no_pivot);
        double residual_pivot = computeResidual(H, b_hilbert, x_pivot);
        
        cout << n << "\tNo pivot\t" << error_no_pivot << "\t\t" << residual_no_pivot << endl;
        cout << n << "\tWith pivot\t" << error_pivot << "\t\t" << residual_pivot << endl;
    }
    
    cout << "\nNote: Hilbert matrix is ill-conditioned" << endl;
    cout << "\n=== End of experiments ===\n" << endl;
    
    return 0;
}