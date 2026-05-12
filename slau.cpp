#include <iostream>
#include "slau.h"
#include <vector>
#include <cmath>
#include <algorithm>
#include <algorithm>
using namespace std;

vector<double> gaussNoPivot(const vector<vector<double>>& A, const vector<double>& b){
    int n = A.size();
    // Создаем копии, чтобы не менять оригинал
    vector<vector<double>> M = A;
    vector<double> B = b;
    
    // Прямой ход
    for (int k = 0; k < n; k++){
        // Проверка диагонального элемента на ноль
        if (fabs(M[k][k]) < 1e-12){
            cout << "Error: zero pivot" << endl;
            return {};
        }
        for (int i = k+1; i < n; i++){
            double factor = M[i][k] / M[k][k];
            for (int j = k; j < n; j++){
                M[i][j] -= factor * M[k][j];
            }
            B[i] -= factor * B[k];
        }
    }
    
    // Обратный ход
    vector<double> x(n);
    for (int i = n-1; i >= 0; i--){
        x[i] = B[i];
        for (int j = i+1; j < n; j++){
            x[i] -= M[i][j] * x[j];
        }
        x[i] /= M[i][i];
    }
    return x;
}

vector<double> gaussWithPivot(const vector<vector<double>>& A, const vector<double>& b){

    vector<vector<double>> M = A;
    vector<double> B = b;
    int n = A.size();

    for (int k = 0; k < n; k++){
        int maxrow = k;

        for (int i = k; i < n; i++){
            if (fabs(M[i][k]) > fabs(M[maxrow][k])){
                maxrow = i;
            }


        }

        if (maxrow != k){
            swap(M[k], M[maxrow]);
            swap(B[k], B[maxrow]);
        }
    }


    return gaussNoPivot(M, B);
}

void luDecomposition(const vector<vector<double>>& A, 
                     vector<vector<double>>& L, 
                     vector<vector<double>>& U){
    int n = A.size();
    
    L.assign(n, vector<double>(n, 0.0));
    U.assign(n, vector<double>(n, 0.0));
    
    for (int k = 0; k < n; k++) {
        for (int j = k; j < n; j++) {
            U[k][j] = A[k][j];
            for (int p = 0; p < k; p++) {
                U[k][j] -= L[k][p] * U[p][j];
            }
        }
        
        for (int i = k + 1; i < n; i++) {
            L[i][k] = A[i][k];
            for (int p = 0; p < k; p++) {
                L[i][k] -= L[i][p] * U[p][k];
            }
            L[i][k] /= U[k][k];
        }
        
        L[k][k] = 1.0;
    }
}

vector<double> forwardSubstitution(const vector<vector<double>>& L, const vector<double>& b) {
    int n = L.size();
    vector<double> y(n);
    
    for (int i = 0; i < n; i++) {
        y[i] = b[i];
        for (int j = 0; j < i; j++) {
            y[i] -= L[i][j] * y[j];
        }
    }
    
    return y;
}

vector<double> backwardSubstitution(const vector<vector<double>>& U, const vector<double>& y) {
    int n = U.size();
    vector<double> x(n);
    
    for (int i = n - 1; i >= 0; i--) {
        x[i] = y[i];
        for (int j = i + 1; j < n; j++) {
            x[i] -= U[i][j] * x[j];
        }
        x[i] /= U[i][i];
    }
    
    return x;
}

vector<double> solveLU(const vector<vector<double>>& A, const vector<double>& b) {
    vector<vector<double>> L, U;
    luDecomposition(A, L, U);
    
    vector<double> y = forwardSubstitution(L, b);
    return backwardSubstitution(U, y);
}