#include "utils.h"
#include <iostream>
#include <random>
#include <cmath>

using namespace std;

vector<vector<double>> generateRandomMatrix(int n, unsigned int seed) {
    mt19937 rng(seed);
    uniform_real_distribution<double> dist(-1.0, 1.0);
    
    vector<vector<double>> A(n, vector<double>(n));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A[i][j] = dist(rng);
        }
    }
    return A;
}

vector<double> generateRandomRHS(int n, unsigned int seed) {
    mt19937 rng(seed + 1000);
    uniform_real_distribution<double> dist(-1.0, 1.0);
    
    vector<double> b(n);
    for (int i = 0; i < n; i++) {
        b[i] = dist(rng);
    }
    return b;
}

vector<vector<double>> hilbertMatrix(int n) {
    vector<vector<double>> H(n, vector<double>(n));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            H[i][j] = 1.0 / (i + j + 1);
        }
    }
    return H;
}

double vectorNorm(const vector<double>& v) {
    double sum = 0.0;
    for (double val : v) {
        sum += val * val;
    }
    return sqrt(sum);
}

double computeResidual(const vector<vector<double>>& A, const vector<double>& b, const vector<double>& x) {
    int n = A.size();
    vector<double> Ax(n, 0.0);
    
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            Ax[i] += A[i][j] * x[j];
        }
    }
    
    vector<double> residual(n);
    for (int i = 0; i < n; i++) {
        residual[i] = b[i] - Ax[i];
    }
    
    return vectorNorm(residual);
}

void printMatrix(const vector<vector<double>>& A) {
    for (const auto& row : A) {
        for (double val : row) {
            cout << val << " ";
        }
        cout << endl;
    }
}

void printVector(const vector<double>& v) {
    cout << "[";
    for (size_t i = 0; i < v.size(); i++) {
        cout << v[i];
        if (i < v.size() - 1) cout << ", ";
    }
    cout << "]" << endl;
}