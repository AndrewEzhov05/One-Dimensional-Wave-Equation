#include <iostream>
#include <cmath>
#include <iomanip>
using namespace std;
 
// Необходимые параметры и математические константы.
#define pi 3.1415926535897932
#define l 10
#define T 1
#define a 1
#define k 2 // Параметр, отвечающий за изменение задачи "k".
 
// Свободный член уравнения
double f(double x, double t) {
    return 0;
}
 
// Начальное условие уравнения.
double phi(double x) {
    return k * sin((k * pi * x) / l);
}
 
double psi(double x) {
    return ((k * pi) / l) * sin((k * pi * x) / l);
}
 
// Точное решение уравнения
double uExact(double x, double t) {
    return sin((k * pi * x) / l) * (sin((k * pi * t) / l) + k * cos((k * pi * t) / l));
}
 
// Создание пустого двумерного динамического решения для хранения дальнейшего решения.
double** createArray(int n, int m) {
    double** u = new double* [n + 1];
    for (int count = 0; count < n + 1; count++)
        u[count] = new double[m + 1];
    return u;
}
 
// Освобождение выделенной памяти под массив (удаление массива).
void deleteArray(double** u, int n) {
    for (int count = 0; count <= n; count++) {
        delete[] u[count];
    }
    delete[] u;
}
 
double* doThomasAlgorithm(double* A, double* B, double* C, double* F, int n) {
    double* x = new double[n];
    double* alpha = new double[n];
    double* beta = new double[n];
 
    alpha[1] = -C[0] / B[0];
    beta[1] = F[0] / B[0];
    for (int i = 1; i < n - 1; i++) {
        alpha[i + 1] = -C[i] / (A[i] * alpha[i] + B[i]);
        beta[i + 1] = (F[i] - A[i] * beta[i]) / (A[i] * alpha[i] + B[i]);
    }
 
    x[n - 1] = (F[n - 1] - A[n - 1] * beta[n - 1]) / (A[n - 1] * alpha[n - 1] + B[n - 1]);
    for (int i = n - 2; i >= 0; i--) {
        x[i] = alpha[i + 1] * x[i + 1] + beta[i + 1];
    }
 
    delete[] alpha;
    delete[] beta;
    return x;
}
 
// Явная разностная схема для уравнения теплопроводности.
double** doDifferenceScheme(double** u, double h, double tau) {
    int n = l / h;
    int m = T / tau;
    for (int i = 1; i < n; i++) {
        u[i][0] = phi(i * h);
        u[i][1] = tau * psi(i * h) + u[i][0];
    }
 
    for (int j = 0; j <= m; j++) {
        u[0][j] = 0;
        u[n][j] = 0;
    }
 
    double* A = new double[n + 1];
    double* B = new double[n + 1];
    double* C = new double[n + 1];
    double* F = new double[n + 1];
    for (int i = 0; i <= n; i++) {
        A[i] = -pow((a * tau) / h, 2);
        B[i] = 1 + 2 * pow((a * tau) / h, 2);
        C[i] = -pow((a * tau) / h, 2);
    }
 
    double* x = 0;
    for (int j = 1; j < m; j++) {
        for (int i = 0; i <= n; i++) {
            F[i] = 2 * u[i][j] - u[i][j - 1] + pow(tau, 2) * f(i * h, j * tau);
        }
        x = doThomasAlgorithm(A, B, C, F, n + 1);
        for (int i = 1; i < n; i++) {
            u[i][j + 1] = x[i];
        }
        delete[] x;
    }
 
    delete[] A;
    delete[] B;
    delete[] C;
    delete[] F;
    return u;
}
 
// Измерение погрешности по правилу Рунге.
double doRungeRule(double** u, double** uLast, int n, int m) {
    double norm = 0;
    for (int i = 1; i < n; i++) {
        for (int j = 1; j <= m; j++) {
            if (fabs(u[i * 2][j * 2] - uLast[i][j]) > norm)
                norm = fabs(u[i * 2][j * 2] - uLast[i][j]);
        }
    }
    return norm;
}
 
int main() {
    // Вводим необходимые параметры для разностной схемы.
    cout << setprecision(16) << fixed;
    const double eps = 0.0001;
    double h = 1;
    double tau = 0.1;
    int n = l / h;
    int m = T / tau;
 
    // Заранее находим первый слой, 
    // чтобы иметь на каждой итерации цикла ниже по два соседних слоя.
    double norm = eps + 1;
    double** uLast = createArray(n, m);
    double** u = 0;
 
    uLast = doDifferenceScheme(uLast, h, tau);
    h /= 2;
    tau /= 2;
 
    // Продолжаем решать явной разностной схемой,
    // пока не достигнем заданной точности. 
    cout << "The maximum error of the Runge Rule:\n";
    while (norm > eps) {
        n = l / h;
        m = T / tau;
        u = createArray(n, m);
        u = doDifferenceScheme(u, h, tau);
        norm = doRungeRule(u, uLast, n / 2, m / 2);
        deleteArray(uLast, n / 2);
        uLast = u;
        h /= 2;
        tau /= 2;
        cout << norm << '\n'; // На каждом шаге выводим погрешность по правилу Рунге.
    }
 
    /*
    cout << setprecision(3) << fixed;
    for (int j = 0; j <= k; j++) {
        cout << '\n' << '\n' << j << '\n';
        for (int i = 0; i <= n; i++) {
            cout << u[i][j] << ' ';
        }
    }
    */
 
    // Выведем разницу полученного решения с точным. 
    double inaccuracy = 0;
    for (int i = 1; i < n; i++) {
        for (int j = 1; j <= m; j++) {
            if (fabs(u[i][j] - uExact(i * h * 2, j * tau * 2)) > inaccuracy)
                inaccuracy = fabs(u[i][j] - uExact(i * h * 2, j * tau * 2));
        }
    }
 
    cout << "The maximum error with an exact solution:\n" << inaccuracy;
 
    // Обязательное освобождения выделенной памяти.
    deleteArray(u, n);
 
    return 0;
}