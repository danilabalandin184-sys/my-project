#include <iostream>
#include <cmath>
#include <iomanip>

using namespace std;

// Глобальные переменные для уравнения x - k*cos(x) = 0
double k; 

// Функция уравнения f(x)
double f(double x) {
    return x - k * cos(x);
}

// Производная f'(x) для метода Ньютона
double df(double x) {
    return 1.0 + k * sin(x);
}

int main() {
    double eps;
    cout << "Введите коэффициент k при cos(x): ";
    cin >> k;
    
    cout << "Введите точность (например, 1e-6 или 1e-8): ";
    cin >> eps;

    cout << fixed << setprecision(8); // Формат вывода

    // ==========================================
    // 1. МЕТОД ПОЛОВИННОГО ДЕЛЕНИЯ (БИСЕКЦИИ)
    // ==========================================
    cout << "\n--- 1. Метод половинного деления ---\n";
    double a, b;
    cout << "Введите начальный интервал [a, b] (a < b): ";
    cin >> a >> b;

    if (f(a) * f(b) > 0) {
        cout << "Ошибка: на концах интервала функция имеет одинаковые знаки. Корня может не быть.\n";
    } else {
        int N_bisect = 0;
        double c;
        while ((b - a) > eps) {
            c = (a + b) / 2.0;
            if (f(c) == 0.0) break; // Точное попадание
            
            if (f(a) * f(c) < 0) {
                b = c;
            } else {
                a = c;
            }
            N_bisect++;
        }
        cout << "Корень: x = " << (a + b) / 2.0 << "\n";
        cout << "Количество итераций N = " << N_bisect << "\n";
    }


    // ==========================================
    // 2. МЕТОД НЬЮТОНА (КАСАТЕЛЬНЫХ)
    // ==========================================
    cout << "\n--- 2. Метод Ньютона ---\n";
    double x_newton;
    cout << "Введите начальное приближение x0: ";
    cin >> x_newton;

    int N_newton = 0;
    double x_next;
    while (true) {
        x_next = x_newton - f(x_newton) / df(x_newton);
        N_newton++;
        
        if (abs(x_next - x_newton) <= eps) {
            break;
        }
        x_newton = x_next;
        
        if (N_newton > 1000) {
            cout << "Превышено число итераций (возможно, не сходится).\n";
            break;
        }
    }
    cout << "Корень: x = " << x_next << "\n";
    cout << "Количество итераций N = " << N_newton << "\n";


    // ==========================================
    // 3. МЕТОД ПРОСТОЙ ИТЕРАЦИИ
    // ==========================================
    cout << "\n--- 3. Метод простых итераций ---\n";
    // Приводим уравнение x = k*cos(x) к виду x = g(x).
    // Для сходимости |g'(x)| < 1. В окрестности корня (около 1) 
    // g(x) = k*cos(x) подходит, если |k*sin(x)| < 1.
    double x_iter;
    cout << "Введите начальное приближение x0: ";
    cin >> x_iter;

    int N_iter = 0;
    double x_iter_next;
    while (true) {
        x_iter_next = k * cos(x_iter); // Итерационная функция
        N_iter++;
        
        if (abs(x_iter_next - x_iter) <= eps) {
            break;
        }
        x_iter = x_iter_next;
        
        if (N_iter > 1000) {
            cout << "Превышено число итераций (возможно, не сходится). Попробуйте другое x0.\n";
            break;
        }
    }
    cout << "Корень: x = " << x_iter_next << "\n";
    cout << "Количество итераций N = " << N_iter << "\n";

    return 0;
}
