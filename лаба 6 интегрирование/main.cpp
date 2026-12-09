#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

#if defined(_MSC_VER) && !defined(__clang__)
#pragma execution_character_set("utf-8")
#endif

using TPF = double (*)(double);

struct resultToPrint {
    const char* name;
    double i_sum;
    double i_toch;
    int n;
};

double integrationByRectangle(TPF f, double a, double b, double eps, int& n);
double integrationByTrapezoidal(TPF f, double a, double b, double eps, int& n);
void printTabl(resultToPrint* i_prn, int countRowOfTable);

namespace {

constexpr int kFunctionCount = 4;
constexpr int kInitialPartitions = 16;
constexpr int kMaxPartitions = 1 << 20;
constexpr double kPi = 3.14159265358979323846;

enum class MenuChoice : int {
    kExit = 0,
    kRectangle = 1,
    kTrapezoidal = 2,
    kBoth = 3,
};

double Linear(double x) { return x; }
double Sine(double x) { return std::sin(22.0 * x); }
double FourthPower(double x) { return x * x * x * x; }
double Arctangent(double x) { return std::atan(x); }

double ExactLinear(double a, double b) { return (b * b - a * a) / 2.0; }
double ExactSine(double a, double b) {
    return (std::cos(22.0 * a) - std::cos(22.0 * b)) / 22.0;
}
double ExactFourthPower(double a, double b) {
    return (std::pow(b, 5) - std::pow(a, 5)) / 5.0;
}
double ExactArctangent(double a, double b) {
    const auto primitive = [](double x) {
        return x * std::atan(x) - std::log1p(x * x) / 2.0;
    };
    return primitive(b) - primitive(a);
}

double MidpointSum(TPF f, double a, double b, int n) {
    const double dx = (b - a) / n;
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        sum += f(a + (i + 0.5) * dx);
    }
    return sum * dx;
}

double TrapezoidalSum(TPF f, double a, double b, int n) {
    const double dx = (b - a) / n;
    double sum = (f(a) + f(b)) / 2.0;
    for (int i = 1; i < n; ++i) {
        sum += f(a + i * dx);
    }
    return sum * dx;
}

using SumFunction = double (*)(TPF, double, double, int);
using IntegrationFunction = double (*)(TPF, double, double, double, int&);

double Integrate(SumFunction sum, TPF f, double a, double b, double eps, int& n) {
    if (f == nullptr || !std::isfinite(a) || !std::isfinite(b) || a >= b ||
        !std::isfinite(eps) || eps <= 0.0) {
        throw std::invalid_argument("Некорректные данные для интегрирования.");
    }
    n = kInitialPartitions;
    // Sample the oscillating function at least eight times per period.
    if (f == Sine) {
        const double needed = (b - a) * 22.0 * 4.0 / kPi;
        while (n < needed && n < kMaxPartitions) {
            n *= 2;
        }
    }
    double previous = sum(f, a, b, n);
    while (n < kMaxPartitions) {
        n *= 2;
        const double current = sum(f, a, b, n);
        if (!std::isfinite(current)) {
            throw std::runtime_error("При вычислении получено неконечное число.");
        }
        if (std::abs(current - previous) / 3.0 <= eps) {
            return current;
        }
        previous = current;
    }
    throw std::runtime_error("Предел числа разбиений достигнут.");
}

bool ReadNumber(std::string_view prompt, double& value) {
    for (;;) {
        std::cout << prompt;
        std::string line;
        if (!std::getline(std::cin, line)) {
            return false;
        }
        std::istringstream input(line);
        input.imbue(std::locale::classic());
        char extra;
        if ((input >> value) && !(input >> extra) && std::isfinite(value)) {
            return true;
        }
        std::cout << "Введите конечное число (дробная часть через точку).\n";
    }
}

bool ReadChoice(int& choice) {
    double value;
    if (!ReadNumber("Выберите пункт: ", value)) {
        return false;
    }
    if (value != std::trunc(value) || value < 0 || value > 3) {
        choice = -1;
    } else {
        choice = static_cast<int>(value);
    }
    return true;
}

bool AskToContinue() {
    for (;;) {
        double choice;
        if (!ReadNumber("Продолжить работу? (1 — да, 0 — нет): ", choice)) {
            return false;
        }
        if (choice == 1.0) {
            return true;
        }
        if (choice == 0.0) {
            return false;
        }
        std::cout << "Выберите 1 или 0.\n";
    }
}

void ShowMenu() {
    std::cout << "\nЛабораторная работа 6: численное интегрирование\n"
              << "1 — метод средних прямоугольников\n"
              << "2 — метод трапеций\n"
              << "3 — оба метода\n"
              << "0 — выход\n";
}

void RunMethod(const char* methodName, IntegrationFunction integrate, double a, double b) {
    const TPF functions[kFunctionCount] = {Linear, Sine, FourthPower, Arctangent};
    const char* names[kFunctionCount] = {"x", "sin(22x)", "x^4", "atan(x)"};
    double (*const exact[kFunctionCount])(double, double) = {
        ExactLinear, ExactSine, ExactFourthPower, ExactArctangent};
    const double epsilons[5] = {0.01, 0.001, 0.0001, 0.00001, 0.000001};

    std::cout << "\n" << methodName << "; a = " << a << ", b = " << b << "\n";
    for (double eps : epsilons) {
        resultToPrint results[kFunctionCount]{};
        for (int i = 0; i < kFunctionCount; ++i) {
            results[i].name = names[i];
            results[i].i_toch = exact[i](a, b);
            results[i].i_sum = integrate(functions[i], a, b, eps, results[i].n);
        }
        std::cout << "\nТочность eps = " << std::setprecision(6) << eps << '\n';
        printTabl(results, kFunctionCount);
    }
}

void RunApplication() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif
    for (;;) {
        ShowMenu();
        int choice;
        if (!ReadChoice(choice) || choice == static_cast<int>(MenuChoice::kExit)) {
            return;
        }
        if (choice < 0) {
            std::cout << "Выберите 0, 1, 2 или 3.\n";
            continue;
        }
        double a, b;
        if (!ReadNumber("Левая граница a: ", a) ||
            !ReadNumber("Правая граница b: ", b)) {
            return;
        }
        if (a >= b) {
            std::cout << "Требуется a < b.\n";
            continue;
        }
        try {
            if (choice == static_cast<int>(MenuChoice::kRectangle) ||
                choice == static_cast<int>(MenuChoice::kBoth)) {
                RunMethod("Метод средних прямоугольников", integrationByRectangle, a, b);
            }
            if (choice == static_cast<int>(MenuChoice::kTrapezoidal) ||
                choice == static_cast<int>(MenuChoice::kBoth)) {
                RunMethod("Метод трапеций", integrationByTrapezoidal, a, b);
            }
        } catch (const std::exception& error) {
            std::cout << "Ошибка: " << error.what() << '\n';
        }
        if (!AskToContinue()) {
            return;
        }
    }
}

}  // namespace

double integrationByRectangle(TPF f, double a, double b, double eps, int& n) {
    return Integrate(MidpointSum, f, a, b, eps, n);
}

double integrationByTrapezoidal(TPF f, double a, double b, double eps, int& n) {
    return Integrate(TrapezoidalSum, f, a, b, eps, n);
}

void printTabl(resultToPrint* i_prn, int countRowOfTable) {
    constexpr int w0 = 12, w1 = 18, w2 = 18, w3 = 8;
    const auto border = [] {
        std::cout << '+' << std::string(w0 + 2, '-') << '+'
                  << std::string(w1 + 2, '-') << '+'
                  << std::string(w2 + 2, '-') << '+'
                  << std::string(w3 + 2, '-') << "+\n";
    };
    border();
    std::cout << "| " << std::left << std::setw(w0) << "Function"
              << " | " << std::right << std::setw(w1) << "Integral"
              << " | " << std::setw(w2) << "IntSum"
              << " | " << std::setw(w3) << "N" << " |\n";
    border();
    for (int i = 0; i < countRowOfTable; ++i) {
        std::cout << "| " << std::left << std::setw(w0) << i_prn[i].name
                  << " | " << std::right << std::fixed << std::setprecision(10)
                  << std::setw(w1) << i_prn[i].i_toch
                  << " | " << std::setw(w2) << i_prn[i].i_sum
                  << " | " << std::setw(w3) << i_prn[i].n << " |\n";
    }
    border();
    std::cout << std::defaultfloat;
}

int main() {
    RunApplication();
}
