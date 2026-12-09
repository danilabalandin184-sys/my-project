#include "root_finding.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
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

namespace root_finding {
namespace {

constexpr int kMaxIterations = 10000;
constexpr int kOutputPrecision = 15;
constexpr double kZero = 0.0;
constexpr double kOne = 1.0;

enum class SolveStatus {
    kConverged,
    kIterationLimit,
    kInvalidInterval,
    kSmallDerivative,
    kNonFinite,
    kStagnation,
};

struct SolveResult {
    double root;
    double residual;
    int iterations;
    SolveStatus status;

    constexpr SolveResult(double root_value, double residual_value, int iteration_count, SolveStatus solve_status)
        : root(root_value), residual(residual_value), iterations(iteration_count), status(solve_status) {}
};

[[nodiscard]] double Function(double x, double coefficient) {
    return x - coefficient * std::cos(x);
}

[[nodiscard]] double Derivative(double x, double coefficient) {
    return kOne + coefficient * std::sin(x);
}

[[nodiscard]] bool HaveOppositeSigns(double left, double right) {
    return (left < kZero && right > kZero) || (left > kZero && right < kZero);
}

[[nodiscard]] SolveResult SolveSimpleIteration(double coefficient, double tolerance, double initial) {
    const double initial_residual = std::abs(Function(initial, coefficient));
    if (!std::isfinite(initial_residual)) {
        return {initial, initial_residual, 0, SolveStatus::kNonFinite};
    }
    if (initial_residual <= tolerance) {
        return {initial, initial_residual, 0, SolveStatus::kConverged};
    }

    double current = initial;
    for (int iteration = 1; iteration <= kMaxIterations; ++iteration) {
        const double next = coefficient * std::cos(current);
        const double residual = std::abs(Function(next, coefficient));
        if (!std::isfinite(next) || !std::isfinite(residual)) {
            return {current, residual, iteration, SolveStatus::kNonFinite};
        }
        if (std::abs(next - current) <= tolerance && residual <= tolerance) {
            return {next, residual, iteration, SolveStatus::kConverged};
        }
        if (next == current) {
            return {next, residual, iteration, SolveStatus::kStagnation};
        }
        current = next;
    }

    return {current, std::abs(Function(current, coefficient)), kMaxIterations, SolveStatus::kIterationLimit};
}

[[nodiscard]] SolveResult SolveBisection(double coefficient, double tolerance, double left, double right) {
    if (left >= right) {
        return {left, kZero, 0, SolveStatus::kInvalidInterval};
    }

    double left_value = Function(left, coefficient);
    const double right_value = Function(right, coefficient);
    if (!std::isfinite(left_value) || !std::isfinite(right_value)) {
        return {left, left_value, 0, SolveStatus::kNonFinite};
    }
    if (left_value == kZero) {
        return {left, kZero, 0, SolveStatus::kConverged};
    }
    if (right_value == kZero) {
        return {right, kZero, 0, SolveStatus::kConverged};
    }
    if (!HaveOppositeSigns(left_value, right_value)) {
        return {left, std::abs(left_value), 0, SolveStatus::kInvalidInterval};
    }

    for (int iteration = 1; iteration <= kMaxIterations; ++iteration) {
        const double middle = std::midpoint(left, right);
        const double middle_value = Function(middle, coefficient);
        const double residual = std::abs(middle_value);
        if (!std::isfinite(residual)) {
            return {middle, residual, iteration, SolveStatus::kNonFinite};
        }
        if (middle_value == kZero || std::max(std::abs(middle - left), std::abs(right - middle)) <= tolerance) {
            return {middle, residual, iteration, SolveStatus::kConverged};
        }
        if (middle == left || middle == right) {
            return {middle, residual, iteration, SolveStatus::kStagnation};
        }

        if (HaveOppositeSigns(left_value, middle_value)) {
            right = middle;
        } else {
            left = middle;
            left_value = middle_value;
        }
    }

    const double middle = std::midpoint(left, right);
    return {middle, std::abs(Function(middle, coefficient)), kMaxIterations, SolveStatus::kIterationLimit};
}

[[nodiscard]] SolveResult SolveNewton(double coefficient, double tolerance, double initial) {
    const double initial_residual = std::abs(Function(initial, coefficient));
    if (!std::isfinite(initial_residual)) {
        return {initial, initial_residual, 0, SolveStatus::kNonFinite};
    }
    if (initial_residual <= tolerance) {
        return {initial, initial_residual, 0, SolveStatus::kConverged};
    }

    double current = initial;
    for (int iteration = 1; iteration <= kMaxIterations; ++iteration) {
        const double derivative = Derivative(current, coefficient);
        const double derivative_limit = std::numeric_limits<double>::epsilon() * (kOne + std::abs(coefficient));
        if (!std::isfinite(derivative)) {
            return {current, std::abs(Function(current, coefficient)), iteration, SolveStatus::kNonFinite};
        }
        if (std::abs(derivative) <= derivative_limit) {
            return {current, std::abs(Function(current, coefficient)), iteration, SolveStatus::kSmallDerivative};
        }

        const double next = current - Function(current, coefficient) / derivative;
        if (!std::isfinite(next)) {
            return {current, std::abs(Function(current, coefficient)), iteration, SolveStatus::kNonFinite};
        }
        const double residual = std::abs(Function(next, coefficient));
        if (!std::isfinite(residual)) {
            return {next, residual, iteration, SolveStatus::kNonFinite};
        }
        if (std::abs(next - current) <= tolerance && residual <= tolerance) {
            return {next, residual, iteration, SolveStatus::kConverged};
        }
        if (next == current) {
            return {next, residual, iteration, SolveStatus::kStagnation};
        }
        current = next;
    }

    return {current, std::abs(Function(current, coefficient)), kMaxIterations, SolveStatus::kIterationLimit};
}

[[nodiscard]] std::optional<double> ReadFiniteDouble(std::string_view prompt) {
    while (true) {
        std::cout << prompt;
        double value{};
        if (std::cin >> value) {
            if (std::isfinite(value)) {
                return value;
            }
        } else if (std::cin.eof()) {
            return std::nullopt;
        }
        std::cin.clear();
        std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
        std::cout << "Введите конечное число.\n";
    }
}

[[nodiscard]] std::optional<double> ReadTolerance() {
    while (true) {
        const std::optional<double> tolerance = ReadFiniteDouble("Точность epsilon (> 0): ");
        if (!tolerance.has_value()) {
            return std::nullopt;
        }
        if (*tolerance > kZero) {
            return tolerance;
        }
        std::cout << "Точность должна быть положительной.\n";
    }
}

[[nodiscard]] std::optional<int> ReadInteger(std::string_view prompt) {
    while (true) {
        std::cout << prompt;
        int value{};
        if (std::cin >> value) {
            return value;
        }
        if (std::cin.eof()) {
            return std::nullopt;
        }
        std::cin.clear();
        std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
        std::cout << "Введите целое число.\n";
    }
}

void PrintResult(std::string_view name, const SolveResult& result) {
    std::cout << name << '\n';
    switch (result.status) {
        case SolveStatus::kConverged:
            std::cout << "Корень: " << std::setprecision(kOutputPrecision) << result.root << '\n';
            std::cout << "Невязка |f(x)|: " << result.residual << '\n';
            break;
        case SolveStatus::kIterationLimit:
            std::cout << "Предел итераций достигнут; метод не сошёлся.\n";
            break;
        case SolveStatus::kInvalidInterval:
            std::cout << "На концах интервала нет разных знаков функции или границы заданы неверно.\n";
            break;
        case SolveStatus::kSmallDerivative:
            std::cout << "Производная близка к нулю; метод Ньютона остановлен.\n";
            break;
        case SolveStatus::kNonFinite:
            std::cout << "Вычисления привели к неконечному значению.\n";
            break;
        case SolveStatus::kStagnation:
            std::cout << "Точность машинных чисел не позволяет продолжить вычисления.\n";
            break;
    }
    std::cout << "Число итераций N: " << result.iterations << "\n\n";
}

[[nodiscard]] bool AskToContinue() {
    while (true) {
        const std::optional<int> choice = ReadInteger("Продолжить работу? (1 - да, 0 - нет): ");
        if (!choice.has_value()) {
            return false;
        }
        switch (static_cast<ContinueChoice>(*choice)) {
            case ContinueChoice::kYes:
                return true;
            case ContinueChoice::kNo:
                return false;
            default:
                std::cout << "Выберите 1 или 0.\n";
                break;
        }
    }
}

}  // namespace

void ShowMenu() {
    std::cout << "\nПоиск корней уравнения x - a*cos(x) = 0\n"
              << "1 - Метод простой итерации\n"
              << "2 - Метод половинного деления\n"
              << "3 - Метод Ньютона\n";
}

void RunSimpleIteration() {
    const std::optional<double> coefficient = ReadFiniteDouble("Коэффициент a: ");
    if (!coefficient.has_value()) {
        return;
    }
    const std::optional<double> tolerance = ReadTolerance();
    if (!tolerance.has_value()) {
        return;
    }
    const std::optional<double> initial = ReadFiniteDouble("Начальное приближение x0: ");
    if (!initial.has_value()) {
        return;
    }
    PrintResult("Метод простой итерации", SolveSimpleIteration(*coefficient, *tolerance, *initial));
}

void RunBisection() {
    const std::optional<double> coefficient = ReadFiniteDouble("Коэффициент a: ");
    if (!coefficient.has_value()) {
        return;
    }
    const std::optional<double> tolerance = ReadTolerance();
    if (!tolerance.has_value()) {
        return;
    }
    const std::optional<double> left = ReadFiniteDouble("Левая граница: ");
    if (!left.has_value()) {
        return;
    }
    const std::optional<double> right = ReadFiniteDouble("Правая граница: ");
    if (!right.has_value()) {
        return;
    }
    PrintResult("Метод половинного деления", SolveBisection(*coefficient, *tolerance, *left, *right));
}

void RunNewton() {
    const std::optional<double> coefficient = ReadFiniteDouble("Коэффициент a: ");
    if (!coefficient.has_value()) {
        return;
    }
    const std::optional<double> tolerance = ReadTolerance();
    if (!tolerance.has_value()) {
        return;
    }
    const std::optional<double> initial = ReadFiniteDouble("Начальное приближение x0: ");
    if (!initial.has_value()) {
        return;
    }
    PrintResult("Метод Ньютона", SolveNewton(*coefficient, *tolerance, *initial));
}

void RunApplication() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif

    bool continue_work = true;
    while (continue_work) {
        ShowMenu();
        const std::optional<int> choice = ReadInteger("Выберите метод: ");
        if (!choice.has_value()) {
            return;
        }
        switch (static_cast<MenuChoice>(*choice)) {
            case MenuChoice::kSimpleIteration:
                RunSimpleIteration();
                break;
            case MenuChoice::kBisection:
                RunBisection();
                break;
            case MenuChoice::kNewton:
                RunNewton();
                break;
            default:
                std::cout << "Неизвестный пункт меню.\n";
                break;
        }
        continue_work = AskToContinue();
    }
}

}  // namespace root_finding
