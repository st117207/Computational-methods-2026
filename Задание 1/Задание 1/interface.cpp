#include <iostream>
#include <iomanip>
#include <limits>
#include <vector>
#include <string>


struct MethodResult {
    double root;
    int iterations;
    double error;
    double residual;
    std::vector<double> approximations;
};


std::vector<std::pair<double, double>> separateRoots(double A, double B, int N);
MethodResult bisectionMethod(double a, double b, double eps);
MethodResult newtonMethod(double a, double b, double eps);
MethodResult modifiedNewtonMethod(double a, double b, double eps);
MethodResult secantMethod(double a, double b, double eps);
struct Material {
    std::string name;
    double density;
};
const std::vector<Material> materials = {
    {"Пробка", 0.25},
    {"Бамбук", 0.4},
    {"Сосна (белая)", 0.5},
    {"Кедр", 0.55},
    {"Дуб", 0.7},
    {"Бук", 0.75},
    {"Красное дерево", 0.8},
    {"Тиковое дерево", 0.85},
    {"Парафин", 0.9},
    {"Полиэтилен", 0.92},
    {"Пчелиный воск", 0.95}
};
double modifiedNewtonSphere(double r, double rho, double eps);

double inputDouble(const std::string& prompt) {
    double value;
    while (true) {
        std::cout << prompt;
        std::cin >> value;

        if (std::cin.fail()) {
            std::cin.clear();
            std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
            std::cout << "Ошибка! Введите число.\n";
        }
        else {
            std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
            return value;
        }
    }
}


int inputInt(const std::string& prompt, int minValue = -1) {
    int value;
    while (true) {
        std::cout << prompt;
        std::cin >> value;

        if (std::cin.fail()) {
            std::cin.clear();
            std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
            std::cout << "Ошибка! Введите целое число.\n";
        }
        else if (minValue >= 0 && value < minValue) {
            std::cout << "Значение должно быть >= " << minValue << "\n";
        }
        else {
            std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
            return value;
        }
    }
}


void printMethodResult(const MethodResult& result, const std::string& methodName,
    double a, double b, bool isBisection = false) {
    std::cout << std::left << std::setw(25) << methodName << " | ";
    std::cout << std::right << std::setw(5) << result.iterations << " | ";
    std::cout << std::fixed << std::setprecision(16) << std::setw(16) << result.root << " | ";
    std::cout << std::scientific << std::setprecision(4) << std::setw(12) << result.error << " | ";
    std::cout << std::scientific << std::setprecision(4) << std::setw(12) << result.residual << " | ";


    if (!result.approximations.empty()) {
        if (methodName == "Секущие" && result.approximations.size() >= 2) {
            std::cout << "x0=" << result.approximations[0]
                << ", x1=" << result.approximations[1];
        }
        else {
            std::cout << "x0=" << result.approximations[0];
        }
    }
    std::cout << "\n";
}


void printAllResults(const std::vector<std::pair<double, double>>& intervals,
    int intervalNum, double eps) {
    if (intervalNum < 1 || intervalNum > intervals.size()) return;

    double a = intervals[intervalNum - 1].first;
    double b = intervals[intervalNum - 1].second;

    std::cout << "\n" << std::string(100, '=') << "\n";
    std::cout << "УТОЧНЕНИЕ КОРНЯ НА ОТРЕЗКЕ [" << a << ", " << b << "]\n";
    std::cout << "Точность eps = " << eps << "\n";
    std::cout << std::string(100, '=') << "\n";

    std::cout << std::left << std::setw(25) << "Метод" << " | "
        << std::right << std::setw(5) << "Шаги" << " | "
        << std::setw(20) << "Корень" << " | "
        << std::setw(12) << "|xk-xk-1|" << " | "
        << std::setw(12) << "Невязка" << " | "
        << "Нач. приближения\n";
    std::cout << std::string(100, '-') << "\n";

    MethodResult res1 = bisectionMethod(a, b, eps);
    printMethodResult(res1, "Бисекция", a, b, true);

    MethodResult res2 = newtonMethod(a, b, eps);
    printMethodResult(res2, "Ньютон", a, b);

    MethodResult res3 = modifiedNewtonMethod(a, b, eps);
    printMethodResult(res3, "Модиф. Ньютон", a, b);

    MethodResult res4 = secantMethod(a, b, eps);
    printMethodResult(res4, "Секущие", a, b);

    std::cout << std::string(100, '-') << "\n";
}

void sphereProblem() {
    std::cout << "\n--- ЗАДАЧА О ПОГРУЖЕНИИ ШАРА ---\n";
    std::cout << "Метод: модифицированный метод Ньютона\n\n";

    double r = 0;
    while (r <= 0)
    {
        r = inputDouble("Введите радиус шара в метрах: ");
        if(r<=0)
            std::cout << "Радиус должен быть положительеым числом!!" << std::endl;
    }
    double eps = inputDouble("Введите точность (например, 1e-6): ");

    std::cout << "\n";
    std::cout << "Радиус шара: " << r << " м\n";
    std::cout << "Точность: " << eps << "\n";
    std::cout << "\n";

  
    std::cout << std::string(100, '=') << "\n";
    std::cout << std::left << std::setw(25) << "Материал"
        << std::right << std::setw(15) << "Плотность"
        << std::setw(20) << "Глубина d (м)"
        << std::setw(15) << "d/(2r)"
        << std::setw(15) << "Итерации" << "\n";
    std::cout << std::string(100, '=') << "\n";

    for (const auto& mat : materials) {
        double d = modifiedNewtonSphere(r, mat.density, eps);

        if (d < 0) {
            std::cout << std::left << std::setw(25) << mat.name
                << std::right << std::setw(15) << mat.density
                << std::setw(35) << "ОШИБКА: решение не найдено" << "\n";
        }
        else {
            double ratio = d / (2.0 * r);  

 
            std::cout << std::left << std::setw(25) << mat.name
                << std::right << std::fixed << std::setprecision(3)
                << std::setw(3) << mat.density
                << std::setw(20) << std::setprecision(3) << d
                << std::setw(15) << std::setprecision(4) << ratio
                << std::setw(15) << "---" << "\n";
        }
    }

    std::cout << std::string(100, '=') << "\n";
}


void testTask() {
    std::cout << "\n--- ТЕСТОВАЯ ЗАДАЧА ---\n";
    std::cout << "Функция: f(x) = 2^(-x) - sin(x)\n";

    double A = inputDouble("Введите левую границу A: ");
    double B = inputDouble("Введите правую границу B: ");

    if (A >= B) {
        std::cout << "Ошибка: A должно быть меньше B\n";
        return;
    }

    std::vector<std::pair<double, double>> intervals;
    bool separationComplete = false;

    while (!separationComplete) {
        int N = inputInt("Введите число разбиений N (>=2): ", 2);
        intervals = separateRoots(A, B, N);

        if (intervals.empty()) {
            std::cout << "Корней не найдено.\n";
            std::cout << "\n1 - изменить N и повторить отделение\n";
            std::cout << "2 - вернуться в меню\n";

            int choice;
            while (true) {
                choice = inputInt("Ваш выбор: ", 1);
                if (choice == 1 || choice == 2) {
                    break;
                }
                std::cout << "Ошибка! Введите 1 или 2.\n";
            }

            if (choice == 2) return;
            continue;
        }

        std::cout << "\nНайденные отрезки:\n";
        for (size_t i = 0; i < intervals.size(); i++) {
            std::cout << "  " << i + 1 << ": [" << intervals[i].first
                << ", " << intervals[i].second << "]\n";
        }

        std::cout << "\nХотите:\n";
        std::cout << "1 - перейти к уточнению корней\n";
        std::cout << "2 - изменить N и повторить отделение\n";

        int choice;
        while (true) {
            choice = inputInt("Ваш выбор: ", 1);
            if (choice == 1 || choice == 2) {
                break;
            }
            std::cout << "Ошибка! Введите 1 или 2.\n";
        }

        separationComplete = (choice == 1);
    }


    while (true) {
        std::cout << "\nНайденные отрезки:\n";
        for (size_t i = 0; i < intervals.size(); i++) {
            std::cout << "  " << i + 1 << ": [" << intervals[i].first
                << ", " << intervals[i].second << "]\n";
        }

        int num = inputInt("\nВведите номер отрезка (0 - выход): ");
        if (num == 0) break;

        if (num < 1 || num > intervals.size()) {
            std::cout << "Неверный номер\n";
            continue;
        }

        double eps = inputDouble("Введите точность (например, 1e-6): ");
        if (eps <= 0) {
            std::cout << "Точность должна быть > 0\n";
            continue;
        }

        printAllResults(intervals, num, eps);

        std::cout << "\n1 - уточнить другой отрезок\n";
        std::cout << "2 - вернуться в главное меню\n";
        int choice = inputInt("Выбор: ", 1);
        if (choice == 2) break;
    }
}

int main() {
    setlocale(LC_ALL, "Russian");
    setlocale(LC_NUMERIC, "C");

    while (true) {
        std::cout << "\n" << std::string(60, '=') << "\n";
        std::cout << "ЧИСЛЕННЫЕ МЕТОДЫ РЕШЕНИЯ НЕЛИНЕЙНЫХ УРАВНЕНИЙ\n";
        std::cout << std::string(60, '=') << "\n\n";

        std::cout << "1. Тестовая задача\n";
        std::cout << "2. Задача о погружении шара\n";
        std::cout << "0. Выход\n";

        int choice = inputInt("Ваш выбор: ");

        switch (choice) {
        case 1: testTask(); break;
        case 2: sphereProblem(); break;
        case 0:
            std::cout << "Программа завершена.\n";
            return 0;
        default:
            std::cout << "Неверный выбор\n";
        }
    }

    return 0;
}