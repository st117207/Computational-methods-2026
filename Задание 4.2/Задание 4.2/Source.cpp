#include <iostream>
#include <cmath>
#include <functional>
#include <vector>
#include <iomanip>
#include <limits>

using namespace std;

double exactIntegral(const function<double(double)>& F, double a, double b) {
    return F(b) - F(a);
}


double f0(double x) {
    return -1.54;
}
double F0(double x) {
    return -1.54 * x;
}


double f1(double x) {
    return 1.25 * x - 0.9;
}
double F1(double x) {
    return 1.25 * x * x / 2.0 - 0.9 * x;
}
double f2(double x) {
    return 3.4 * x * x - 1.125 * x - 0.1;
}
double F2(double x) {
    return 3.4 * x * x * x / 3.0 - 1.125 * x * x / 2.0 - 0.1 * x;
}


double f3(double x) {
    return 12.0 * x * x * x - 4.55 * x * x - x - 3.0;
}
double F3(double x) {
    return 12.0 * x * x * x * x / 4.0 - 4.55 * x * x * x / 3.0 - x * x / 2.0 - 3.0 * x;
}
double f4(double x) {
    return sin(2.0 * x) + exp(4.0 * x) - log(x / 2.0);
}
double F4(double x) {
    return -0.5 * cos(2.0 * x) + 0.25 * exp(4.0 * x) - x * log(x / 2.0) + x;
}

double leftRectangle(const function<double(double)>& f, double a, double b) {
    return (b - a) * f(a);
}

double rightRectangle(const function<double(double)>& f, double a, double b) {
    return (b - a) * f(b);
}

double middleRectangle(const function<double(double)>& f, double a, double b) {
    return (b - a) * f((a + b) / 2.0);
}

double trapezoid(const function<double(double)>& f, double a, double b) {
    return (b - a) / 2.0 * (f(a) + f(b));
}

double simpson(const function<double(double)>& f, double a, double b) {
    return (b - a) / 6.0 * (f(a) + 4.0 * f((a + b) / 2.0) + f(b));
}


struct Result {
    string name;
    double approx;
    double absError;
    double relErrorPercent;
};


void printResults(const vector<Result>& results, double exact) {
    cout << fixed << setprecision(10);
    cout << "\nТочное значение интеграла: " << exact << "\n\n";

    cout << "+-------------------------+-----------------------+--------------------+----------------+\n";
    cout << "| Квадратурная формула    | Приближённое значение | Абс. погрешность   | Отн. погрешность % |\n";
    cout << "+-------------------------+-----------------------+--------------------+----------------+\n";

    for (const auto& res : results) {
        cout << "| " << left << setw(23) << res.name
            << "| " << right << setw(18) << fixed << setprecision(8) << res.approx
            << " | " << right << setw(18) << scientific << setprecision(4) << res.absError
            << " | " << right << setw(14) << fixed << setprecision(2) << res.relErrorPercent << " % |\n";
    }

    cout << "+-------------------------+-----------------------+--------------------+----------------+\n";
}

int chooseFunction() {
    int choice;
    cout << "\nВыберите функцию для интегрирования:\n";
    cout << "0 - f0(x) = -1.54 (многочлен степени 0)\n";
    cout << "1 - f1(x) = 1.25*x - 0.9 (многочлен степени 1)\n";
    cout << "2 - f2(x) = 3.4*x^2 - 1.125*x - 0.1 (многочлен степени 2)\n";
    cout << "3 - f3(x) = 12*x^3 - 4.55*x^2 - x - 3 (многочлен степени 3)\n";
    cout << "4 - f4(x) = sin(2x) + e^(4x) - ln(x/2)\n";
    cout << "Ваш выбор: ";
    cin >> choice;
    return choice;
}

int main() {
    setlocale(LC_ALL, "Russian");

    vector<function<double(double)>> functions = { f0, f1, f2, f3, f4 };
    vector<function<double(double)>> antiderivatives = { F0, F1, F2, F3, F4 };
    vector<string> funcNames = {
        "f0(x) = -1.54",
        "f1(x) = 1.25x - 0.9",
        "f2(x) = 3.4x^2 - 1.125x - 0.1",
        "f3(x) = 12x^3 - 4.55x^2 - x - 3",
        "f4(x) = sin(2x) + e^(4x) - ln(x/2)"
    };

    int currentChoice = -1;
    double currentA = 0, currentB = 0;
    bool firstRun = true;

    while (true) {
        if (firstRun || currentChoice == -1) {
            currentChoice = chooseFunction();
            if (currentChoice < 0 || currentChoice > 4) {
                cout << "Неверный выбор! Попробуйте снова.\n";
                continue;
            }

            cout << "Введите левую границу интегрирования a: ";
            cin >> currentA;
            cout << "Введите правую границу интегрирования b: ";
            cin >> currentB;

            if (currentA >= currentB) {
                cout << "Ошибка: a должно быть меньше b.\n";
                continue;
            }

            if (currentChoice == 4 && (currentA <= 0 || currentB <= 0)) {
                cout << "Ошибка: для f4(x) = sin(2x) + e^(4x) - ln(x/2) требуется x > 0.\n";
                continue;
            }

            firstRun = false;
        }

        auto& f = functions[currentChoice];
        auto& F = antiderivatives[currentChoice];

        double exact = exactIntegral(F, currentA, currentB);

        double leftRect = leftRectangle(f, currentA, currentB);
        double rightRect = rightRectangle(f, currentA, currentB);
        double midRect = middleRectangle(f, currentA, currentB);
        double trap = trapezoid(f, currentA, currentB);
        double simp = simpson(f, currentA, currentB);

        auto relError = [exact](double approx) -> double {
            if (fabs(exact) < 1e-12) {
                return fabs(approx - exact) / 1e-12 * 100.0;
            }
            return fabs((approx - exact) / exact) * 100.0;
            };

        vector<Result> results = {
            {"Левых прямоугольников", leftRect, fabs(leftRect - exact), relError(leftRect)},
            {"Правых прямоугольников", rightRect, fabs(rightRect - exact), relError(rightRect)},
            {"Средних прямоугольников", midRect, fabs(midRect - exact), relError(midRect)},
            {"Трапеций", trap, fabs(trap - exact), relError(trap)},
            {"Симпсона", simp, fabs(simp - exact), relError(simp)}
        };

        cout << "\n=== Результаты интегрирования ===\n";
        cout << "Функция: " << funcNames[currentChoice] << "\n";
        cout << "Промежуток: [" << currentA << "; " << currentB << "]\n";
        printResults(results, exact);

      
        cout << "\nЧто вы хотите сделать?\n";
        cout << "1 - Выбрать новую функцию\n";
        cout << "2 - Использовать ту же функцию с новыми границами\n";
        cout << "3 - Выйти из программы\n";
        cout << "Ваш выбор: ";

        int nextAction;
        cin >> nextAction;

        switch (nextAction) {
        case 1: 
            currentChoice = -1;
            firstRun = true;
            break;
        case 2: 
            cout << "\nВведите новые границы интегрирования для той же функции:\n";
            cout << "Введите левую границу a: ";
            cin >> currentA;
            cout << "Введите правую границу b: ";
            cin >> currentB;

            if (currentA >= currentB) {
                cout << "Ошибка: a должно быть меньше b. Возврат в главное меню.\n";
                currentChoice = -1;
                firstRun = true;
            }
            else if (currentChoice == 4 && (currentA <= 0 || currentB <= 0)) {
                cout << "Ошибка: для f4(x) требуется x > 0. Возврат в главное меню.\n";
                currentChoice = -1;
                firstRun = true;
            }
        
            break;
        case 3: 
            cout << "Выход из программы.\n";
            return 0;
        default:
            cout << "Неверный выбор! Выход из программы.\n";
            return 0;
        }
    }

    return 0;
}