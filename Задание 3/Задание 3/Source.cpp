#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <functional>
#include <fstream>  

using namespace std;

double f1(double x) {
    return x * x;
}

double f2(double x) {
    return x * x * x + x * x + x;
}

double f3(double x) {
    return exp(4 * x);
}

double f4(double x) {
    return sin(2 * x) - 1.25 * x * x + 0.35;
}

double f1_der1(double x) { return 2 * x; }
double f1_der2(double x) { return 2; }

double f2_der1(double x) { return 3 * x * x + 2 * x + 1; }
double f2_der2(double x) { return 6 * x + 2; }

double f3_der1(double x) { return 4 * exp(4 * x); }
double f3_der2(double x) { return 16 * exp(4 * x); }

double f4_der1(double x) { return 2 * cos(2 * x) - 2.5 * x; }
double f4_der2(double x) { return -4 * sin(2 * x) - 2.5; }

int main() {
    setlocale(LC_ALL, "Russian");

    function<double(double)> f, f_der1, f_der2;
    int choice;
    string funcName;

    while (true) {
        cout << "\nВыберите функцию для численного дифференцирования:\n";
        cout << "1. f1(x) = x^2 (многочлен степени 2)\n";
        cout << "2. f2(x) = x^3 + x^2 + x (многочлен степени 3)\n";
        cout << "3. f3(x) = e^(4x) (быстро растущая)\n";
        cout << "4. f4(x) = sin(2x) - 1.25x^2 + 0.35 (гладкая)\n";
        cout << "Ваш выбор: ";

        cin >> choice;

        switch (choice) {
        case 1:
            f = f1;
            f_der1 = f1_der1;
            f_der2 = f1_der2;
            funcName = "x^2";
            cout << "Выбрана функция f(x) = x^2\n";
            break;
        case 2:
            f = f2;
            f_der1 = f2_der1;
            f_der2 = f2_der2;
            funcName = "x^3 + x^2 + x";
            cout << "Выбрана функция f(x) = x^3 + x^2 + x\n";
            break;
        case 3:
            f = f3;
            f_der1 = f3_der1;
            f_der2 = f3_der2;
            funcName = "e^(4x)";
            cout << "Выбрана функция f(x) = e^(4x)\n";
            break;
        case 4:
            f = f4;
            f_der1 = f4_der1;
            f_der2 = f4_der2;
            funcName = "sin(2x) - 1.25x^2 + 0.35";
            cout << "Выбрана функция f(x) = sin(2x) - 1.25x^2 + 0.35\n";
            break;
        default:
            cout << "Ошибка: неверный выбор. Пожалуйста, введите число от 1 до 4.\n";
            continue;
        }
        break;
    }

    int numPoints;
    double x0, h;

    cout << "\nВведите количество узлов в таблице (m+1): ";
    cin >> numPoints;
    cout << "Введите начальную точку x0: ";
    cin >> x0;
    cout << "Введите шаг h > 0: ";
    cin >> h;

    int m = numPoints - 1;
    int N = m;
    vector<double> x(N + 1), y(N + 1);

    cout << "\n--- Таблица значений функции ---\n";
    cout << fixed << setprecision(6);
    cout << "x_k\t\ty_k = f(x_k)\n";
    for (int k = 0; k <= N; k++) {
        x[k] = x0 + k * h;
        y[k] = f(x[k]);
        cout << x[k] << "\t\t" << y[k] << "\n";
    }

    vector<double> f_prime_O2(N + 1);

    if (N >= 2) {
        f_prime_O2[0] = (-3 * y[0] + 4 * y[1] - y[2]) / (2 * h);
    }
    else {
        cout << "\nОшибка: для формулы (4) нужно минимум 3 узла (m+1 >= 3)\n";
        f_prime_O2[0] = 0;
    }

    for (int k = 1; k <= N - 1; k++) {
        f_prime_O2[k] = (y[k + 1] - y[k - 1]) / (2 * h);
    }

    if (N >= 2) {
        f_prime_O2[N] = (3 * y[N] - 4 * y[N - 1] + y[N - 2]) / (2 * h);
    }
    else {
        cout << "\nОшибка: для формулы (5) нужно минимум 3 узла (m+1 >= 3)\n";
        f_prime_O2[N] = 0;
    }

    vector<double> f_prime_O4(N + 1);

    if (N >= 4) {
        f_prime_O4[0] = (-25 * y[0] + 48 * y[1] - 36 * y[2] + 16 * y[3] - 3 * y[4]) / (12 * h);
        f_prime_O4[1] = (-3 * y[0] - 10 * y[1] + 18 * y[2] - 6 * y[3] + y[4]) / (12 * h);

        for (int i = 2; i <= N - 2; i++) {
            f_prime_O4[i] = (y[i - 2] - 8 * y[i - 1] + 8 * y[i + 1] - y[i + 2]) / (12 * h);
        }

        f_prime_O4[N - 1] = (3 * y[N] + 10 * y[N - 1] - 18 * y[N - 2] + 6 * y[N - 3] - y[N - 4]) / (12 * h);
        f_prime_O4[N] = (25 * y[N] - 48 * y[N - 1] + 36 * y[N - 2] - 16 * y[N - 3] + 3 * y[N - 4]) / (12 * h);
    }
    else {
        cout << "\nВнимание: для формул O(h^4) нужно минимум 5 узлов (m+1 >= 5).\n";
        cout << "Значения f' O(h^4) будут равны 0.\n";
        for (int i = 0; i <= N; i++) {
            f_prime_O4[i] = 0;
        }
    }

    vector<double> f_double_O2(N + 1);

    if (N >= 3) {
        f_double_O2[0] = (2 * y[0] - 5 * y[1] + 4 * y[2] - y[3]) / (h * h);
    }
    else {
        cout << "\nВнимание: для формулы (12) нужно минимум 4 узла (m+1 >= 4)\n";
        f_double_O2[0] = 0;
    }

    for (int k = 1; k <= N - 1; k++) {
        f_double_O2[k] = (y[k + 1] - 2 * y[k] + y[k - 1]) / (h * h);
    }

    if (N >= 3) {
        f_double_O2[N] = (2 * y[N] - 5 * y[N - 1] + 4 * y[N - 2] - y[N - 3]) / (h * h);
    }
    else {
        cout << "\nВнимание: для формулы (13) нужно минимум 4 узла (m+1 >= 4)\n";
        f_double_O2[N] = 0;
    }

    ofstream outFile("results.txt", ios::app); 
    if (!outFile.is_open()) {
        cout << "\nПредупреждение: не удалось открыть файл results.txt для записи\n";
    }
    else {
        outFile << "\n";
        outFile << "================================================================================\n";
        outFile << "Функция: f(x) = " << funcName << "\n";
        outFile << "Начальная точка x0 = " << fixed << setprecision(6) << x0 << "\n";
        outFile << "Шаг h = " << h << "\n";
        outFile << "Количество узлов: " << numPoints << "\n";
        outFile << "================================================================================\n";
    }

    cout << "\n\n";
    string separator = string(135, '=');
    cout << separator << "\n";
    cout << "|     x_k     |      y_k      |     f'_T     |   f' O(h^2)   | погр. O(h^2)  |   f' O(h^4)   | погр. O(h^4)  |    f''_T     |  f'' O(h^2)   | погр. O(h^2)  |\n";
    cout << separator << "\n";

    if (outFile.is_open()) {
        outFile << separator << "\n";
        outFile << "|     x_k     |      y_k      |     f'_T     |   f' O(h^2)   | погр. O(h^2)  |   f' O(h^4)   | погр. O(h^4)  |    f''_T     |  f'' O(h^2)   | погр. O(h^2)  |\n";
        outFile << separator << "\n";
    }

    cout << fixed << setprecision(6);

    for (int k = 0; k <= N; k++) {
        double exact_der1 = f_der1(x[k]);
        double exact_der2 = f_der2(x[k]);

        double error_O2_der1 = abs(exact_der1 - f_prime_O2[k]);
        double error_O4_der1 = abs(exact_der1 - f_prime_O4[k]);
        double error_O2_der2 = abs(exact_der2 - f_double_O2[k]);

        printf("| %11.6f | %12.6f | %11.6f | %13.6f | %13.6f | %13.6f | %13.6f | %11.6f | %12.6f | %13.6f |\n",
            x[k], y[k], exact_der1, f_prime_O2[k], error_O2_der1,
            f_prime_O4[k], error_O4_der1, exact_der2, f_double_O2[k], error_O2_der2);

        if (outFile.is_open()) {
            char buffer[350];
            sprintf_s(buffer, sizeof(buffer),
                "| %11.4e | %12.4e | %11.4e | %13.4e | %13.4e | %13.4e | %13.4e | %11.4e | %12.4e | %13.4e |\n",
                x[k], y[k], exact_der1, f_prime_O2[k], error_O2_der1,
                f_prime_O4[k], error_O4_der1, exact_der2, f_double_O2[k], error_O2_der2);
            outFile << buffer;
        }
    }

    cout << separator << "\n";

    if (outFile.is_open()) {
        outFile << separator << "\n";
        outFile.close();
        cout << "\nРезультаты также сохранены в файл results.txt\n";
    }

    cout << "\n\nВыберите действие:\n";
    cout << "1. Выбрать другую функцию и провести новые расчеты\n";
    cout << "2. Выйти из программы\n";
    cout << "Ваш выбор: ";

    int nextChoice;
    cin >> nextChoice;

    if (nextChoice == 1) {
        cout << "\n\n";
        main();
    }

    return 0;
}