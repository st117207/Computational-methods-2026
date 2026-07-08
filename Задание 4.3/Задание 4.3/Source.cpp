#include <iostream>
#include <cmath>
#include <iomanip>
#include <vector>
#include <functional>
#include <string>
#include <tuple>

using namespace std;

using QuadratureFormula = function<double(double, double, int, const function<double(double)>&, const function<double(double)>&)>;

double f_easy(double x) { return sin(x); }
double F_easy(double x) { return -cos(x); }

double f_const(double x) { return 5.0; }
double F_const(double x) { return 5.0 * x; }

double f_linear(double x) { return 2.0 * x + 3.0; }
double F_linear(double x) { return x * x + 3.0 * x; }

double f_quadratic(double x) { return x * x - 2.0 * x + 1.0; }
double F_quadratic(double x) { return (x * x * x) / 3.0 - x * x + x; }

double f_cubic(double x) { return 2.0 * x * x * x - x * x + x - 3.0; }
double F_cubic(double x) { return 0.5 * x * x * x * x - (1.0 / 3.0) * x * x * x + 0.5 * x * x - 3.0 * x; }

double f_poly5(double x) { return 1.27 * pow(x, 5) + 2.04 * x; }
double F_poly5(double x) { return 1.27 / 6.0 * pow(x, 6) + 1.02 * x * x; }

double exact_integral(double A, double B, const function<double(double)>& F) {
    return F(B) - F(A);
}

double left_rectangles(double A, double B, int m, const function<double(double)>& rho,
    const function<double(double)>& f) {
    double h = (B - A) / m;
    double sum = 0.0;
    for (int i = 0; i < m; ++i) {
        double x = A + i * h;
        sum += rho(x) * f(x);
    }
    return sum * h;
}

double right_rectangles(double A, double B, int m, const function<double(double)>& rho,
    const function<double(double)>& f) {
    double h = (B - A) / m;
    double sum = 0.0;
    for (int i = 1; i <= m; ++i) {
        double x = A + i * h;
        sum += rho(x) * f(x);
    }
    return sum * h;
}

double middle_rectangles(double A, double B, int m, const function<double(double)>& rho,
    const function<double(double)>& f) {
    double h = (B - A) / m;
    double sum = 0.0;
    for (int i = 0; i < m; ++i) {
        double x = A + (i + 0.5) * h;
        sum += rho(x) * f(x);
    }
    return sum * h;
}

double trapezoidal(double A, double B, int m, const function<double(double)>& rho,
    const function<double(double)>& f) {
    double h = (B - A) / m;
    double sum = 0.5 * (rho(A) * f(A) + rho(B) * f(B));
    for (int i = 1; i < m; ++i) {
        double x = A + i * h;
        sum += rho(x) * f(x);
    }
    return sum * h;
}

double simpson(double A, double B, int m, const function<double(double)>& rho,
    const function<double(double)>& f) {
    double h = (B - A) / m;
    double sum = rho(A) * f(A) + rho(B) * f(B);
    for (int j = 0; j < m; ++j) {
        double x_mid = A + (j + 0.5) * h;
        sum += 4.0 * rho(x_mid) * f(x_mid);
    }
    for (int j = 1; j < m; ++j) {
        double x_node = A + j * h;
        sum += 2.0 * rho(x_node) * f(x_node);
    }
    return sum * h / 6.0;
}

double runge_richardson(double J_h, double J_hl, double l, int order) {
    return J_hl + (J_hl - J_h) / (pow(l, order) - 1.0);
}

void select_function(int choice, function<double(double)>& f, function<double(double)>& F, string& fname) {
    switch (choice) {
    case 1: f = f_easy; F = F_easy; fname = "sin(x)"; break;
    case 2: f = f_const; F = F_const; fname = "5 (const)"; break;
    case 3: f = f_linear; F = F_linear; fname = "2x+3"; break;
    case 4: f = f_quadratic; F = F_quadratic; fname = "x^2 - 2x + 1"; break;
    case 5: f = f_cubic; F = F_cubic; fname = "2x^3 - x^2 + x - 3"; break;
    case 6: f = f_poly5; F = F_poly5; fname = "1.27 x^5 + 2.04 x"; break;
    default: f = f_easy; F = F_easy; fname = "sin(x)"; break;
    }
}

void print_function_menu() {
    cout << "\nВыберите функцию f(x):\n";
    cout << "1. sin(x)\n";
    cout << "2. 5 (константа)\n";
    cout << "3. 2x+3 (линейная)\n";
    cout << "4. x^2 - 2x + 1 (квадратичная)\n";
    cout << "5. 2x^3 - x^2 + x - 3 (кубическая)\n";
    cout << "6. 1.27 x^5 + 2.04 x (нечётная, для проверки симметрии)\n";
    cout << "Ваш выбор: ";
}

int main() {
    setlocale(LC_ALL, "Russian");

    bool continue_program = true;

    while (continue_program) {

        int choice;
        print_function_menu();
        cin >> choice;
        double A, B;
        cout << "Введите A (нижний предел интегрирования): ";
        cin >> A;
        cout << "Введите B (верхний предел интегрирования): ";
        cin >> B;

        int m;
        cout << "Введите m (число промежутков разбиения): ";
        cin >> m;
        function<double(double)> f, F;
        string fname;
        select_function(choice, f, F, fname);

        function<double(double)> rho = [](double) { return 1.0; };

        double J = exact_integral(A, B, F);
        double h = (B - A) / m;

        cout << "\n" << string(80, '-') << endl;
        cout << "Параметры задачи:\n";
        cout << "  A = " << A << ", B = " << B << ", m = " << m << ", h = " << h << endl;
        cout << "  f(x) = " << fname << endl;
        cout << "  Точное значение интеграла J = " << J << endl;
        cout << string(80, '-') << endl;

        struct MethodResult {
            string name;
            double approx;
            double abs_err;
            double rel_err;
        };

        vector<MethodResult> results;
        vector<tuple<string, int, QuadratureFormula>> methods = {
            {"Левые прямоугольники", 1, left_rectangles},
            {"Правые прямоугольники", 1, right_rectangles},
            {"Средние прямоугольники", 2, middle_rectangles},
            {"Трапеции", 2, trapezoidal},
            {"Симпсона", 4, simpson}
        };

        cout << "\nРЕЗУЛЬТАТЫ ВЫЧИСЛЕНИЙ (с шагом h):\n";
        cout << left
            << "| " << setw(22) << "Метод"
            << "| " << setw(18) << "J(h)"
            << "| " << setw(18) << "|J - J(h)|"
            << "| " << setw(18) << "|J - J(h)| / |J|"
            << " |" << endl;
        cout << string(85, '-') << endl;

        for (const auto& method : methods) {
            double approx = get<2>(method)(A, B, m, rho, f);
            double abs_err = fabs(J - approx);
            double rel_err = (fabs(J) > 1e-12) ? abs_err / fabs(J) : abs_err;
            results.push_back({ get<0>(method), approx, abs_err, rel_err });

            cout << left
                << "| " << setw(22) << get<0>(method)
                << "| " << fixed << setw(18) << approx
                << "| " << scientific << setw(18) << setprecision(5) << abs_err
                << "| " << scientific << setw(18) << setprecision(5) << rel_err
                << " |" << endl;
        }

        cout << fixed;

        cout << "\n" << string(80, '-') << endl;
        cout << "Желаете выполнить уточнение по Рунге-Ромбергу? (y/n): ";
        char answer;
        cin >> answer;

        if (answer == 'y' || answer == 'Y') {
            int l;
            cout << "Введите l (коэффициент увеличения разбиения): ";
            cin >> l;

            int ml = m * l;
            double h_l = (B - A) / ml;
            cout << "Новое число разбиений m*l = " << ml << ", шаг h/l = " << h_l << endl;

            cout << "\nРЕЗУЛЬТАТЫ УТОЧНЕНИЯ ПО РУНГЕ-РОМБЕРГУ:\n";
            cout << left
                << "| " << setw(22) << "Название СКФ"
                << "| " << setw(18) << "J(h) с шагом h"
                << "| " << setw(18) << "|J-J(h)|"
                << "| " << setw(18) << "J(h/l) с шагом h/l"
                << "| " << setw(18) << "|J-J(h/l)|"
                << "| " << setw(18) << "Уточн. Jp"
                << "| " << setw(18) << "|J-Jp|"
                << "| " << setw(18) << "|J-Jp|/|J|"
                << " |" << endl;
            cout << string(160, '-') << endl;

            for (size_t i = 0; i < methods.size(); ++i) {
                const auto& method = methods[i];
                int order = get<1>(method);
                double J_h = results[i].approx;
                double J_hl = get<2>(method)(A, B, ml, rho, f);
                double abs_err_hl = fabs(J - J_hl);
                double J_refined = runge_richardson(J_h, J_hl, l, order);
                double abs_err_ref = fabs(J - J_refined);
                double rel_err_ref = (fabs(J) > 1e-12) ? abs_err_ref / fabs(J) : abs_err_ref;

                cout << left
                    << "| " << setw(22) << get<0>(method)
                    << "| " << fixed << setw(18) << J_h
                    << "| " << scientific << setw(18) << setprecision(5) << results[i].abs_err
                    << "| " << fixed << setw(18) << J_hl
                    << "| " << scientific << setw(18) << setprecision(5) << abs_err_hl
                    << "| " << fixed << setw(18) << J_refined
                    << "| " << scientific << setw(18) << setprecision(5) << abs_err_ref
                    << "| " << scientific << setw(18) << setprecision(5) << rel_err_ref
                    << " |" << endl;
            }
            cout << fixed;
        }

        cout << "\n" << string(80, '-') << endl;
        cout << "Выберите действие:\n";
        cout << "1. Выбрать другую функцию\n";
        cout << "2. Выйти из программы\n";
        cout << "Ваш выбор: ";
        int next_action;
        cin >> next_action;

        if (next_action == 2) {
            continue_program = false;
            cout << "\nПрограмма завершена. До свидания!\n";
        }
        else if (next_action == 1) {
            cout << "\n" << string(80, '=') << endl;
            cout << "Новая функция\n";
            cout << string(80, '=') << endl;
        }
        else {
            cout << "Неверный выбор. Программа завершается.\n";
            continue_program = false;
        }
    }

    return 0;
}