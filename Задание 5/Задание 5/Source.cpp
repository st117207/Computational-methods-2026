#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <algorithm>

using namespace std;

double f(double x, double y) {
    return -y + x;
}

double exact_solution(double x) {
    return 2 * exp(-x) + x - 1;
}

vector<double> euler_method(double x0, double y0, double h, int N) {
    vector<double> y(N + 1);
    y[0] = y0;

    for (int k = 0; k < N; k++) {
        double xk = x0 + k * h;
        y[k + 1] = y[k] + h * f(xk, y[k]);
    }
    return y;
}

vector<double> improved_euler_I(double x0, double y0, double h, int N) {
    vector<double> y(N + 1);
    y[0] = y0;

    for (int k = 0; k < N; k++) {
        double xk = x0 + k * h;
        double k1 = f(xk, y[k]);
        double k2 = f(xk + h / 2, y[k] + h / 2 * k1);
        y[k + 1] = y[k] + h * k2;
    }
    return y;
}

vector<double> improved_euler_II(double x0, double y0, double h, int N) {
    vector<double> y(N + 1);
    y[0] = y0;

    for (int k = 0; k < N; k++) {
        double xk = x0 + k * h;
        double f1 = f(xk, y[k]);
        double y_pred = y[k] + h * f1;
        y[k + 1] = y[k] + h / 2 * (f1 + f(xk + h, y_pred));
    }
    return y;
}

vector<double> runge_kutta_4(double x0, double y0, double h, int N) {
    vector<double> y(N + 1);
    y[0] = y0;

    for (int k = 0; k < N; k++) {
        double xk = x0 + k * h;
        double k1 = h * f(xk, y[k]);
        double k2 = h * f(xk + h / 2, y[k] + k1 / 2);
        double k3 = h * f(xk + h / 2, y[k] + k2 / 2);
        double k4 = h * f(xk + h, y[k] + k3);
        y[k + 1] = y[k] + (k1 + 2 * k2 + 2 * k3 + k4) / 6;
    }
    return y;
}

vector<double> adams_extrapolation_5(double x0, double y0, double h, int N) {
    vector<double> y(N + 1);
    y[0] = y0;

    vector<double> rk4_start = runge_kutta_4(x0, y0, h, 4);
    for (int i = 0; i <= 4; i++) {
        y[i] = rk4_start[i];
    }

    vector<double> q(N + 1);
    for (int i = 0; i <= 4; i++) {
        q[i] = h * f(x0 + i * h, y[i]);
    }

    for (int m = 4; m < N; m++) {
        y[m + 1] = y[m] + (1901.0 * q[m] - 2774.0 * q[m - 1] +
            2616.0 * q[m - 2] - 1274.0 * q[m - 3] +
            251.0 * q[m - 4]) / 720.0;
        q[m + 1] = h * f(x0 + (m + 1) * h, y[m + 1]);
    }

    return y;
}

vector<double> adams_interpolation_5(double x0, double y0, double h, int N, double eps = 1e-10) {
    vector<double> y(N + 1);
    y[0] = y0;

    vector<double> rk4_start = runge_kutta_4(x0, y0, h, 4);
    for (int i = 0; i <= 4; i++) {
        y[i] = rk4_start[i];
    }

    vector<double> q(N + 1);
    for (int i = 0; i <= 4; i++) {
        q[i] = h * f(x0 + i * h, y[i]);
    }

    for (int m = 4; m < N; m++) {
        double x_next = x0 + (m + 1) * h;

        double y_pred = y[m] + (1901.0 * q[m] - 2774.0 * q[m - 1] +
            2616.0 * q[m - 2] - 1274.0 * q[m - 3] +
            251.0 * q[m - 4]) / 720.0;

        double y_new = y_pred;
        double y_old;

        int iter = 0;
        do {
            y_old = y_new;
            double q_next = h * f(x_next, y_old);
            y_new = y[m] + (251.0 * q_next + 646.0 * q[m] -
                264.0 * q[m - 1] + 106.0 * q[m - 2] -
                19.0 * q[m - 3]) / 720.0;
            iter++;
            if (iter > 100) break;
        } while (fabs(y_new - y_old) > eps);

        y[m + 1] = y_new;
        q[m + 1] = h * f(x_next, y[m + 1]);
    }

    return y;
}

void print_table(double x0, double h, int N, const vector<double>& exact,
    const vector<double>& euler, const vector<double>& imp_euler_I,
    const vector<double>& imp_euler_II, const vector<double>& rk4,
    const vector<double>& adams_ex, const vector<double>& adams_in) {

    cout << fixed << setprecision(8);
    cout << "\n" << string(160, '=') << "\n";
    cout << "|  k  |    x_k    |      Точное      |      Эйлер      |   Эйлер I(ср)   |  Эйлер II(тр)   |      РК-4       |   Адамс Ex   |   Адамс In   |\n";
    cout << string(160, '=') << "\n";

    for (int k = 0; k <= N; k++) {
        double xk = x0 + k * h;
        cout << "|" << setw(4) << k << " |"
            << setw(10) << xk << " |"
            << setw(16) << exact[k] << " |"
            << setw(16) << euler[k] << " |"
            << setw(16) << imp_euler_I[k] << " |"
            << setw(16) << imp_euler_II[k] << " |"
            << setw(16) << rk4[k] << " |"
            << setw(12) << adams_ex[k] << " |"
            << setw(12) << adams_in[k] << " |\n";
    }
    cout << string(160, '=') << "\n";
}

void print_errors_table(double x0, double h, int N, const vector<double>& exact,
    const vector<double>& euler, const vector<double>& imp_euler_I,
    const vector<double>& imp_euler_II, const vector<double>& rk4,
    const vector<double>& adams_ex, const vector<double>& adams_in) {

    cout << scientific << setprecision(6);
    cout << "\n" << string(115, '=') << "\n";
    cout << "ТАБЛИЦА ПОГРЕШНОСТЕЙ (|точное - приближенное|)\n";
    cout << string(115, '=') << "\n";
    cout << "|    x_k    |     Эйлер      |   Эйлер I(ср)   |  Эйлер II(тр)   |     РК-4       |   Адамс Ex   |   Адамс In   |\n";
    cout << string(115, '=') << "\n";

    for (int k = 0; k <= N; k++) {
        double xk = x0 + k * h;
        cout << "|" << setw(10) << xk << " |"
            << setw(14) << abs(exact[k] - euler[k]) << " |"
            << setw(16) << abs(exact[k] - imp_euler_I[k]) << " |"
            << setw(16) << abs(exact[k] - imp_euler_II[k]) << " |"
            << setw(14) << abs(exact[k] - rk4[k]) << " |"
            << setw(12) << abs(exact[k] - adams_ex[k]) << " |"
            << setw(12) << abs(exact[k] - adams_in[k]) << " |\n";
    }
    cout << string(115, '=') << "\n";
    cout << fixed;
}

void print_summary_errors(double xN, double exact_yN,
    double euler_yN, double imp_euler_I_yN,
    double imp_euler_II_yN, double rk4_yN,
    double adams_ex_yN, double adams_in_yN) {

    cout << scientific << setprecision(6);
    cout << "\n" << string(85, '=') << "\n";
    cout << "СВОДКА ПОГРЕШНОСТЕЙ ДЛЯ ПОСЛЕДНЕЙ ТОЧКИ x_N = " << fixed << setprecision(8) << xN << "\n";
    cout << string(85, '=') << "\n";
    cout << "|                Метод                |           y_N           |     Погрешность     |\n";
    cout << string(85, '-') << "\n";
    cout << "| Точное решение                      | " << fixed << setw(18) << exact_yN << " | " << setw(18) << "0.000000e+00" << " |\n";
    cout << "| Метод Эйлера                        | " << fixed << setw(18) << euler_yN << " | "
        << scientific << setw(18) << abs(exact_yN - euler_yN) << " |\n";
    cout << "| Улучш. метод Эйлера I               | " << fixed << setw(18) << imp_euler_I_yN << " | "
        << scientific << setw(18) << abs(exact_yN - imp_euler_I_yN) << " |\n";
    cout << "| Улучш. метод Эйлера II              | " << fixed << setw(18) << imp_euler_II_yN << " | "
        << scientific << setw(18) << abs(exact_yN - imp_euler_II_yN) << " |\n";
    cout << "| Метод Рунге-Кутты 4-го порядка      | " << fixed << setw(18) << rk4_yN << " | "
        << scientific << setw(18) << abs(exact_yN - rk4_yN) << " |\n";
    cout << "| Адамс экстраполяционный (5-го п.)   | " << fixed << setw(18) << adams_ex_yN << " | "
        << scientific << setw(18) << abs(exact_yN - adams_ex_yN) << " |\n";
    cout << "| Адамс интерполяционный (5-го п.)    | " << fixed << setw(18) << adams_in_yN << " | "
        << scientific << setw(18) << abs(exact_yN - adams_in_yN) << " |\n";
    cout << string(85, '=') << "\n";
    cout << fixed;
}

void runge_romberg_refinement(double x0, double y0, double x_target,
    double h, int N_h, double exact_y) {

    cout << scientific << setprecision(6);
    cout << "\n" << string(85, '=') << "\n";
    cout << "УТОЧНЕНИЕ ПО РУНГЕ-РОМБЕРГУ ДЛЯ ТОЧКИ x = " << fixed << setprecision(8) << x_target << "\n";
    cout << string(85, '=') << "\n";

    vector<double> euler_h = euler_method(x0, y0, h, N_h);
    vector<double> imp1_h = improved_euler_I(x0, y0, h, N_h);
    vector<double> imp2_h = improved_euler_II(x0, y0, h, N_h);
    vector<double> rk4_h = runge_kutta_4(x0, y0, h, N_h);
    vector<double> adams_ex_h = adams_extrapolation_5(x0, y0, h, N_h);
    vector<double> adams_in_h = adams_interpolation_5(x0, y0, h, N_h);

    int N_h2 = N_h * 2;
    double h2 = h / 2;
    vector<double> euler_h2 = euler_method(x0, y0, h2, N_h2);
    vector<double> imp1_h2 = improved_euler_I(x0, y0, h2, N_h2);
    vector<double> imp2_h2 = improved_euler_II(x0, y0, h2, N_h2);
    vector<double> rk4_h2 = runge_kutta_4(x0, y0, h2, N_h2);
    vector<double> adams_ex_h2 = adams_extrapolation_5(x0, y0, h2, N_h2);
    vector<double> adams_in_h2 = adams_interpolation_5(x0, y0, h2, N_h2);

    int p_euler = 1;
    int p_improved = 2;
    int p_rk4 = 4;
    int p_adams = 5;

    double yN_euler_h = euler_h[N_h];
    double yN_euler_h2 = euler_h2[N_h2];
    double yN_imp1_h = imp1_h[N_h];
    double yN_imp1_h2 = imp1_h2[N_h2];
    double yN_imp2_h = imp2_h[N_h];
    double yN_imp2_h2 = imp2_h2[N_h2];
    double yN_rk4_h = rk4_h[N_h];
    double yN_rk4_h2 = rk4_h2[N_h2];
    double yN_adams_ex_h = adams_ex_h[N_h];
    double yN_adams_ex_h2 = adams_ex_h2[N_h2];
    double yN_adams_in_h = adams_in_h[N_h];
    double yN_adams_in_h2 = adams_in_h2[N_h2];

    double refined_euler = yN_euler_h2 + (yN_euler_h2 - yN_euler_h) / (pow(2, p_euler) - 1);
    double refined_imp1 = yN_imp1_h2 + (yN_imp1_h2 - yN_imp1_h) / (pow(2, p_improved) - 1);
    double refined_imp2 = yN_imp2_h2 + (yN_imp2_h2 - yN_imp2_h) / (pow(2, p_improved) - 1);
    double refined_rk4 = yN_rk4_h2 + (yN_rk4_h2 - yN_rk4_h) / (pow(2, p_rk4) - 1);
    double refined_adams_ex = yN_adams_ex_h2 + (yN_adams_ex_h2 - yN_adams_ex_h) / (pow(2, p_adams) - 1);
    double refined_adams_in = yN_adams_in_h2 + (yN_adams_in_h2 - yN_adams_in_h) / (pow(2, p_adams) - 1);

    cout << "\nРЕЗУЛЬТАТЫ С ШАГОМ h = " << h << " (N = " << N_h << "):\n";
    cout << string(85, '-') << "\n";
    cout << "|                Метод                |           y_N           |     Погрешность     |\n";
    cout << string(85, '-') << "\n";
    cout << "| Точное решение                      | " << fixed << setw(18) << exact_y << " | " << setw(18) << "0.000000e+00" << " |\n";
    cout << "| Метод Эйлера                        | " << fixed << setw(18) << yN_euler_h << " | " << scientific << setw(18) << abs(exact_y - yN_euler_h) << " |\n";
    cout << "| Улучш. метод Эйлера I               | " << fixed << setw(18) << yN_imp1_h << " | " << scientific << setw(18) << abs(exact_y - yN_imp1_h) << " |\n";
    cout << "| Улучш. метод Эйлера II              | " << fixed << setw(18) << yN_imp2_h << " | " << scientific << setw(18) << abs(exact_y - yN_imp2_h) << " |\n";
    cout << "| Метод Рунге-Кутты 4-го порядка      | " << fixed << setw(18) << yN_rk4_h << " | " << scientific << setw(18) << abs(exact_y - yN_rk4_h) << " |\n";
    cout << "| Адамс экстраполяционный (5-го п.)   | " << fixed << setw(18) << yN_adams_ex_h << " | " << scientific << setw(18) << abs(exact_y - yN_adams_ex_h) << " |\n";
    cout << "| Адамс интерполяционный (5-го п.)    | " << fixed << setw(18) << yN_adams_in_h << " | " << scientific << setw(18) << abs(exact_y - yN_adams_in_h) << " |\n";

    cout << "\nРЕЗУЛЬТАТЫ С ШАГОМ h/2 = " << h2 << " (N = " << N_h2 << "):\n";
    cout << string(85, '-') << "\n";
    cout << "|                Метод                |           y_N           |     Погрешность     |\n";
    cout << string(85, '-') << "\n";
    cout << "| Точное решение                      | " << fixed << setw(18) << exact_y << " | " << setw(18) << "0.000000e+00" << " |\n";
    cout << "| Метод Эйлера                        | " << fixed << setw(18) << yN_euler_h2 << " | " << scientific << setw(18) << abs(exact_y - yN_euler_h2) << " |\n";
    cout << "| Улучш. метод Эйлера I               | " << fixed << setw(18) << yN_imp1_h2 << " | " << scientific << setw(18) << abs(exact_y - yN_imp1_h2) << " |\n";
    cout << "| Улучш. метод Эйлера II              | " << fixed << setw(18) << yN_imp2_h2 << " | " << scientific << setw(18) << abs(exact_y - yN_imp2_h2) << " |\n";
    cout << "| Метод Рунге-Кутты 4-го порядка      | " << fixed << setw(18) << yN_rk4_h2 << " | " << scientific << setw(18) << abs(exact_y - yN_rk4_h2) << " |\n";
    cout << "| Адамс экстраполяционный (5-го п.)   | " << fixed << setw(18) << yN_adams_ex_h2 << " | " << scientific << setw(18) << abs(exact_y - yN_adams_ex_h2) << " |\n";
    cout << "| Адамс интерполяционный (5-го п.)    | " << fixed << setw(18) << yN_adams_in_h2 << " | " << scientific << setw(18) << abs(exact_y - yN_adams_in_h2) << " |\n";

    cout << "\nУТОЧНЁННЫЕ ЗНАЧЕНИЯ (по Рунге-Ромбергу):\n";
    cout << string(85, '-') << "\n";
    cout << "|                Метод                |      Уточнённое      |     Погрешность     |\n";
    cout << string(85, '-') << "\n";
    cout << "| Точное решение                      | " << fixed << setw(18) << exact_y << " | " << setw(18) << "0.000000e+00" << " |\n";
    cout << "| Метод Эйлера                        | " << fixed << setw(18) << refined_euler << " | " << scientific << setw(18) << abs(exact_y - refined_euler) << " |\n";
    cout << "| Улучш. метод Эйлера I               | " << fixed << setw(18) << refined_imp1 << " | " << scientific << setw(18) << abs(exact_y - refined_imp1) << " |\n";
    cout << "| Улучш. метод Эйлера II              | " << fixed << setw(18) << refined_imp2 << " | " << scientific << setw(18) << abs(exact_y - refined_imp2) << " |\n";
    cout << "| Метод Рунге-Кутты 4-го порядка      | " << fixed << setw(18) << refined_rk4 << " | " << scientific << setw(18) << abs(exact_y - refined_rk4) << " |\n";
    cout << "| Адамс экстраполяционный (5-го п.)   | " << fixed << setw(18) << refined_adams_ex << " | " << scientific << setw(18) << abs(exact_y - refined_adams_ex) << " |\n";
    cout << "| Адамс интерполяционный (5-го п.)    | " << fixed << setw(18) << refined_adams_in << " | " << scientific << setw(18) << abs(exact_y - refined_adams_in) << " |\n";
    cout << string(85, '=') << "\n";
    cout << fixed;
}

void run_calculation() {
    double x0 = 0.0;
    double y0 = 1.0;
    double h;
    int N;

    cout << "\n" << string(50, '-') << "\n";
    cout << "НОВЫЙ РАСЧЁТ\n";
    cout << string(50, '-') << "\n";

    cout << "Введите шаг h: ";
    cin >> h;
    cout << "Введите количество шагов N: ";
    cin >> N;

    vector<double> exact(N + 1);
    for (int k = 0; k <= N; k++) {
        exact[k] = exact_solution(x0 + k * h);
    }

    vector<double> euler = euler_method(x0, y0, h, N);
    vector<double> imp_euler_I = improved_euler_I(x0, y0, h, N);
    vector<double> imp_euler_II = improved_euler_II(x0, y0, h, N);
    vector<double> rk4 = runge_kutta_4(x0, y0, h, N);
    vector<double> adams_ex = adams_extrapolation_5(x0, y0, h, N);
    vector<double> adams_in = adams_interpolation_5(x0, y0, h, N);

    print_table(x0, h, N, exact, euler, imp_euler_I, imp_euler_II, rk4, adams_ex, adams_in);
    print_errors_table(x0, h, N, exact, euler, imp_euler_I, imp_euler_II, rk4, adams_ex, adams_in);

    double xN = x0 + N * h;
    double exact_yN = exact_solution(xN);
    print_summary_errors(xN, exact_yN, euler[N], imp_euler_I[N],
        imp_euler_II[N], rk4[N], adams_ex[N], adams_in[N]);

    char choice;
    cout << "\nВыполнить уточнение по Рунге-Ромбергу? (y/n): ";
    cin >> choice;

    if (choice == 'y' || choice == 'Y') {
        cout << "\nВНИМАНИЕ: Для корректного уточнения конечная точка должна совпадать!\n";
        cout << "Текущая конечная точка: x = " << x0 + N * h << "\n";
        cout << "Введите шаг h (например, 0.1): ";
        double h_new;
        cin >> h_new;
        cout << "Введите количество шагов N (так чтобы x0 + N*h = " << x0 + N * h << "): ";
        int N_new;
        cin >> N_new;

        double x_target = x0 + N_new * h_new;
        double exact_target = exact_solution(x_target);

        runge_romberg_refinement(x0, y0, x_target, h_new, N_new, exact_target);
    }
}

int main() {
    setlocale(LC_ALL, "Russian");

    cout << "==============================================\n";
    cout << "ЧИСЛЕННОЕ РЕШЕНИЕ ЗАДАЧИ КОШИ\n";
    cout << "Уравнение: y'(x) = -y(x) + x\n";
    cout << "Начальное условие: y(0) = 1\n";
    cout << "Точное решение: y(x) = 2*exp(-x) + x - 1\n";
    cout << "==============================================\n";

    char again;
    do {
        run_calculation();

        cout << "\n==============================================\n";
        cout << "Хотите выполнить новый расчёт с другими параметрами?\n";
        cout << "y - новый расчёт, n - выход из программы: ";
        cin >> again;
        cout << "==============================================\n";

    } while (again == 'y' || again == 'Y');

    cout << "\nПрограмма завершена. Спасибо за использование!\n";

    return 0;
}