#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <random>

using namespace std;

double f(double x) {
    return log(1.0 + x) - 2.0 * x;
}
struct Result
{
    double result;
    double li;
    double abs_li;
};
struct Node {
    double z;
    double fz;
    double dist;
};
Result generate(double a, double b, double c)
{
    Result res;
    res.li = a;
    res.abs_li = b;
    res.result = c;
    return res;
}

bool compareByDist(const Node& a, const Node& b) {
    return a.dist < b.dist;
}

double inputDouble(const string& prompt) {
    double value;
    cout << prompt;
    while (!(cin >> value)) {
        cin.clear();
        cin.ignore(numeric_limits<streamsize>::max(), '\n');
        cout << "Ошибка ввода. Повторите: ";
    }
    return value;
}

int inputInt(const string& prompt) {
    int value;
    cout << prompt;
    while (!(cin >> value)) {
        cin.clear();
        cin.ignore(numeric_limits<streamsize>::max(), '\n');
        cout << "Ошибка ввода. Повторите: ";
    }
    return value;
}

vector<Node> generateTable(int m, double a, double b, int type) {
    vector<Node> table(m + 1);

    if (type == 1) {
        double h = (b - a) / m;
        for (int i = 0; i <= m; i++) {
            table[i].z = a + i * h;
            table[i].fz = f(table[i].z);
        }
    }
    else {
        random_device rd;
        mt19937 gen(rd());
        uniform_real_distribution<> dis(a, b);

        for (int i = 0; i <= m; i++) {
            bool unique;
            double z;
            do {
                unique = true;
                z = dis(gen);
                for (int j = 0; j < i; j++) {
                    if (fabs(table[j].z - z) < 1e-10) {
                        unique = false;
                        break;
                    }
                }
            } while (!unique);
            table[i].z = z;
            table[i].fz = f(z);
        }
    }

    return table;
}

void printTable(const vector<Node>& table) {
    cout << "\nИсходная таблица значений функции:\n";
    cout << "-----------------------------------\n";
    cout << setw(10) << "z_k" << " | " << setw(15) << "f(z_k)" << "\n";
    cout << "-----------------------------------\n";
    for (const auto& node : table) {
        cout << setw(10) << fixed << setprecision(6) << node.z << " | "
            << setw(15) << node.fz << "\n";
    }
    cout << "-----------------------------------\n";
}

void printSortedTable(const vector<Node>& table, double x) {
    cout << "\nТаблица, отсортированная по расстоянию до x = " << x << ":\n";
    cout << "--------------------------------------------------------\n";
    cout << setw(10) << "x_k" << " | " << setw(15) << "f(x_k)" << " | " << setw(10) << "|x_k - x|" << "\n";
    cout << "--------------------------------------------------------\n";
    for (const auto& node : table) {
        cout << setw(10) << fixed << setprecision(6) << node.z << " | "
            << setw(15) << node.fz << " | "
            << setw(10) << node.dist << "\n";
    }
    cout << "--------------------------------------------------------\n";
}

Result lagrange(const vector<Node>& nodes, double x, Result res) {
    int n = nodes.size() - 1;
    double result = 0.0;
    double sum_coeff = 0.0;
    double abs_sum_coeff = 0.0;
    for (int i = 0; i <= n; i++) {
        double li = 1.0;
        for (int j = 0; j <= n; j++) {
            if (i != j) {
                li *= (x - nodes[j].z) / (nodes[i].z - nodes[j].z);
            }
        }
        result += li * nodes[i].fz;
        sum_coeff += li;
        abs_sum_coeff += abs(li);
    }
    res.li = sum_coeff;
    res.abs_li = abs_sum_coeff;
    res.result = result;
    std::cout <<"Сумма коэффициентов: "<< sum_coeff << endl;
    std::cout <<"Сумма модулей: "<< abs_sum_coeff;
    return res;

}

double newton(const vector<Node>& nodes, double x) {
    int n = nodes.size() - 1;
    vector<vector<double>> divDiff(n + 1, vector<double>(n + 1, 0.0));

    for (int i = 0; i <= n; i++) {
        divDiff[i][0] = nodes[i].fz;
    }

    for (int j = 1; j <= n; j++) {
        for (int i = 0; i <= n - j; i++) {
            divDiff[i][j] = (divDiff[i + 1][j - 1] - divDiff[i][j - 1]) /
                (nodes[i + j].z - nodes[i].z);
        }
    }

    cout << "\nТаблица разделенных разностей:\n";
    cout << "----------------------------------------------------\n";
    cout << setw(10) << "x" << setw(12) << "f" << setw(12) << "f(,)" << setw(12) << "f(,,)" << setw(12) << "f(,,,)" << "\n";
    for (int i = 0; i <= n; i++) {
        cout << setw(10) << fixed << setprecision(6) << nodes[i].z;
        for (int j = 0; j <= n - i; j++) {
            cout << setw(12) << divDiff[i][j];
        }
        cout << "\n";
    }

    double result = divDiff[0][0];
    double term = 1.0;
    for (int i = 1; i <= n; i++) {
        term *= (x - nodes[i - 1].z);
        result += divDiff[0][i] * term;
    }

    return result;
}

int main() {
    setlocale(LC_ALL, "Russian");
    cout << fixed << setprecision(10);

    cout << "\n========================================================\n";
    cout << "        ЗАДАЧА АЛГЕБРАИЧЕСКОГО ИНТЕРПОЛИРОВАНИЯ        \n";
    cout << "========================================================\n";
    cout << "Вариант 2: f(x) = ln(1 + x) - 2x\n";
    cout << "========================================================\n\n";

    int m_plus_1 = inputInt("Введите число значений в таблице (m+1): ");
    double a = inputDouble("Введите левую границу отрезка a: ");
    double b = inputDouble("Введите правую границу отрезка b: ");

    cout << "Выберите тип узлов:\n";
    cout << "1 - Равноотстоящие\n";
    cout << "2 - Случайные\n";
    int nodeType = inputInt("Ваш выбор (1 или 2): ");
    while (nodeType != 1 && nodeType != 2) {
        cout << "Неверный выбор. Повторите: ";
        nodeType = inputInt("");
    }

    int m = m_plus_1 - 1;
    vector<Node> table = generateTable(m, a, b, nodeType);
    printTable(table);
    Result res = generate(0.0, 0.0, 0.0);
    while (true) {
        cout << "\n========================================================\n";
        double x = inputDouble("Введите точку интерполирования x: ");

        int n;
        while (true) {
            std::cout << "Введите степень интерполяционного многочлена n (n <="<<m<<")";
            std::cin >> n;
            if (n <= m) break;
            cout << "Введено недопустимое значение n. Повторите ввод.\n";
        }

        vector<Node> sortedTable = table;
        for (auto& node : sortedTable) {
            node.dist = fabs(node.z - x);
        }

        sort(sortedTable.begin(), sortedTable.end(), compareByDist);
        printSortedTable(sortedTable, x);

        vector<Node> interpNodes(sortedTable.begin(), sortedTable.begin() + n + 1);

        cout << "\nУзлы, используемые для построения P_" << n << "(x):\n";
        for (int i = 0; i <= n; i++) {
            cout << "x_" << i << " = " << interpNodes[i].z << ", f(x_" << i << ") = " << interpNodes[i].fz << "\n";
        }

         res = lagrange(interpNodes, x, res);
        double pL = res.result;
        double errorL = fabs(f(x) - pL);

        double pN = newton(interpNodes, x);
        double errorN = fabs(f(x) - pN);

        cout << "\n========================================================\n";
        cout << "РЕЗУЛЬТАТЫ:\n";
        cout << "--------------------------------------------------------\n";
        cout << "Точное значение f(" << fixed << setprecision(16) << x << ") = " << f(x) << "\n";
        cout << "--------------------------------------------------------\n";
        cout << "Форма Лагранжа:  P_" << n << "L(x) = " << pL << "\n";
        cout << "Абсолютная погрешность: |f(x) - P_" << n << "L(x)| = " << errorL << "\n";
        cout << "Сумма коэффициентов: " << res.li << "\n";
        cout << "Сумма модулей: " << res.abs_li << "\n";
        cout << "--------------------------------------------------------\n";
        cout << "Форма Ньютона:   P_" << n << "N(x) = " << pN << "\n";
        cout << "Абсолютная погрешность: |f(x) - P_" << n << "N(x)| = " << errorN << "\n";
        cout << "========================================================\n";


        bool isTablePoint = false;
        for (const auto& node : table) {
            if (fabs(node.z - x) < 1e-12) {
                isTablePoint = true;
                break;
            }
        }

        cout << "\n--------------------------------------------------------\n";
        cout << "Введите 1, чтобы продолжить с новыми x и n;\n";
        cout << "Введите 0 для выхода из программы: ";
        int choice;
        cin >> choice;
        if (choice == 0) {
            cout << "Программа завершена.\n";
            break;
        }
    }

    return 0;
}