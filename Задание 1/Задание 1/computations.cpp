#include <iostream>
#include <cmath>
#include <vector>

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


double sphereFunction(double d, double r, double rho) {
    return d * d * d - 3 * d * d * r + 4 * r * r * r * rho;
}

double sphereDerivative(double d, double r) {
    return 3 * d * d - 6 * d * r;
}

double modifiedNewtonSphere(double r, double rho, double eps) {
    double a = 0.0;
    double b = 2.0 * r;

    double fa = sphereFunction(a, r, rho);
    double fb = sphereFunction(b, r, rho);

    if (fa * fb > 0) {
        return -1.0; 
    }

    
    double x = (a + b) / 2.0;

    
    double df_fixed = sphereDerivative(x, r);

   
    if (std::abs(df_fixed) < 1e-15) {
        return -1.0;  
    }

    std::vector<double> approximations;
    approximations.push_back(x);

    double x_prev;
    int iter = 0;

    do {
        x_prev = x;
        double fx = sphereFunction(x, r, rho);

        x = x - fx / df_fixed;


        if (x < 0) x = 0;
        if (x > 2 * r) x = 2 * r;

        approximations.push_back(x);
        iter++;

    } while (std::abs(x - x_prev) > eps &&
        std::abs(sphereFunction(x, r, rho)) > eps &&
        iter < 10000);

    return x;
}

double function(double x) {
    return pow(2.0, -x) - sin(x);
}

double derivative(double x) {
    return -pow(2.0, -x) * log(2.0) - cos(x);
}

struct MethodResult {
    double root;
    int iterations;
    double error;       
    double residual;     
    std::vector<double> approximations;
};

MethodResult bisectionMethod(double a, double b, double eps) {
    MethodResult result;
    result.approximations.clear();

    double fa = function(a);
    double fb = function(b);

    if (fa * fb > 0) {
        std::cout << "Ошибка: функция не меняет знак на отрезке\n";
        return result;
    }

    double c;
    int iter = 0;

    while ((b - a) / 2.0 > eps && iter < 10000) {
        c = (a + b) / 2.0;
        double fc = function(c);
        result.approximations.push_back(c);

        if (fc == 0.0) break;

        if (fa * fc < 0) {
            b = c;
            fb = fc;
        }
        else {
            a = c;
            fa = fc;
        }
        iter++;
    }

    result.root = (a + b) / 2.0;
    result.iterations = iter;
    result.error = (b - a);
    result.residual = fabs(function(result.root));

    return result;
}


MethodResult newtonMethod(double a, double b, double eps) {
    MethodResult result;
    result.approximations.clear();

    double x = (a + b) / 2.0; 
    result.approximations.push_back(x);

    double x_prev;
    int iter = 0;

    do {
        x_prev = x;
        double fx = function(x);
        double fpx = derivative(x);

        if (fabs(fpx) < 1e-15) {
            std::cout << "Ошибка: производная близка к нулю\n";
            return result;
        }

        x = x - fx / fpx;
        result.approximations.push_back(x);
        iter++;

    } while (fabs(x - x_prev) > eps || fabs(function(x)) > eps);

    result.root = x;
    result.iterations = iter;
    result.error = fabs(x - x_prev);
    result.residual = fabs(function(x));

    return result;
}


MethodResult modifiedNewtonMethod(double a, double b, double eps) {
    MethodResult result;
    result.approximations.clear();

    double x = (a + b) / 2.0;
    result.approximations.push_back(x);

    double fpx0 = derivative(x); 

    if (fabs(fpx0) < 1e-15) {
        std::cout << "Ошибка: производная близка к нулю\n";
        return result;
    }

    double x_prev;
    int iter = 0;

    do {
        x_prev = x;
        double fx = function(x);
        x = x - fx / fpx0;
        result.approximations.push_back(x);
        iter++;

    } while (fabs(x - x_prev) > eps || fabs(function(x)) > eps);

    result.root = x;
    result.iterations = iter;
    result.error = fabs(x - x_prev);
    result.residual = fabs(function(x));

    return result;
}


MethodResult secantMethod(double a, double b, double eps) {
    MethodResult result;
    result.approximations.clear();

    double x0 = a;
    double x1 = b;
    result.approximations.push_back(x0);
    result.approximations.push_back(x1);

    double x2;
    int iter = 0;

    do {
        double f0 = function(x0);
        double f1 = function(x1);

        if (fabs(f1 - f0) < 1e-15) {
            std::cout << "Ошибка: разность значений функции близка к нулю\n";
            return result;
        }

        x2 = x1 - f1 * (x1 - x0) / (f1 - f0);

        x0 = x1;
        x1 = x2;
        result.approximations.push_back(x1);
        iter++;

    } while (fabs(x1 - x0) > eps || fabs(function(x1)) > eps);

    result.root = x1;
    result.iterations = iter;
    result.error = fabs(x1 - x0);
    result.residual = fabs(function(x1));

    return result;
}


std::vector<std::pair<double, double>> separateRoots(double A, double B, int N) {
    std::vector<std::pair<double, double>> intervals;
    double h = (B - A) / N;
    const double EPS = 1e-12; 

    std::cout << "\n--- ОТДЕЛЕНИЕ КОРНЕЙ ---\n";
    std::cout << "Отрезок [" << A << ", " << B << "], шаг h = " << h << "\n";
    std::cout << "----------------------------------------\n";

    double x_prev = A;
    double f_prev = function(x_prev);


    if (std::abs(f_prev) < EPS) {
        intervals.push_back({ x_prev, x_prev });
        std::cout << "Отрезок " << intervals.size() << ": ["
            << x_prev << ", " << x_prev << "] (корень в точке A)\n";
    }

    for (int i = 1; i <= N; i++) {
        double x_curr = A + i * h;
        double f_curr = function(x_curr);

        if (f_prev * f_curr < 0) {
            intervals.push_back({ x_prev, x_curr });
            std::cout << "Отрезок " << intervals.size() << ": ["
                << x_prev << ", " << x_curr << "]\n";
        }
        else if (std::abs(f_curr) < EPS) {
            intervals.push_back({ x_curr, x_curr });
            std::cout << "Отрезок " << intervals.size() << ": ["
                << x_curr << ", " << x_curr << "] (корень в точке)\n";
        }

        x_prev = x_curr;
        f_prev = f_curr;
    }

    std::cout << "----------------------------------------\n";
    std::cout << "Найдено отрезков: " << intervals.size() << "\n";

    return intervals;
}