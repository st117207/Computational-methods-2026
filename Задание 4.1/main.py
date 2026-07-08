import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve

a, b = 0, 1


def rho(x):
    return x ** 0.25


def mu(j, a, b):
    p = j + 1.25  # j + 0.25 + 1
    return (b ** p - a ** p) / p


def exact_integral_for_func(func):
    def integrand(x):
        return rho(x) * func(x)

    result, _ = quad(integrand, a, b)
    return result


def f0(x):
    return 5 * np.ones_like(x)


def f1(x):
    return 3 * x + 2


def f2(x):
    return 2.5 * x ** 2 - 1.3 * x + 4


def f3(x):
    return 0.25 * x ** 3 - 1.2 * x ** 2 + 4.1 * x - 0.8


def f4(x, coeffs=None):
    if coeffs is None:
        return np.ones_like(x)
    result = np.zeros_like(x)
    for i, c in enumerate(coeffs):
        result += c * (x ** i)
    return result


def f5(x):
    return np.sin(x)


def check_unique_nodes(x_nodes):
    return len(np.unique(x_nodes)) == len(x_nodes)


def build_quadrature(x_nodes, a, b):
    N = len(x_nodes)
    M = np.zeros((N, N))
    for j in range(N):
        for k in range(N):
            M[j, k] = x_nodes[k] ** j
    b_vec = np.array([mu(j, a, b) for j in range(N)])
    A = solve(M, b_vec)
    return A


def approx_integral(A, x_nodes, func, extra_args=None):
    if extra_args is not None:
        return np.sum(A * func(x_nodes, extra_args))
    return np.sum(A * func(x_nodes))


def check_polynomial_accuracy(x_nodes, A, N, a, b):
    print(f"\n{'=' * 70}")
    print(f"ПРОВЕРКА ТОЧНОСТИ ИКФ НА МНОГОЧЛЕНЕ СТЕПЕНИ {N - 1}")
    print(f"{'=' * 70}")

    np.random.seed(123)
    coeffs = np.random.randn(N)

    def test_poly(x):
        result = np.zeros_like(x)
        for i, c in enumerate(coeffs):
            result += c * (x ** i)
        return result

    exact_val = exact_integral_for_func(test_poly)
    approx_val = approx_integral(A, x_nodes, test_poly)
    error = abs(exact_val - approx_val)

    print(f"Многочлен P(x) = ", end="")
    terms = []
    for i, c in enumerate(coeffs):
        if abs(c) > 1e-10:
            sign = "+" if c > 0 and i > 0 else ""
            if i == 0:
                terms.append(f"{c:.4f}")
            elif i == 1:
                terms.append(f"{sign}{c:.4f}*x")
            else:
                terms.append(f"{sign}{c:.4f}*x^{i}")
    print(" ".join(terms))
    print(f"\nТочное значение интеграла:     {exact_val:.12f}")
    print(f"Приближенное значение (ИКФ):   {approx_val:.12f}")
    print(f"Абсолютная погрешность:         {error:.2e}")

    rel_error = error / abs(exact_val) if abs(exact_val) > 1e-15 else float('inf')
    rel_error_percent = rel_error * 100
    print(f"Относительная погрешность:      {rel_error:.2e}  ({rel_error_percent:.4f}%)")
    print(f"{'=' * 70}\n")


def main():
    global a, b

    print("=" * 70)
    print("ИНТЕРПОЛЯЦИОННАЯ КВАДРАТУРНАЯ ФОРМУЛА (ИКФ)")
    print("Вариант 2: ρ(x) = x^(1/4)")
    print("=" * 70)

    print("\nВВОД ГРАНИЦ ИНТЕГРИРОВАНИЯ")
    print("=" * 70)
    while True:
        try:
            a_input = input("Введите левую границу a: ").strip()
            b_input = input("Введите правую границу b: ").strip()
            a = float(a_input)
            b = float(b_input)
            if a >= b:
                print("Ошибка: левая граница должна быть меньше правой!")
                continue
            if a < 0:
                print("Предупреждение: весовая функция x^(1/4) не определена для x < 0")
                proceed = input("Продолжить? (y/n): ").strip().lower()
                if proceed != 'y':
                    continue
            break
        except ValueError:
            print("Ошибка: введите корректные числа!")

    print(f"\nУстановлены границы: a = {a}, b = {b}")
    print(f"Весовая функция: ρ(x) = x^(1/4)")

    while True:
        print("\n" + "=" * 70)
        print("ВЫБОР ФУНКЦИИ ДЛЯ ИНТЕГРИРОВАНИЯ")
        print("=" * 70)
        print("0. f0(x) = 5 (многочлен степени 0)")
        print("1. f1(x) = 3x + 2 (многочлен степени 1)")
        print("2. f2(x) = 2.5x^2 - 1.3x + 4 (многочлен степени 2)")
        print("3. f3(x) = 0.25x^3 - 1.2x^2 + 4.1x - 0.8 (многочлен степени 3)")
        print("4. f4(x) = произвольный многочлен степени N-1")
        print("5. f5(x) = sin(x) (функция из варианта)")
        print("6. Выйти из программы")
        print("-" * 70)

        func_choice = input("Ваш выбор (0-6): ").strip()

        if func_choice == '6':
            print("\nПрограмма завершена.")
            break

        if func_choice not in ['0', '1', '2', '3', '4', '5']:
            print("\nОшибка: введите число от 0 до 6")
            input("Нажмите Enter для продолжения...")
            continue

        print("\n" + "=" * 70)
        print("ВВОД ПАРАМЕТРОВ ИКФ")
        print("=" * 70)

        while True:
            try:
                N = int(input("Введите количество узлов N: "))
                if N < 1:
                    print("Ошибка: N должно быть >= 1")
                    continue

                print(f"Введите {N} узлов x_k (через пробел):")
                x_input = input().strip().split()
                x_nodes = np.array([float(x) for x in x_input])

                if len(x_nodes) != N:
                    print(f"Ошибка: ожидается {N} узлов, получено {len(x_nodes)}")
                    continue

                # Проверка на отрицательные узлы (для веса x^(1/4))
                if np.any(x_nodes < 0):
                    print("Ошибка: для веса ρ(x) = x^(1/4) узлы не могут быть отрицательными!")
                    print(f"Отрицательные узлы: {x_nodes[x_nodes < 0]}")
                    continue

                if not check_unique_nodes(x_nodes):
                    print("Ошибка: узлы должны быть попарно различны!")
                    print(f"Введены узлы: {x_nodes}")
                    print("Пожалуйста, введите узлы заново.")
                    continue

                break

            except ValueError:
                print("Ошибка: введите корректные числа")
                continue

        try:
            A = build_quadrature(x_nodes, a, b)
        except np.linalg.LinAlgError:
            print("\nОшибка: не удалось построить ИКФ. Матрица вырождена.")
            input("Нажмите Enter для продолжения...")
            continue
        print("Моменты:")
        for k in range(N):
            print(mu(k,a,b))
        print(f"\nПостроена ИКФ с узлами:")
        for k in range(N):
            print(f"  x_{k + 1} = {x_nodes[k]:.8f}, A_{k + 1} = {A[k]:.8f}")

        check_polynomial_accuracy(x_nodes, A, N, a, b)

        print("=" * 70)
        print("РЕЗУЛЬТАТ ВЫЧИСЛЕНИЯ ИНТЕГРАЛА")
        print("=" * 70)

        if func_choice == '0':
            func = f0
            func_name = "f0(x) = 5"
            exact_val = exact_integral_for_func(func)
            approx_val = approx_integral(A, x_nodes, func)

        elif func_choice == '1':
            func = f1
            func_name = "f1(x) = 3x + 2"
            exact_val = exact_integral_for_func(func)
            approx_val = approx_integral(A, x_nodes, func)

        elif func_choice == '2':
            func = f2
            func_name = "f2(x) = 2.5x^2 - 1.3x + 4"
            exact_val = exact_integral_for_func(func)
            approx_val = approx_integral(A, x_nodes, func)

        elif func_choice == '3':
            func = f3
            func_name = "f3(x) = 0.25x^3 - 1.2x^2 + 4.1x - 0.8"
            exact_val = exact_integral_for_func(func)
            approx_val = approx_integral(A, x_nodes, func)

        elif func_choice == '4':
            np.random.seed(123)
            coeffs = np.random.randn(N)

            func_name = f"f4(x) = произвольный многочлен степени {N - 1}"

            terms = []
            for i, c in enumerate(coeffs):
                if abs(c) > 1e-10:
                    sign = "+" if c > 0 and i > 0 else ""
                    if i == 0:
                        terms.append(f"{c:.4f}")
                    elif i == 1:
                        terms.append(f"{sign}{c:.4f}*x")
                    else:
                        terms.append(f"{sign}{c:.4f}*x^{i}")
            print(f"P(x) = " + " ".join(terms))
            print()

            def f4_with_coeffs(x):
                return f4(x, coeffs)

            exact_val = exact_integral_for_func(f4_with_coeffs)
            approx_val = approx_integral(A, x_nodes, f4_with_coeffs)

        elif func_choice == '5':
            func = f5
            func_name = "f5(x) = sin(x)"
            exact_val = exact_integral_for_func(func)
            approx_val = approx_integral(A, x_nodes, func)

        abs_err = abs(exact_val - approx_val)
        rel_err = abs_err / abs(exact_val) if abs(exact_val) > 1e-15 else float('inf')
        rel_err_percent = rel_err * 100

        print(f"Функция: {func_name}")
        print(f"\nТочное значение интеграла:     {exact_val:.12f}")
        print(f"Приближенное значение (ИКФ):   {approx_val:.12f}")
        print(f"Абсолютная погрешность:         {abs_err:.2e}")
        print(f"Относительная погрешность:      {rel_err:.2e}  ({rel_err_percent:.4f}%)")
        print("=" * 70)

        print("\nХотите выбрать другую функцию?")
        choice = input("(y - да / любой символ - выход): ").strip().lower()
        if choice != 'y':
            print("\nПрограмма завершена.")
            break


if __name__ == "__main__":
    main()