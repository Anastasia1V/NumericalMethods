import math
import matplotlib.pyplot as plt


GRAPH_FILE = '2.png'
A = 1
B = 2
Y_A = 1 + 4 * math.log(2)
Y_B = -1 + 3 * math.log(3)


def p(x):
    return 0


def q(x):
    return -2 / (x ** 2 * (x + 1))


def f(x):
    return 0


def exact_solution(x):
    return -x + 2 / x + (2 * (x + 1) / x) * math.log(x + 1)


def first_derivative(x, y, z):
    return z


def second_derivative(x, y, z):
    return f(x) - p(x) * z - q(x) * y


def runge_kutta(h, eta):
    n = round((B - A) / h)
    x = [A + i * h for i in range(n + 1)]
    y = [0] * (n + 1)
    z = [0] * (n + 1)
    y[0] = Y_A
    z[0] = eta
    for i in range(n):
        k1 = h * first_derivative(x[i], y[i], z[i])
        l1 = h * second_derivative(x[i], y[i], z[i])
        k2 = h * first_derivative(x[i] + h / 2, y[i] + k1 / 2, z[i] + l1 / 2)
        l2 = h * second_derivative(x[i] + h / 2, y[i] + k1 / 2, z[i] + l1 / 2)
        k3 = h * first_derivative(x[i] + h / 2, y[i] + k2 / 2, z[i] + l2 / 2)
        l3 = h * second_derivative(x[i] + h / 2, y[i] + k2 / 2, z[i] + l2 / 2)
        k4 = h * first_derivative(x[i] + h, y[i] + k3, z[i] + l3)
        l4 = h * second_derivative(x[i] + h, y[i] + k3, z[i] + l3)
        y[i + 1] = y[i] + (k1 + 2 * k2 + 2 * k3 + k4) / 6
        z[i + 1] = z[i] + (l1 + 2 * l2 + 2 * l3 + l4) / 6
    return x, y


def shooting_method(h):
    eta0 = 0
    eta1 = 1
    _, y0 = runge_kutta(h, eta0)
    _, y1 = runge_kutta(h, eta1)
    phi0 = y0[-1] - Y_B
    phi1 = y1[-1] - Y_B
    for _ in range(100):
        if abs(phi1) < 1e-7:
            break
        if phi1 == phi0:
            raise ValueError('Знаменатель равен нулю')
        eta2 = eta1 - (eta1 - eta0) / (phi1 - phi0) * phi1
        eta0 = eta1
        eta1 = eta2
        phi0 = phi1
        _, y1 = runge_kutta(h, eta1)
        phi1 = y1[-1] - Y_B
    x, y = runge_kutta(h, eta1)
    return x, y


def matrix_algorithm(a, b, c, d):
    n = len(d)
    alpha = [0.0] * n
    beta = [0.0] * n
    x = [0.0] * n
    alpha[0] = -c[0] / b[0]
    beta[0] = d[0] / b[0]
    for i in range(1, n - 1):
        denominator = b[i] + a[i] * alpha[i - 1]
        alpha[i] = -c[i] / denominator
        beta[i] = (d[i] - a[i] * beta[i - 1]) / denominator
    denominator = b[n - 1] + a[n - 1] * alpha[n - 2]
    beta[n - 1] = (d[n - 1] - a[n - 1] * beta[n - 2]) / denominator
    x[n - 1] = beta[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = alpha[i] * x[i + 1] + beta[i]
    return x


def finite_difference_method(h):
    n = round((B - A) / h)
    x = [A + i * h for i in range(n + 1)]
    a = [0] * (n - 1)
    b = [0] * (n - 1)
    c = [0] * (n - 1)
    d = [0] * (n - 1)
    for i in range(1, n):
        a[i - 1] = 1 - p(x[i]) * h / 2
        b[i - 1] = -2 + h ** 2 * q(x[i])
        c[i - 1] = 1 + p(x[i]) * h / 2
        d[i - 1] = h ** 2 * f(x[i])
    d[0] -= a[0] * Y_A
    d[-1] -= c[-1] * Y_B
    y_inner = matrix_algorithm(a, b, c, d)
    y = [Y_A] + y_inner + [Y_B]
    return x, y


def runge_romberg(method, h, p):
    x_h, y_h = method(h)
    x_2h, y_2h = method(2 * h)
    r_table = list()
    for i in range(len(x_2h)):
        index_h = i * 2
        r = (y_h[index_h] - y_2h[i]) / (2 ** p - 1)
        r_table.append((x_h[index_h], r, y_h[index_h] + r))
    return r_table


def draw_graph():
    left_border = A
    right_border = B
    points_count = 1000
    list_x = list()
    for i in range(points_count + 1):
        x = left_border + (right_border - left_border) * i / points_count
        list_x.append(x)
    list_y = list()
    for x in list_x:
        list_y.append(exact_solution(x))
    x_s1, y_s1 = shooting_method(0.1)
    x_s2, y_s2 = shooting_method(0.05)
    x_f1, y_f1 = finite_difference_method(0.1)
    x_f2, y_f2 = finite_difference_method(0.05)
    figure, axes = plt.subplots(figsize=(10, 7))
    axes.plot(list_x, list_y, color='tab:blue', label='Точное решение')
    label_sh_1 = 'Метод стрельбы, шаг=0.1'
    label_sh_2 = 'Метод стрельбы, шаг=0.05'
    label_fin_d_1 = 'Конечно-разностный метод, шаг=0.1'
    label_fin_d_2 = 'Конечно-разностный метод, шаг=0.05'
    axes.scatter(x_s1, y_s1, color='tab:blue', zorder=4, label=label_sh_1)
    axes.scatter(x_s2, y_s2, color='tab:orange', zorder=4, label=label_sh_2)
    axes.scatter(x_f1, y_f1, color='tab:green', zorder=4, label=label_fin_d_1)
    axes.scatter(x_f2, y_f2, color='tab:red', zorder=4, label=label_fin_d_2)
    axes.set_title('Краевая задача')
    axes.set_xlabel('x')
    axes.set_ylabel('y')
    axes.grid(True)
    axes.legend()
    figure.tight_layout()
    figure.savefig(GRAPH_FILE)
    plt.close(figure)


def main():
    try:
        with open('input2.txt', 'r', encoding='utf-8') as file:
            h = float(file.read().strip())
    except FileNotFoundError:
        raise FileNotFoundError('Отсутствует input2.txt')
    except Exception as e:
        raise ValueError(f'Некорректный input2.txt: {e}')
    draw_graph()
    with open('output2.txt', 'w', encoding='utf-8') as file:
        file.write(f'h = {h}\n\n')
        x, y = shooting_method(h)
        file.write('Метод стрельбы\n')
        file.write('i  x_i  y_i  y_точное  погрешность\n')
        for i in range(len(x)):
            exact = exact_solution(x[i])
            file.write(f'{i}  {x[i]:.4g}  {y[i]:.4g}  ')
            file.write(f'{exact:.4g}  {abs(y[i] - exact):.4g}\n')
        file.write('\nОценка погрешности по Рунге-Ромбергу\n')
        file.write('i  x_i  R  y_уточнённое\n')
        r_table = runge_romberg(shooting_method, h, 4)
        for i in range(len(r_table)):
            xi = r_table[i][0]
            r = r_table[i][1]
            y_ref = r_table[i][2]
            file.write(f'{i * 2}  {xi:.4g}  {r:.4g}  {y_ref:.4g}\n')
        file.write('\n')
        x, y = finite_difference_method(h)
        file.write('Конечно-разностный метод\n')
        file.write('i  x_i  y_i  y_точное  погрешность\n')
        for i in range(len(x)):
            exact = exact_solution(x[i])
            file.write(f'{i}  {x[i]:.4g}  {y[i]:.4g}  ')
            file.write(f'{exact:.4g}  {abs(y[i] - exact):.4g}\n')
        file.write('\nОценка погрешности по Рунге-Ромбергу\n')
        file.write('i  x_i  R  y_уточнённое\n')
        r_table = runge_romberg(finite_difference_method, h, 2)
        for i in range(len(r_table)):
            xi = r_table[i][0]
            r = r_table[i][1]
            y_ref = r_table[i][2]
            file.write(f'{i * 2}  {xi:.4g}  {r:.4g}  {y_ref:.4g}\n')


if __name__ == '__main__':
    main()
