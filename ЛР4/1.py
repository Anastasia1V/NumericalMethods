import math
import matplotlib.pyplot as plt


GRAPH_FILE = '1.png'
X0 = 1
XN = 2
Y0 = 1 + math.exp(1 / 2)
Z0 = -1


def f(x, y, z):
    return z


def g(x, y, z):
    return (x * (x ** 2 - 1) * z + (x ** 2 + 1) * y) / (x ** 2)


def exact_solution(x):
    return (1 / x) * (1 + math.exp(x ** 2 / 2))


def euler_method(h):
    n = round((XN - X0) / h)
    x = [X0 + i * h for i in range(n + 1)]
    y = [0] * (n + 1)
    z = [0] * (n + 1)
    y[0] = Y0
    z[0] = Z0
    for i in range(n):
        y[i + 1] = y[i] + h * f(x[i], y[i], z[i])
        z[i + 1] = z[i] + h * g(x[i], y[i], z[i])
    return x, y


def runge_kutta_4_with_z(h):
    n = round((XN - X0) / h)
    x = [X0 + i * h for i in range(n + 1)]
    y = [0] * (n + 1)
    z = [0] * (n + 1)
    y[0] = Y0
    z[0] = Z0
    for i in range(n):
        k1 = h * f(x[i], y[i], z[i])
        l1 = h * g(x[i], y[i], z[i])
        k2 = h * f(x[i] + h / 2, y[i] + k1 / 2, z[i] + l1 / 2)
        l2 = h * g(x[i] + h / 2, y[i] + k1 / 2, z[i] + l1 / 2)
        k3 = h * f(x[i] + h / 2, y[i] + k2 / 2, z[i] + l2 / 2)
        l3 = h * g(x[i] + h / 2, y[i] + k2 / 2, z[i] + l2 / 2)
        k4 = h * f(x[i] + h, y[i] + k3, z[i] + l3)
        l4 = h * g(x[i] + h, y[i] + k3, z[i] + l3)
        y[i + 1] = y[i] + (k1 + 2 * k2 + 2 * k3 + k4) / 6
        z[i + 1] = z[i] + (l1 + 2 * l2 + 2 * l3 + l4) / 6
    return x, y, z


def runge_kutta_4(h):
    x, y, _ = runge_kutta_4_with_z(h)
    return x, y


def adams_method(h):
    n = round((XN - X0) / h)
    x, y, z = runge_kutta_4_with_z(h)
    for i in range(3, n):
        f0 = f(x[i], y[i], z[i])
        f1 = f(x[i - 1], y[i - 1], z[i - 1])
        f2 = f(x[i - 2], y[i - 2], z[i - 2])
        f3 = f(x[i - 3], y[i - 3], z[i - 3])
        y[i + 1] = y[i] + (h / 24.0) * (55 * f0 - 59 * f1 + 37 * f2 - 9 * f3)
        g0 = g(x[i], y[i], z[i])
        g1 = g(x[i - 1], y[i - 1], z[i - 1])
        g2 = g(x[i - 2], y[i - 2], z[i - 2])
        g3 = g(x[i - 3], y[i - 3], z[i - 3])
        z[i + 1] = z[i] + (h / 24.0) * (55 * g0 - 59 * g1 + 37 * g2 - 9 * g3)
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


def draw_graph(h):
    x_e, y_e = euler_method(h)
    x_r, y_r = runge_kutta_4(h)
    x_a, y_a = adams_method(h)
    left_border = X0
    right_border = XN
    points_count = 1000
    list_x = list()
    for i in range(points_count + 1):
        x = left_border + (right_border - left_border) * i / points_count
        list_x.append(x)
    list_y = list()
    for x in list_x:
        list_y.append(exact_solution(x))
    figure, axes = plt.subplots(figsize=(10, 7))
    axes.plot(list_x, list_y, color='tab:blue', label='Точное решение')
    label_e = f'Метод Эйлера, шаг={h}'
    label_r = f'Метод Рунге-Кутты, шаг={h}'
    label_a = f'Метод Адамса, шаг={h}'
    axes.scatter(x_e, y_e, color='tab:orange', zorder=4, label=label_e)
    axes.scatter(x_r, y_r, color='tab:green', zorder=4, label=label_r)
    axes.scatter(x_a, y_a, color='tab:red', zorder=4, label=label_a)
    axes.set_title('Задача Коши')
    axes.set_xlabel('x')
    axes.set_ylabel('y')
    axes.grid(True)
    axes.legend()
    figure.tight_layout()
    figure.savefig(GRAPH_FILE)
    plt.close(figure)


def main():
    try:
        with open('input1.txt', 'r', encoding='utf-8') as file:
            h = float(file.read().strip())
    except FileNotFoundError:
        raise FileNotFoundError('Отсутствует input1.txt')
    except Exception as e:
        raise ValueError(f'Некорректный input1.txt: {e}')
    draw_graph(h)
    with open('output1.txt', 'w', encoding='utf-8') as file:
        file.write(f'h = {h}\n\n')
        x, y = euler_method(h)
        file.write('Метод Эйлера\n')
        file.write('i  x_i  y_i  y_точное  погрешность\n')
        for i in range(len(x)):
            exact = exact_solution(x[i])
            file.write(f'{i}  {x[i]:.4g}  {y[i]:.4g}  ')
            file.write(f'{exact:.4g}  {abs(y[i] - exact):.4g}\n')
        file.write('\nОценка погрешности по Рунге-Ромбергу\n')
        file.write('i  x_i  R  y_уточнённое\n')
        r_table = runge_romberg(euler_method, h, 1)
        for i in range(len(r_table)):
            xi = r_table[i][0]
            r = r_table[i][1]
            y_ref = r_table[i][2]
            file.write(f'{i * 2}  {xi:.4g}  {r:.4g}  {y_ref:.4g}\n')
        file.write('\n')
        x, y = runge_kutta_4(h)
        file.write('Метод Рунге-Кутты 4-го порядка\n')
        file.write('i  x_i  y_i  y_точное  погрешность\n')
        for i in range(len(x)):
            exact = exact_solution(x[i])
            file.write(f'{i}  {x[i]:.4g}  {y[i]:.4g}  ')
            file.write(f'{exact:.4g}  {abs(y[i] - exact):.4g}\n')
        file.write('\nОценка погрешности по Рунге-Ромбергу\n')
        file.write('i  x_i  R  y_уточнённое\n')
        r_table = runge_romberg(runge_kutta_4, h, 4)
        for i in range(len(r_table)):
            xi = r_table[i][0]
            r = r_table[i][1]
            y_ref = r_table[i][2]
            file.write(f'{i * 2}  {xi:.5g}  {r:.5g}  {y_ref:.5g}\n')
        file.write('\n')
        x, y = adams_method(h)
        file.write('Метод Адамса 4-го порядка\n')
        file.write('i  x_i  y_i  y_точное  погрешность\n')
        for i in range(len(x)):
            exact = exact_solution(x[i])
            file.write(f'{i}  {x[i]:.4g}  {y[i]:.4g}  ')
            file.write(f'{exact:.4g}  {abs(y[i] - exact):.4g}\n')
        file.write('\nОценка погрешности по Рунге-Ромбергу\n')
        file.write('i  x_i  R  y_уточнённое\n')
        r_table = runge_romberg(adams_method, h, 4)
        for i in range(len(r_table)):
            xi = r_table[i][0]
            r = r_table[i][1]
            y_ref = r_table[i][2]
            file.write(f'{i * 2}  {xi:.5g}  {r:.5g}  {y_ref:.5g}\n')


if __name__ == '__main__':
    main()
