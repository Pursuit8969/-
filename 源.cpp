#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <functional>

using namespace std;

constexpr double PI = 3.14159265358979323846;

// 原函数
double f(double x) {
    return 1.0 / (1.0 + 25.0 * x * x);
}

// 生成等距节点
vector<double> equidistant_nodes(double a, double b, int n) {
    vector<double> nodes;
    nodes.reserve(n + 1);
    double h = (b - a) / n;
    for (int i = 0; i <= n; i++) {
        nodes.push_back(a + i * h);
    }
    return nodes;
}

// 生成Chebyshev节点（用于对比）
vector<double> chebyshev_nodes(double a, double b, int n) {
    vector<double> nodes;
    nodes.reserve(n + 1);
    for (int i = 0; i <= n; i++) {
        double theta = (2.0 * i + 1.0) * PI / (2.0 * n + 2.0);
        nodes.push_back((a + b) / 2.0 + (b - a) / 2.0 * cos(theta));
    }
    sort(nodes.begin(), nodes.end());
    return nodes;
}

// Barycentric Lagrange 插值（数值稳定且多次评估高效）
class BarycentricLagrange {
private:
    vector<double> x_nodes, y_nodes, weights;
    size_t n;

    void compute_weights() {
        weights.assign(n + 1, 1.0);
        for (size_t i = 0; i <= n; ++i) {
            double w = 1.0;
            for (size_t j = 0; j <= n; ++j) {
                if (i != j) {
                    w *= (x_nodes[i] - x_nodes[j]);
                }
            }
            // 防止除以0（重复节点）
            weights[i] = (w == 0.0) ? 0.0 : 1.0 / w;
        }
    }

public:
    BarycentricLagrange(const vector<double>& x, const vector<double>& y)
        : x_nodes(x), y_nodes(y), n(x.size() - 1) {
        compute_weights();
    }

    double evaluate(double x) const {
        // 检查是否恰好在节点上
        for (size_t i = 0; i <= n; ++i) {
            if (x == x_nodes[i]) return y_nodes[i];
        }
        double num = 0.0, den = 0.0;
        for (size_t i = 0; i <= n; ++i) {
            double diff = x - x_nodes[i];
            double term = weights[i] / diff;
            num += term * y_nodes[i];
            den += term;
        }
        return num / den;
    }
};

// Newton 插值：使用一维差商数组并用 Horner 形式评估
class NewtonInterpolation {
private:
    vector<double> x_nodes;
    vector<double> coeff; // 存放 Newton 系数 a0..an
    size_t n;

    void compute_divided_differences(const vector<double>& y_nodes) {
        coeff = y_nodes; // 会被原地修改为差商系数
        // 三角差商表压缩到一维数组
        for (size_t j = 1; j <= n; ++j) {
            for (size_t i = n; i >= j; --i) {
                double denom = x_nodes[i] - x_nodes[i - j];
                // 避免除以零
                if (denom == 0.0) coeff[i] = 0.0;
                else coeff[i] = (coeff[i] - coeff[i - 1]) / denom;
                if (i == j) break; // size_t 不允许 i-- 到负
            }
        }
        // 现在 coeff[0..n] 为 Newton 多项式系数（a0, a1, ...）
    }

public:
    NewtonInterpolation(const vector<double>& x, const vector<double>& y)
        : x_nodes(x), n(x.size() - 1) {
        compute_divided_differences(y);
    }

    double evaluate(double x) const {
        // Horner-like 评估从最高阶开始
        double result = coeff[n];
        for (size_t k = n; k-- > 0;) {
            result = result * (x - x_nodes[k]) + coeff[k];
        }
        return result;
    }
};

// 分段线性插值：使用二分查找定位区间
class PiecewiseLinearInterpolation {
private:
    vector<double> x_nodes, y_nodes;
    size_t n;

public:
    PiecewiseLinearInterpolation(const vector<double>& x, const vector<double>& y)
        : x_nodes(x), y_nodes(y), n(x.size() - 1) {
    }

    double evaluate(double x) const {
        if (x <= x_nodes.front()) return y_nodes.front();
        if (x >= x_nodes.back()) return y_nodes.back();

        auto it = lower_bound(x_nodes.begin(), x_nodes.end(), x);
        size_t idx = distance(x_nodes.begin(), it);
        if (it == x_nodes.end()) return y_nodes.back();
        if (*it == x) return y_nodes[idx];
        // 区间为 [idx-1, idx]
        size_t i = idx - 1;
        double t = (x - x_nodes[i]) / (x_nodes[i + 1] - x_nodes[i]);
        return (1 - t) * y_nodes[i] + t * y_nodes[i + 1];
    }
};

// 三次样条插值（自然边界），改进：预先分配并做除0检查，使用二分查找
class CubicSplineInterpolation {
private:
    vector<double> x_nodes, y_nodes;
    vector<double> a, b, c, d;
    size_t n;

    void compute_spline_coefficients() {
        if (n == 0) return;
        vector<double> h(n), alpha(n + 1);
        for (size_t i = 0; i < n; ++i) h[i] = x_nodes[i + 1] - x_nodes[i];

        // alpha[0] unused, alpha[n] unused for natural spline
        alpha.assign(n + 1, 0.0);
        for (size_t i = 1; i < n; ++i) {
            if (h[i] == 0.0 || h[i - 1] == 0.0) alpha[i] = 0.0;
            else alpha[i] = 3.0 * ((y_nodes[i + 1] - y_nodes[i]) / h[i] - (y_nodes[i] - y_nodes[i - 1]) / h[i - 1]);
        }

        vector<double> l(n + 1), mu(n + 1), z(n + 1);
        l[0] = 1.0; mu[0] = z[0] = 0.0;

        for (size_t i = 1; i < n; ++i) {
            l[i] = 2.0 * (x_nodes[i + 1] - x_nodes[i - 1]) - h[i - 1] * mu[i - 1];
            if (l[i] == 0.0) {
                mu[i] = 0.0;
                z[i] = 0.0;
            }
            else {
                mu[i] = h[i] / l[i];
                z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
            }
        }
        l[n] = 1.0; z[n] = c[n] = 0.0;

        c.assign(n + 1, 0.0);
        for (size_t j = n; j-- > 0;) {
            c[j] = z[j] - mu[j] * c[j + 1];
        }

        b.assign(n, 0.0);
        d.assign(n, 0.0);
        a = y_nodes;
        for (size_t j = 0; j < n; ++j) {
            if (h[j] == 0.0) {
                b[j] = d[j] = 0.0;
            }
            else {
                b[j] = (y_nodes[j + 1] - y_nodes[j]) / h[j] - h[j] * (c[j + 1] + 2.0 * c[j]) / 3.0;
                d[j] = (c[j + 1] - c[j]) / (3.0 * h[j]);
            }
        }
    }

public:
    CubicSplineInterpolation(const vector<double>& x, const vector<double>& y)
        : x_nodes(x), y_nodes(y), n(x.size() - 1) {
        compute_spline_coefficients();
    }

    double evaluate(double x) const {
        if (x <= x_nodes.front()) return y_nodes.front();
        if (x >= x_nodes.back()) return y_nodes.back();

        auto it = lower_bound(x_nodes.begin(), x_nodes.end(), x);
        size_t idx = distance(x_nodes.begin(), it);
        if (it == x_nodes.end()) return y_nodes.back();
        if (*it == x) return y_nodes[idx];
        size_t i = idx - 1;
        double dx = x - x_nodes[i];
        return a[i] + b[i] * dx + c[i] * dx * dx + d[i] * dx * dx * dx;
    }
};

// 计算误差：使用模板以接受任意可调用对象
template<typename ExactFunc, typename ApproxFunc>
double calculate_error(const vector<double>& x_points, ExactFunc exact_func, ApproxFunc approx_func) {
    double max_error = 0.0;
    for (double x : x_points) {
        double exact = exact_func(x);
        double approx = approx_func(x);
        double error = std::abs(exact - approx);
        if (error > max_error) max_error = error;
    }
    return max_error;
}

// 生成测试点
vector<double> generate_test_points(double a, double b, int num_points) {
    vector<double> points;
    points.reserve(num_points);
    double h = (b - a) / (num_points - 1);
    for (int i = 0; i < num_points; i++) {
        points.push_back(a + i * h);
    }
    return points;
}

int main() {
    double a = -5.0, b = 5.0;
    vector<int> n_values = { 2, 4, 6, 8, 10 };
    int num_test_points = 1000;

    vector<double> test_points = generate_test_points(a, b, num_test_points);

    cout << "=== 函数插值比较分析 ===" << endl;
    cout << "函数: f(x) = 1/(1+25x²)" << endl;
    cout << "区间: [" << a << ", " << b << "]" << endl << endl;

    vector<vector<double>> errors(4, vector<double>(n_values.size()));

    for (size_t idx = 0; idx < n_values.size(); idx++) {
        int n = n_values[idx];
        cout << "n = " << n << " 个节点:" << endl;

        vector<double> nodes = equidistant_nodes(a, b, n);
        vector<double> values;
        values.reserve(nodes.size());
        for (double xn : nodes) values.push_back(f(xn));

        BarycentricLagrange lagrange(nodes, values);
        NewtonInterpolation newton(nodes, values);
        PiecewiseLinearInterpolation linear(nodes, values);
        CubicSplineInterpolation spline(nodes, values);

        auto lagrange_wrapper = [&](double x) { return lagrange.evaluate(x); };
        auto newton_wrapper = [&](double x) { return newton.evaluate(x); };
        auto linear_wrapper = [&](double x) { return linear.evaluate(x); };
        auto spline_wrapper = [&](double x) { return spline.evaluate(x); };

        errors[0][idx] = calculate_error(test_points, f, lagrange_wrapper);
        errors[1][idx] = calculate_error(test_points, f, newton_wrapper);
        errors[2][idx] = calculate_error(test_points, f, linear_wrapper);
        errors[3][idx] = calculate_error(test_points, f, spline_wrapper);

        cout << "Barycentric Lagrange 最大误差: " << errors[0][idx] << endl;
        cout << "Newton 插值最大误差:          " << errors[1][idx] << endl;
        cout << "分段线性插值最大误差:         " << errors[2][idx] << endl;
        cout << "三次样条插值最大误差:         " << errors[3][idx] << endl << endl;

        ofstream file("interpolation_n" + to_string(n) + ".dat");
        if (!file.is_open()) {
            cerr << "无法打开文件 interpolation_n" << n << ".dat 进行写入" << endl;
            continue;
        }
        file << fixed << setprecision(6);
        file << "# x f(x) Lagrange Newton Linear Spline" << endl;
        for (double x : test_points) {
            file << x << " " << f(x) << " "
                << lagrange.evaluate(x) << " "
                << newton.evaluate(x) << " "
                << linear.evaluate(x) << " "
                << spline.evaluate(x) << endl;
        }
        file.close();
    }

    cout << "=== 误差分析总结 ===" << endl;
    cout << "n\tLagrange\tNewton\t\t分段线性\t三次样条" << endl;
    for (size_t idx = 0; idx < n_values.size(); idx++) {
        cout << n_values[idx] << "\t";
        cout << scientific << setprecision(2);
        cout << errors[0][idx] << "\t" << errors[1][idx] << "\t"
            << errors[2][idx] << "\t" << errors[3][idx] << endl;
    }

    cout << "\n数据已保存到文件，可以使用gnuplot运行plot_interpolation.gnu生成图形" << endl;
    return 0;
}