// Сеточная неопределённость взвешенным методом наименьших квадратов.
// Формулы: L. Eça, M. Hoekstra, Journal of Computational Physics 262 (2014) 104–130.
//
// Веса, приложение B.1, уравнение (16):
//   w_i = (1/h_i) / sum_j(1/h_j),   sum w_i = 1,   nw_i = n_g * w_i.
// Одночлен с неизвестным порядком, (12) и B.2:
//   φ = φ_0 + α h^p,   σ_RE по (n_g - 3).
// Первый и второй порядок, (13), (14), B.3, B.4:
//   φ = φ_0 + α h,   φ = φ_0 + α h^2,   σ по (n_g - 2).
// Два члена, (15), B.5:
//   φ = φ_0 + α_1 h + α_2 h^2,   σ_12 по (n_g - 3).
// Неопределённость, раздел 3 и приложение A, (18)–(21).
//
// Наблюдаемый порядок p — аргумент минимума S^w_RE, он из данных.
// Формальный порядок схемы задан первым: в статье верхняя граница
// приёмки δ_RE равна формальному порядку (для их схем это 2).
// Поэтому здесь δ_RE принимается при 0.5 ≤ p ≤ 1. Выше единицы
// погрешность считается по δ_1 = α h, а не по δ_2 = α h^2.
//
// Сборка: g++ -std=c++14 -Wall -Wextra -Wpedantic -O2 -o grid_uncertainty grid_uncertainty.cpp
//         ./grid_uncertainty              встроенный ряд
//         ./grid_uncertainty series.txt   пары «h  phi», по одной на строку
//         ./grid_uncertainty --self-test

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

struct Sample {
    double h;
    double phi;
};

enum class Model { RE, Order1, Order2, TwoTerm };

struct Fit {
    bool ok;
    Model model;
    double phi0;
    double alpha1;
    double alpha2;
    double p;
    double sigma;
    double sse;
};

struct Procedure {
    bool ok;
    Fit re;
    Fit selected;
    std::vector<Fit> candidates;
    double delta_phi;
    double safety;
    bool sigma_below_range;
    bool order_positive;
    std::string reason;
};

std::string model_description(Model model) {
    switch (model) {
    case Model::RE:
        return "delta_RE: phi = phi0 + alpha * h^p";
    case Model::Order1:
        return "delta_1:  phi = phi0 + alpha * h";
    case Model::Order2:
        return "delta_2:  phi = phi0 + alpha * h^2";
    case Model::TwoTerm:
        return "delta_12: phi = phi0 + alpha1 * h + alpha2 * h^2";
    }
    return "?";
}

Fit failed_fit(Model model) {
    Fit fit;
    fit.ok = false;
    fit.model = model;
    fit.phi0 = std::numeric_limits<double>::quiet_NaN();
    fit.alpha1 = std::numeric_limits<double>::quiet_NaN();
    fit.alpha2 = 0.0;
    fit.p = std::numeric_limits<double>::quiet_NaN();
    fit.sigma = std::numeric_limits<double>::infinity();
    fit.sse = std::numeric_limits<double>::infinity();
    return fit;
}

bool finite_number(double value) {
    return std::isfinite(value);
}

std::vector<double> weights_from(const std::vector<Sample>& samples) {
    // Уравнение (16): более мелкой сетке (меньшему h) соответствует больший вес.
    double sum_inv = 0.0;
    for (std::size_t i = 0; i < samples.size(); ++i) {
        sum_inv += 1.0 / samples[i].h;
    }
    std::vector<double> weight(samples.size(), 0.0);
    for (std::size_t i = 0; i < samples.size(); ++i) {
        weight[i] = (1.0 / samples[i].h) / sum_inv;
    }
    return weight;
}

double geometric_reference(const std::vector<Sample>& samples) {
    double sum_log = 0.0;
    for (std::size_t i = 0; i < samples.size(); ++i) {
        sum_log += std::log(samples[i].h);
    }
    return std::exp(sum_log / static_cast<double>(samples.size()));
}

bool solve_linear(std::vector<double>& matrix, int n, std::vector<double>& rhs) {
    // matrix хранится по строкам, размер n*n. Частичный выбор главного элемента.
    for (int k = 0; k < n; ++k) {
        int pivot = k;
        double pivot_abs = std::abs(matrix[k * n + k]);
        for (int r = k + 1; r < n; ++r) {
            const double value = std::abs(matrix[r * n + k]);
            if (value > pivot_abs) {
                pivot_abs = value;
                pivot = r;
            }
        }
        double row_scale = 0.0;
        for (int c = 0; c < n; ++c) {
            row_scale = std::max(row_scale, std::abs(matrix[pivot * n + c]));
        }
        if (!(pivot_abs > 1e-14 * std::max(1.0, row_scale))) {
            return false;
        }
        if (pivot != k) {
            for (int c = 0; c < n; ++c) {
                std::swap(matrix[k * n + c], matrix[pivot * n + c]);
            }
            std::swap(rhs[k], rhs[pivot]);
        }
        const double diag = matrix[k * n + k];
        for (int r = k + 1; r < n; ++r) {
            const double factor = matrix[r * n + k] / diag;
            matrix[r * n + k] = 0.0;
            for (int c = k + 1; c < n; ++c) {
                matrix[r * n + c] -= factor * matrix[k * n + c];
            }
            rhs[r] -= factor * rhs[k];
        }
    }
    for (int k = n - 1; k >= 0; --k) {
        double sum = rhs[k];
        for (int c = k + 1; c < n; ++c) {
            sum -= matrix[k * n + c] * rhs[c];
        }
        rhs[k] = sum / matrix[k * n + k];
    }
    return true;
}

double scatter_sigma(const std::vector<double>& weight, const std::vector<double>& residual, int dof) {
    // σ = sqrt( sum(nw_i * r_i^2) / dof ),  nw_i = n_g * w_i. Приложения B.2–B.5.
    if (dof <= 0) {
        return std::numeric_limits<double>::infinity();
    }
    const double n = static_cast<double>(weight.size());
    double accum = 0.0;
    for (std::size_t i = 0; i < weight.size(); ++i) {
        accum += n * weight[i] * residual[i] * residual[i];
    }
    if (accum < 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    return std::sqrt(accum / static_cast<double>(dof));
}

Fit fit_power(const std::vector<Sample>& samples, const std::vector<double>& weight, double p, Model model) {
    // Взвешенный одночлен: φ = φ_0 + α h^p.
    // Для устойчивости считается β в базисе (h/h_ref)^p, затем α = β / h_ref^p.
    // Это та же модель, что в B.2–B.4: β (h/h_ref)^p = α h^p.
    const int n = static_cast<int>(samples.size());
    const int dof = (model == Model::RE) ? n - 3 : n - 2;
    if (dof <= 0 || !finite_number(p) || p == 0.0) {
        return failed_fit(model);
    }
    const double h_ref = geometric_reference(samples);
    const double h_ref_p = std::pow(h_ref, p);
    if (!finite_number(h_ref_p) || h_ref_p == 0.0) {
        return failed_fit(model);
    }

    double sw = 0.0;
    double swx = 0.0;
    double swx2 = 0.0;
    double swy = 0.0;
    double swxy = 0.0;
    for (int i = 0; i < n; ++i) {
        const double x = std::pow(samples[i].h / h_ref, p);
        if (!finite_number(x)) {
            return failed_fit(model);
        }
        const double wi = weight[i];
        sw += wi;
        swx += wi * x;
        swx2 += wi * x * x;
        swy += wi * samples[i].phi;
        swxy += wi * samples[i].phi * x;
    }
    // Нормальные уравнения B.3/B.4 (при p = 1 и p = 2) и линейная часть B.2.
    // При sum w = 1 элемент (1,1) равен 1, как в статье.
    const double det = sw * swx2 - swx * swx;
    const double scale = std::max(std::abs(sw * swx2), swx * swx);
    if (!finite_number(det) || !(std::abs(det) > 1e-14 * std::max(1.0, scale))) {
        return failed_fit(model);
    }
    const double phi0 = (swy * swx2 - swx * swxy) / det;
    const double beta = (sw * swxy - swy * swx) / det;
    const double alpha = beta / h_ref_p;
    if (!finite_number(phi0) || !finite_number(alpha)) {
        return failed_fit(model);
    }

    std::vector<double> residual(samples.size(), 0.0);
    double sse = 0.0;
    for (int i = 0; i < n; ++i) {
        const double x = std::pow(samples[i].h / h_ref, p);
        const double fitted = phi0 + beta * x;
        residual[i] = samples[i].phi - fitted;
        sse += weight[i] * residual[i] * residual[i];
    }
    const double sigma = scatter_sigma(weight, residual, dof);
    if (!finite_number(sigma) || !finite_number(sse)) {
        return failed_fit(model);
    }

    Fit fit;
    fit.ok = true;
    fit.model = model;
    fit.phi0 = phi0;
    fit.alpha1 = alpha;
    fit.alpha2 = 0.0;
    fit.p = p;
    fit.sigma = sigma;
    fit.sse = sse;
    return fit;
}

Fit fit_two_term(const std::vector<Sample>& samples, const std::vector<double>& weight) {
    // Приложение B.5: φ = φ_0 + α_1 h + α_2 h^2.
    const int n = static_cast<int>(samples.size());
    if (n < 4) {
        return failed_fit(Model::TwoTerm);
    }
    const double h_ref = geometric_reference(samples);
    std::vector<double> matrix(9, 0.0);
    std::vector<double> rhs(3, 0.0);
    for (int i = 0; i < n; ++i) {
        const double x = samples[i].h / h_ref;
        const double column[3] = {1.0, x, x * x};
        const double wi = weight[i];
        for (int r = 0; r < 3; ++r) {
            rhs[r] += wi * samples[i].phi * column[r];
            for (int c = 0; c < 3; ++c) {
                matrix[r * 3 + c] += wi * column[r] * column[c];
            }
        }
    }
    if (!solve_linear(matrix, 3, rhs)) {
        return failed_fit(Model::TwoTerm);
    }
    const double phi0 = rhs[0];
    const double beta1 = rhs[1];
    const double beta2 = rhs[2];
    const double alpha1 = beta1 / h_ref;
    const double alpha2 = beta2 / (h_ref * h_ref);
    if (!finite_number(phi0) || !finite_number(alpha1) || !finite_number(alpha2)) {
        return failed_fit(Model::TwoTerm);
    }

    std::vector<double> residual(samples.size(), 0.0);
    double sse = 0.0;
    for (int i = 0; i < n; ++i) {
        const double x = samples[i].h / h_ref;
        const double fitted = phi0 + beta1 * x + beta2 * x * x;
        residual[i] = samples[i].phi - fitted;
        sse += weight[i] * residual[i] * residual[i];
    }
    const double sigma = scatter_sigma(weight, residual, n - 3);
    if (!finite_number(sigma) || !finite_number(sse)) {
        return failed_fit(Model::TwoTerm);
    }

    Fit fit;
    fit.ok = true;
    fit.model = Model::TwoTerm;
    fit.phi0 = phi0;
    fit.alpha1 = alpha1;
    fit.alpha2 = alpha2;
    fit.p = std::numeric_limits<double>::quiet_NaN();
    fit.sigma = sigma;
    fit.sse = sse;
    return fit;
}

template <typename Objective>
double golden_section(Objective objective, double left, double right) {
    const double inv_phi = (std::sqrt(5.0) - 1.0) / 2.0;
    double c = right - inv_phi * (right - left);
    double d = left + inv_phi * (right - left);
    double fc = objective(c);
    double fd = objective(d);
    for (int iter = 0; iter < 80; ++iter) {
        if (fc < fd) {
            right = d;
            d = c;
            fd = fc;
            c = right - inv_phi * (right - left);
            fc = objective(c);
        } else {
            left = c;
            c = d;
            fc = fd;
            d = left + inv_phi * (right - left);
            fd = objective(d);
        }
    }
    return 0.5 * (left + right);
}

Fit fit_observed_order(const std::vector<Sample>& samples, const std::vector<double>& weight) {
    // p берётся из минимума S^w_RE, уравнение (12) / приложение B.2.
    // φ_0 и α при фиксированном p закрываются линейными уравнениями B.2,
    // а p ищется как аргумент этого минимума (теорема об огибающей:
    // стационарность по p совпадает с dS/dp = 0 на профилированной невязке).
    const double step = 0.01;
    double lo = -4.0;
    double hi = 16.0;

    struct Node {
        double p;
        double sse;
    };
    std::vector<Node> scan;
    Fit best = failed_fit(Model::RE);

    for (int extend = 0; extend < 4; ++extend) {
        scan.clear();
        for (double p = lo; p <= hi + 0.5 * step; p += step) {
            if (std::abs(p) < 5e-4) {
                continue;
            }
            const Fit trial = fit_power(samples, weight, p, Model::RE);
            const double sse = trial.ok ? trial.sse : std::numeric_limits<double>::infinity();
            scan.push_back(Node{p, sse});
        }
        if (scan.empty()) {
            return best;
        }
        std::size_t min_index = 0;
        for (std::size_t i = 1; i < scan.size(); ++i) {
            if (scan[i].sse < scan[min_index].sse) {
                min_index = i;
            }
        }
        const bool at_left = min_index == 0;
        const bool at_right = min_index + 1 == scan.size();
        if (at_left && lo > -8.0) {
            lo -= 4.0;
            continue;
        }
        if (at_right && hi < 24.0) {
            hi += 4.0;
            continue;
        }
        break;
    }

    std::vector<std::pair<double, double> > brackets;
    for (std::size_t i = 1; i + 1 < scan.size(); ++i) {
        if (scan[i].sse <= scan[i - 1].sse && scan[i].sse <= scan[i + 1].sse &&
            finite_number(scan[i].sse)) {
            brackets.push_back(std::make_pair(scan[i - 1].p, scan[i + 1].p));
        }
    }
    if (brackets.empty() && !scan.empty()) {
        std::size_t min_index = 0;
        for (std::size_t i = 1; i < scan.size(); ++i) {
            if (scan[i].sse < scan[min_index].sse) {
                min_index = i;
            }
        }
        const double p = scan[min_index].p;
        brackets.push_back(std::make_pair(p - step, p + step));
    }

    for (std::size_t b = 0; b < brackets.size(); ++b) {
        const double left = brackets[b].first;
        const double right = brackets[b].second;
        const double p = golden_section(
            [&](double value) {
                if (std::abs(value) < 1e-6) {
                    return std::numeric_limits<double>::infinity();
                }
                const Fit trial = fit_power(samples, weight, value, Model::RE);
                return trial.ok ? trial.sse : std::numeric_limits<double>::infinity();
            },
            left, right);
        const Fit refined = fit_power(samples, weight, p, Model::RE);
        if (refined.ok && refined.sse < best.sse) {
            best = refined;
        }
    }
    return best;
}

double phi_of(const Fit& fit, double h) {
    if (fit.model == Model::TwoTerm) {
        return fit.phi0 + fit.alpha1 * h + fit.alpha2 * h * h;
    }
    return fit.phi0 + fit.alpha1 * std::pow(h, fit.p);
}

double epsilon_of(const Fit& fit, double h) {
    // δ = φ_fit - φ_0, уравнения (1), (5), (6), (7).
    return phi_of(fit, h) - fit.phi0;
}

double data_range(const std::vector<Sample>& samples) {
    // Уравнение (19): Δφ = (φ_max - φ_min) / (n_g - 1).
    double lo = samples[0].phi;
    double hi = samples[0].phi;
    for (std::size_t i = 1; i < samples.size(); ++i) {
        lo = std::min(lo, samples[i].phi);
        hi = std::max(hi, samples[i].phi);
    }
    return (hi - lo) / static_cast<double>(samples.size() - 1);
}

// Формальный порядок схемы. В JCP 2014 верхняя граница полосы 0.5 ≤ p ≤ 2
// — это формальный порядок их метода. Нижняя граница 0.5 эмпирическая:
// при меньшем p оценка δ_RE слишком консервативна. Допуск 0.1 в коэффициенте
// запаса — тот же, что переводит 2 в 2.1.
const double kFormalOrder = 1.0;
const double kOrderFloor = 0.5;
const double kSafetyExtra = 0.1;
const double kOrderRoundoff = 1e-8;

bool accepts_power_series(double p) {
    return p >= kOrderFloor - kOrderRoundoff && p <= kFormalOrder + kOrderRoundoff;
}

bool safety_factor_band(double p) {
    return p >= kOrderFloor - kOrderRoundoff && p < kFormalOrder + kSafetyExtra + kOrderRoundoff;
}

Fit choose_smallest_sigma(const std::vector<Fit>& candidates) {
    Fit best = failed_fit(Model::Order2);
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        if (!candidates[i].ok) {
            continue;
        }
        if (!best.ok || candidates[i].sigma < best.sigma) {
            best = candidates[i];
        }
    }
    return best;
}

Procedure estimate_uncertainty(const std::vector<Sample>& samples) {
    Procedure result;
    result.ok = false;
    result.re = failed_fit(Model::RE);
    result.selected = failed_fit(Model::Order2);
    result.delta_phi = std::numeric_limits<double>::quiet_NaN();
    result.safety = 3.0;
    result.sigma_below_range = false;
    result.order_positive = false;

    if (samples.size() < 4) {
        result.reason = "Нужно не меньше 4 сеток.";
        return result;
    }
    for (std::size_t i = 0; i < samples.size(); ++i) {
        if (!(samples[i].h > 0.0) || !finite_number(samples[i].h) || !finite_number(samples[i].phi)) {
            result.reason = "h должен быть положительным, phi — конечным.";
            return result;
        }
    }

    const std::vector<double> weight = weights_from(samples);
    result.re = fit_observed_order(samples, weight);
    result.delta_phi = data_range(samples);
    result.order_positive = result.re.ok && result.re.p > 0.0;

    if (result.order_positive && accepts_power_series(result.re.p)) {
        // 0.5 ≤ p ≤ p* : погрешность по наблюдаемому порядку.
        result.candidates.push_back(result.re);
        result.reason = "0.5 <= p <= 1: погрешность по взвешенному delta_RE.";
    } else if (result.order_positive && result.re.p > kFormalOrder) {
        // p выше формального порядка занижает погрешность. Показатель
        // фиксируется формальным, то есть первым: δ_1 = α h.
        result.candidates.push_back(fit_power(samples, weight, kFormalOrder, Model::Order1));
        result.reason = "p > 1: формальный порядок первый, delta_RE заменён на delta_1.";
    } else {
        // p < 0.5 или порядок не установлен. δ_2 не используется:
        // его показатель выше формального порядка.
        result.candidates.push_back(fit_power(samples, weight, kFormalOrder, Model::Order1));
        result.candidates.push_back(fit_two_term(samples, weight));
        if (!result.re.ok) {
            result.reason = "Порядок не установлен: выбирается delta_1 или delta_12.";
        } else if (!(result.re.p > 0.0)) {
            result.reason = "p <= 0, сходимость не монотонная: выбирается delta_1 или delta_12.";
        } else {
            result.reason = "p < 0.5: выбирается delta_1 или delta_12 с меньшим sigma.";
        }
    }

    result.selected = choose_smallest_sigma(result.candidates);
    if (!result.selected.ok) {
        result.reason = "Ни одно взвешенное разложение не построилось.";
        return result;
    }

    result.sigma_below_range = result.selected.sigma < result.delta_phi;
    // Приложение A, шаг 3. Для второго порядка допуск был p < 2.1;
    // при формальном порядке 1 та же добавка 0.1 даёт p < 1.1.
    if (result.order_positive && safety_factor_band(result.re.p) && result.sigma_below_range) {
        result.safety = 1.25;
    } else {
        result.safety = 3.0;
    }
    result.ok = true;
    return result;
}

double uncertainty_of(const Procedure& procedure, double h, double phi) {
    // (20) при σ < Δφ, (21) при σ ≥ Δφ.
    // В (20)–(21) ε записан без модуля, но в разделе 3 U складывается из
    // модуля оценки погрешности дискретизации. Интервал (18) симметричен,
    // поэтому здесь берётся |ε|.
    const double eps = epsilon_of(procedure.selected, h);
    const double deviation = std::abs(phi - phi_of(procedure.selected, h));
    const double scatter = std::abs(eps) + procedure.selected.sigma + deviation;
    if (!(procedure.delta_phi > 0.0)) {
        return procedure.safety * std::abs(eps) + procedure.selected.sigma + deviation;
    }
    if (procedure.sigma_below_range) {
        return procedure.safety * std::abs(eps) + procedure.selected.sigma + deviation;
    }
    return 3.0 * (procedure.selected.sigma / procedure.delta_phi) * scatter;
}

double stationarity_residual(const std::vector<Sample>& samples, const Fit& re) {
    // Третье уравнение B.2: частная производная S по p равна нулю.
    const std::vector<double> weight = weights_from(samples);
    double term_phi = 0.0;
    double term_phi0 = 0.0;
    double term_alpha = 0.0;
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const double hp = std::pow(samples[i].h, re.p);
        const double log_h = std::log(samples[i].h);
        term_phi += weight[i] * samples[i].phi * hp * log_h;
        term_phi0 += weight[i] * hp * log_h;
        term_alpha += weight[i] * hp * hp * log_h;
    }
    return term_phi - re.phi0 * term_phi0 - re.alpha1 * term_alpha;
}

std::size_t finest_index(const std::vector<Sample>& samples) {
    std::size_t index = 0;
    for (std::size_t i = 1; i < samples.size(); ++i) {
        if (samples[i].h < samples[index].h) {
            index = i;
        }
    }
    return index;
}

void report(std::ostream& out, const std::vector<Sample>& samples, const Procedure& procedure) {
    const std::vector<double> weight = weights_from(samples);
    double sum_w = 0.0;
    for (std::size_t i = 0; i < weight.size(); ++i) {
        sum_w += weight[i];
    }

    out << std::setprecision(10);
    out << "Сеточная неопределённость, взвешенный МНК\n";
    out << "Eca, Hoekstra, J. Comput. Phys. 262 (2014) 104-130\n";
    out << "Формальный порядок схемы p* = " << kFormalOrder << "\n";
    out << "delta_RE принимается при " << kOrderFloor << " <= p <= " << kFormalOrder << "\n";
    out << "Fs = 1.25 при " << kOrderFloor << " <= p < " << (kFormalOrder + kSafetyExtra)
        << " и sigma < Delta_phi, иначе Fs = 3\n\n";
    out << "Ряд: n_g = " << samples.size() << "\n";
    out << "Сумма весов (17) = " << sum_w << "\n";
    out << "w_i = (1/h_i) / sum(1/h_j),  nw_i = n_g * w_i\n\n";

    if (samples.size() >= 2) {
        out << "Отношения h[i+1]/h[i]:\n";
        out << std::fixed << std::setprecision(6);
        for (std::size_t i = 0; i + 1 < samples.size(); ++i) {
            out << "  " << (samples[i + 1].h / samples[i].h);
        }
        out << "\n\n";
        out << std::defaultfloat << std::setprecision(10);
    }

    if (!procedure.re.ok) {
        out << "Взвешенный delta_RE не построен.\n";
    } else {
        out << "Наблюдаемый порядок, взвешенный delta_RE (12), (B.2):\n";
        out << "  p      = " << procedure.re.p << "\n";
        out << "  phi0   = " << procedure.re.phi0 << "\n";
        out << "  alpha  = " << std::scientific << procedure.re.alpha1 << std::defaultfloat << "\n";
        out << "  sigma  = " << procedure.re.sigma << "\n";
        out << "  S^2    = " << procedure.re.sse << "\n";
        const double residual = stationarity_residual(samples, procedure.re);
        out << "  невязка dS/dp (B.2) = " << std::scientific << residual << std::defaultfloat << "\n";
    }
    out << "\n" << procedure.reason << "\n";
    if (!procedure.candidates.empty()) {
        out << "Кандидаты, стандартное отклонение подгонки:\n";
        for (std::size_t i = 0; i < procedure.candidates.size(); ++i) {
            const Fit& candidate = procedure.candidates[i];
            out << "  " << model_description(candidate.model);
            if (!candidate.ok) {
                out << "  не построена\n";
                continue;
            }
            out << "\n    sigma = " << candidate.sigma;
            out << "   phi0 = " << candidate.phi0;
            out << "   alpha = " << std::scientific << candidate.alpha1 << std::defaultfloat;
            if (candidate.model == Model::TwoTerm) {
                out << "   alpha2 = " << std::scientific << candidate.alpha2 << std::defaultfloat;
            }
            out << "\n";
        }
    }
    if (!procedure.ok) {
        return;
    }

    const Fit& selected = procedure.selected;
    out << "\nВыбранная аппроксимация: " << model_description(selected.model) << "\n";
    out << "  phi0   = " << selected.phi0 << "\n";
    out << "  alpha  = " << std::scientific << selected.alpha1 << std::defaultfloat << "\n";
    if (selected.model == Model::TwoTerm) {
        out << "  alpha2 = " << std::scientific << selected.alpha2 << std::defaultfloat << "\n";
    }
    if (selected.model != Model::TwoTerm) {
        out << "  p      = " << selected.p << "\n";
    }
    out << "  sigma  = " << selected.sigma << "\n";

    out << "\nDelta_phi (19) = " << procedure.delta_phi << "\n";
    out << "sigma " << (procedure.sigma_below_range ? "<" : ">=") << " Delta_phi\n";
    out << "Fs = " << procedure.safety << "\n";
    if (procedure.sigma_below_range) {
        out << "U(phi_i) = Fs*|eps| + sigma + |phi_i - phi_fit|    (20)\n";
    } else {
        out << "U(phi_i) = 3*(sigma/Delta_phi)*(|eps| + sigma + |phi_i - phi_fit|)    (21)\n";
    }

    const std::size_t fine = finest_index(samples);
    const double u_fine = uncertainty_of(procedure, samples[fine].h, samples[fine].phi);
    const double fit_fine = phi_of(selected, samples[fine].h);
    const double eps_fine = epsilon_of(selected, samples[fine].h);
    out << "\nСамая мелкая сетка, i = " << (fine + 1) << "\n";
    out << "  h          = " << samples[fine].h << "\n";
    out << "  phi        = " << samples[fine].phi << "\n";
    out << "  phi_fit    = " << fit_fine << "\n";
    out << "  eps        = " << eps_fine << "\n";
    out << "  |phi-fit|  = " << std::abs(samples[fine].phi - fit_fine) << "\n";
    out << "  U_phi      = " << u_fine << "\n";
    out << "  интервал   = [" << (samples[fine].phi - u_fine) << ", " << (samples[fine].phi + u_fine)
        << "]\n";
    const bool covers = selected.phi0 >= samples[fine].phi - u_fine &&
                        selected.phi0 <= samples[fine].phi + u_fine;
    out << "  phi0 внутри интервала (18): " << (covers ? "да" : "нет") << "\n";

    out << "\n";
    out << std::fixed << std::setprecision(6);
    out << "  i            h          phi        w        phi_fit          eps      |phi-fit|            U\n";
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const double fitted = phi_of(selected, samples[i].h);
        const double eps = epsilon_of(selected, samples[i].h);
        const double deviation = std::abs(samples[i].phi - fitted);
        const double uncertainty = uncertainty_of(procedure, samples[i].h, samples[i].phi);
        out << std::setw(3) << (i + 1) << " " << std::setw(12) << samples[i].h << " " << std::setw(12)
            << samples[i].phi << " " << std::setw(8) << weight[i] << " " << std::setw(14) << fitted << " "
            << std::setw(12) << eps << " " << std::setw(14) << deviation << " " << std::setw(12) << uncertainty
            << "\n";
    }
    out << std::defaultfloat;
}

std::vector<Sample> builtin_series() {
    // В исходном списке 15 значений h и 14 значений phi.
    // h = 0.0189 не лежит на геометрической последовательности с шагом 1.15
    // и не имеет пары phi, поэтому в ряд не входит.
    // Остальные 14 шагов идут от мелкой сетки к крупной и сопоставлены phi по порядку.
    const double h[] = {0.002173913, 0.0025,      0.002875,    0.00330625,  0.003802188,
                        0.004372516, 0.005028393, 0.005782652, 0.00665005,  0.007647557,
                        0.008794691, 0.010113894, 0.011630978, 0.013375625};
    const double phi[] = {2039, 2040, 2077, 2057, 2043, 2038, 2095,
                          2096, 2148, 2163, 2130, 2284, 2372, 2394};
    const std::size_t n = sizeof(h) / sizeof(h[0]);
    std::vector<Sample> samples(n);
    for (std::size_t i = 0; i < n; ++i) {
        samples[i].h = h[i];
        samples[i].phi = phi[i];
    }
    return samples;
}

std::vector<Sample> read_series(const std::string& path, std::string& error) {
    std::ifstream input(path.c_str());
    if (!input) {
        error = "Не удалось открыть " + path;
        return std::vector<Sample>();
    }
    std::vector<Sample> samples;
    std::string line;
    int line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        const std::size_t mark = line.find('#');
        if (mark != std::string::npos) {
            line = line.substr(0, mark);
        }
        std::istringstream row(line);
        double h = 0.0;
        double phi = 0.0;
        if (!(row >> h >> phi)) {
            std::istringstream check(line);
            std::string token;
            if (check >> token) {
                error = "Строка " + std::to_string(line_number) + ": ожидаются два числа, h и phi.";
                return std::vector<Sample>();
            }
            continue;
        }
        std::string trailing;
        if (row >> trailing) {
            error = "Строка " + std::to_string(line_number) + ": лишнее поле.";
            return std::vector<Sample>();
        }
        Sample sample;
        sample.h = h;
        sample.phi = phi;
        samples.push_back(sample);
    }
    if (samples.size() < 4) {
        error = "В файле меньше 4 пар (h, phi).";
        return std::vector<Sample>();
    }
    return samples;
}

bool close_to(double value, double target, double abs_tol, double rel_tol) {
    return std::abs(value - target) <= abs_tol + rel_tol * std::abs(target);
}

bool expect(bool condition, const std::string& message) {
    if (!condition) {
        std::cerr << "self-test: " << message << "\n";
    }
    return condition;
}

bool self_test_exact_power(double p_exact, double alpha, double phi0) {
    const double h[] = {0.002, 0.0028, 0.004, 0.0056, 0.008, 0.011, 0.015};
    const int n = 7;
    std::vector<Sample> samples(n);
    for (int i = 0; i < n; ++i) {
        samples[i].h = h[i];
        samples[i].phi = phi0 + alpha * std::pow(h[i], p_exact);
    }
    const Procedure procedure = estimate_uncertainty(samples);
    if (!expect(procedure.ok, "процедура не собралась на точном ряде")) {
        return false;
    }
    if (!expect(procedure.re.ok, "delta_RE не собран")) {
        return false;
    }
    if (!expect(close_to(procedure.re.p, p_exact, 1e-6, 1e-8), "порядок не восстановлен")) {
        std::cerr << "  p = " << procedure.re.p << " ожидался " << p_exact << "\n";
        return false;
    }
    if (!expect(close_to(procedure.re.phi0, phi0, 1e-6, 1e-9), "phi0 не восстановлен")) {
        std::cerr << "  phi0 = " << procedure.re.phi0 << " ожидался " << phi0 << "\n";
        return false;
    }
    if (!expect(procedure.re.sigma < 1e-8, "sigma точного ряда не нулевая")) {
        std::cerr << "  sigma = " << procedure.re.sigma << "\n";
        return false;
    }
    const double residual = stationarity_residual(samples, procedure.re);
    const double scale = std::max(1.0, std::abs(procedure.re.phi0));
    if (!expect(std::abs(residual) <= 1e-6 * scale, "стационарность по p не выполнена")) {
        std::cerr << "  dS/dp = " << residual << "\n";
        return false;
    }
    if (p_exact >= kOrderFloor && p_exact <= kFormalOrder) {
        if (!expect(procedure.selected.model == Model::RE, "в полосе 0.5..1 остаётся delta_RE")) {
            return false;
        }
    } else if (p_exact > kFormalOrder) {
        if (!expect(procedure.selected.model == Model::Order1, "при p* = 1 и p > 1 выбирается delta_1")) {
            return false;
        }
    }
    return true;
}

bool self_test_weights_and_branch() {
    bool ok = true;
    const double h[] = {1.0, 2.0, 4.0};
    std::vector<Sample> samples(3);
    for (int i = 0; i < 3; ++i) {
        samples[i].h = h[i];
        samples[i].phi = 0.0;
    }
    const std::vector<double> weight = weights_from(samples);
    const double sum_inv = 1.0 + 0.5 + 0.25;
    ok = expect(close_to(weight[0], (1.0 / 1.0) / sum_inv, 1e-15, 0.0), "вес мелкой сетки") && ok;
    ok = expect(close_to(weight[2], (1.0 / 4.0) / sum_inv, 1e-15, 0.0), "вес крупной сетки") && ok;
    double sum_w = 0.0;
    for (std::size_t i = 0; i < weight.size(); ++i) {
        sum_w += weight[i];
    }
    ok = expect(close_to(sum_w, 1.0, 1e-15, 0.0), "сумма весов") && ok;

    const double grid[] = {0.002, 0.003, 0.0045, 0.0065, 0.009, 0.013};
    const double h_fine = grid[0];

    // Точный первый порядок лежит в полосе 0.5 ≤ p ≤ 1.
    std::vector<Sample> first_series(6);
    for (int i = 0; i < 6; ++i) {
        first_series[i].h = grid[i];
        first_series[i].phi = 1000.0 + 4000.0 * grid[i];
    }
    const Procedure first = estimate_uncertainty(first_series);
    ok = expect(first.ok && first.selected.model == Model::RE, "при p = 1 выбирается delta_RE") && ok;
    ok = expect(first.safety == 1.25, "Fs = 1.25 для гладкого первого порядка") && ok;
    const double phi_fine = 1000.0 + 4000.0 * h_fine;
    const double u_first = uncertainty_of(first, h_fine, phi_fine);
    ok = expect(close_to(u_first, 1.25 * std::abs(4000.0 * h_fine), 1e-6, 1e-8),
                "U на точном ряде равен Fs*|alpha|*h") &&
        ok;

    // Точный второй и четвёртый порядки выше формального первого:
    // погрешность фиксируется δ_1, Fs = 3.
    std::vector<Sample> second_series(6);
    std::vector<Sample> fourth_series(6);
    for (int i = 0; i < 6; ++i) {
        second_series[i].h = grid[i];
        second_series[i].phi = 1000.0 + 250000.0 * grid[i] * grid[i];
        fourth_series[i].h = grid[i];
        fourth_series[i].phi = 50.0 + 20.0 * std::pow(grid[i] / 0.002, 4.0);
    }
    const Procedure second = estimate_uncertainty(second_series);
    const Procedure fourth = estimate_uncertainty(fourth_series);
    ok = expect(second.ok && second.re.p > 1.5 && second.re.p < 2.5, "наблюдаемый p ряда h^2") && ok;
    ok = expect(second.selected.model == Model::Order1, "при p > 1 выбирается delta_1") && ok;
    ok = expect(second.safety == 3.0, "Fs = 3 при наблюдаемом p = 2") && ok;
    ok = expect(fourth.ok && fourth.re.p > 3.0, "наблюдаемый p ряда h^4") && ok;
    ok = expect(fourth.selected.model == Model::Order1, "при p = 4 выбирается delta_1") && ok;
    ok = expect(fourth.safety == 3.0, "Fs = 3 при p = 4") && ok;
    return ok;
}

bool run_self_tests() {
    bool ok = true;
    ok = self_test_exact_power(2.0, 2.5e6, 1234.5) && ok;
    ok = self_test_exact_power(1.0, 4000.0, 800.0) && ok;
    ok = self_test_exact_power(1.7, 1.5e5, 20.0) && ok;
    ok = self_test_weights_and_branch() && ok;
    return ok;
}

}  // namespace

int main(int argc, char** argv) {
    const bool only_tests = argc >= 2 && std::string(argv[1]) == "--self-test";
    if (!run_self_tests()) {
        std::cerr << "Внутренняя проверка формул не прошла.\n";
        return 1;
    }
    if (only_tests) {
        std::cout << "self-test: ok\n";
        return 0;
    }

    std::vector<Sample> samples;
    if (argc >= 2) {
        std::string error;
        samples = read_series(argv[1], error);
        if (!error.empty()) {
            std::cerr << error << "\n";
            return 1;
        }
    } else {
        samples = builtin_series();
        std::cout << "Встроенный ряд: 14 пар (h, phi).\n";
        std::cout << "h = 0.0189 из исходного списка исключён: значений phi на одно меньше,\n";
        std::cout << "и этот шаг не продолжает геометрическую сетку с отношением 1.15.\n\n";
    }

    const Procedure procedure = estimate_uncertainty(samples);
    report(std::cout, samples, procedure);
    return procedure.ok ? 0 : 1;
}
