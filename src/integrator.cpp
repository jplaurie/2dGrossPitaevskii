#include "backend.hpp"
#include "parallel.hpp"

#include <algorithm>
#include <cmath>

namespace {
Complex phi(Complex z, int order) {
    double factorial = 1.0;
    for (int k = 2; k <= order; ++k)
        factorial *= k;
    if (std::abs(z) < 2.0) {
        Complex term = 1.0 / factorial;
        Complex sum = term;
        for (int k = 1; k < 64; ++k) {
            term *= z / static_cast<double>(order + k);
            sum += term;
            if (std::abs(term) < 1.0e-17 * std::abs(sum))
                break;
        }
        return sum;
    }
    Complex value = (std::exp(z) - 1.0) / z;
    double previousFactorial = 1.0;
    for (int k = 2; k <= order; ++k) {
        value = (value - 1.0 / previousFactorial) / z;
        previousFactorial *= k;
    }
    return value;
}

} // namespace

IntegrationCoefficients makeIntegrationCoefficients(const Parameters &parameters,
                                                    const std::vector<Complex> &linearOperator) {
    IntegrationCoefficients result;
    const std::size_t count = linearOperator.size();
    result.e1.resize(count);
    if (parameters.usesEtd()) {
        result.q1.resize(count);
        result.f1.resize(count);
        if (parameters.integrator != Integrator::etd2) {
            result.e2.resize(count);
            result.q2.resize(count);
            result.f2.resize(count);
            result.f3.resize(count);
        }
        if (parameters.integrator == Integrator::etd4) {
            result.q3.resize(count);
            result.q4.resize(count);
            result.q5.resize(count);
        }
    }
    forEachIndex(count, [&](std::size_t i) {
        const Complex z = parameters.timeStep * linearOperator[i];
        result.e1[i] = std::exp(z);
        if (!parameters.usesEtd())
            return;
        const Complex p1 = phi(z, 1), p2 = phi(z, 2);
        if (parameters.integrator == Integrator::etd2) {
            result.q1[i] = parameters.timeStep * p1;
            result.f1[i] = parameters.timeStep * p2;
            return;
        }
        const Complex p3 = phi(z, 3), halfP1 = phi(0.5 * z, 1);
        result.e2[i] = std::exp(0.5 * z);
        result.q1[i] = 0.5 * parameters.timeStep * halfP1;
        result.q2[i] = parameters.timeStep * p1;
        result.f1[i] = parameters.timeStep * (p1 - 3.0 * p2 + 4.0 * p3);
        result.f2[i] = parameters.timeStep * (p2 - 2.0 * p3);
        result.f3[i] = parameters.timeStep * (-p2 + 4.0 * p3);
        if (parameters.integrator == Integrator::etd4) {
            const Complex halfP2 = phi(0.5 * z, 2);
            result.q2[i] = parameters.timeStep * (0.5 * halfP1 - halfP2);
            result.q3[i] = parameters.timeStep * halfP2;
            result.q4[i] = parameters.timeStep * (p1 - 2.0 * p2);
            result.q5[i] = 2.0 * parameters.timeStep * p2;
        }
    });
    for (const auto *field : result.fields())
        if (!std::all_of(field->begin(), field->end(), [](Complex value) {
                return std::isfinite(value.real()) && std::isfinite(value.imag());
            }))
            throw std::runtime_error(
                "time integration coefficients contain a non-finite coefficient");
    return result;
}
