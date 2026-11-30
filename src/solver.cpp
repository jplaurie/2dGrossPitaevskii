#include "solver.hpp"
#include "indexed_noise.hpp"
#include "parallel.hpp"
#include "spectral.hpp"
#include "vortex_diagnostics.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
SpectralField makeSpectralField(const Parameters &parameters, bool needed = true) {
    return needed ? SpectralField(parameters.nx * parameters.ny) : SpectralField{};
}

void requireFinite(const SpectralField &values, const char *description) {
    if (!std::all_of(values.begin(), values.end(), [](Complex value) {
            return std::isfinite(value.real()) && std::isfinite(value.imag());
        }))
        throw std::runtime_error(std::string(description) + " contains a non-finite coefficient");
}

std::uint64_t resolveRandomSeed(std::uint64_t configuredSeed) {
    if (configuredSeed == 0)
        configuredSeed = static_cast<std::uint64_t>(
            std::chrono::high_resolution_clock::now().time_since_epoch().count());
    return backendSynchronizeSeed(configuredSeed);
}
} // namespace

Solver::Solver(Parameters parameters, std::unique_ptr<NonlinearBackend> backend)
    : parameters_(std::move(parameters)), backend_(std::move(backend)),
      baseTransform_(std::make_unique<BaseTransform>(parameters_)),
      linearOperator_(makeSpectralField(parameters_)), noise_(), diagnosticNonlinearTerm_(),
      deterministicForcing_(makeSpectralField(parameters_, parameters_.forcingEnabled &&
                                                               parameters_.forcingProfile ==
                                                                   ForcingProfile::singleMode)),
      forcingAmplitude_(parameters_.nx * parameters_.ny),
      stochasticNoiseScale_(parameters_.forcingEnabled &&
                                    parameters_.forcingProfile != ForcingProfile::singleMode
                                ? parameters_.nx * parameters_.ny
                                : 0),
      random_(parameters_.randomSeed = resolveRandomSeed(parameters_.randomSeed)) {
#ifdef _OPENMP
    if (parameters_.threadCount > 0)
        omp_set_num_threads(parameters_.threadCount);
#endif
    buildLinearOperator();
    buildIntegrationCoefficients();
    SpectralField{}.swap(linearOperator_);
    if (parameters_.forcingEnabled) {
        buildForcing();
        if (parameters_.forcingProfile != ForcingProfile::singleMode) {
            forcedIndices_ = backend_->ownedNoiseIndices(forcedIndices_);
            std::vector<double> localScales;
            localScales.reserve(forcedIndices_.size());
            for (const auto index : forcedIndices_)
                localScales.push_back(forcingAmplitude_[index] * stochasticNoiseScale_[index]);
            stochasticNoiseScale_ = std::move(localScales);
            noise_.resize(backend_->noiseLayout() == NonlinearBackend::NoiseLayout::forcedModes
                              ? forcedIndices_.size()
                              : parameters_.nx * parameters_.ny);
        }
    }
}

void Solver::buildLinearOperator() {
    forEachIndex(linearOperator_.size(), [&](std::size_t index) {
        const std::size_t x = index % parameters_.nx;
        const std::size_t y = index / parameters_.nx;
        const double k2 = waveNumberSquared(parameters_, x, y);
        const double k = std::sqrt(k2);
        const double gamma = ginzburgLandauFactor(parameters_, k2);
        const double hamiltonian =
            -parameters_.dispersionCoefficient * k2 + parameters_.chemicalPotential;
        Complex value = hamiltonian / Complex(-gamma, 1.0);
        if (parameters_.hyperviscosity > 0.0 &&
            (!parameters_.hyperviscosityCutoffEnabled || k > parameters_.hyperviscosityCutoff))
            value -= parameters_.hyperviscosity * std::pow(k2, parameters_.hyperviscosityOrder);
        if ((k2 > 0.0 || parameters_.hypoviscosityOrder >= 0.0) &&
            parameters_.hypoviscosity > 0.0 &&
            (!parameters_.hypoviscosityCutoffEnabled || k < parameters_.hypoviscosityCutoff))
            value -= parameters_.hypoviscosity * std::pow(k2, parameters_.hypoviscosityOrder);
        linearOperator_[index] = value;
    });
    if (parameters_.hypoviscosity > 0.0 && parameters_.hypoviscosityOrder < 0.0)
        linearOperator_[0] = Complex{};
    requireFinite(linearOperator_, "linear operator; reduce dissipation coefficients or orders");
}

void Solver::buildIntegrationCoefficients() {
    const auto phi = [](Complex z, int order) {
        double factorial = 1.0;
        for (int k = 2; k <= order; ++k)
            factorial *= k;
        if (std::abs(z) < 2.0) {
            Complex term = 1.0 / factorial;
            Complex sum = term;
            for (int k = 1; k < 64; ++k) {
                term *= z / static_cast<double>(order + k);
                sum += term;
                if (std::abs(term) < 1.e-17 * std::abs(sum))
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
    };
    IntegrationCoefficients &coefficients = coefficients_;
    coefficients.e1 = makeSpectralField(parameters_);
    if (parameters_.usesEtd()) {
        coefficients.q1 = makeSpectralField(parameters_);
        coefficients.f1 = makeSpectralField(parameters_);
        if (parameters_.integrator != Integrator::etd2) {
            coefficients.e2 = makeSpectralField(parameters_);
            coefficients.q2 = makeSpectralField(parameters_);
            coefficients.f2 = makeSpectralField(parameters_);
            coefficients.f3 = makeSpectralField(parameters_);
        }
        if (parameters_.integrator == Integrator::etd4) {
            coefficients.q3 = makeSpectralField(parameters_);
            coefficients.q4 = makeSpectralField(parameters_);
            coefficients.q5 = makeSpectralField(parameters_);
        }
    }
    const double h = parameters_.timeStep;
    forEachIndex(linearOperator_.size(), [&](std::size_t i) {
        const Complex z = h * linearOperator_[i];
        coefficients.e1[i] = std::exp(z);
        if (parameters_.usesEtd()) {
            const Complex p1 = phi(z, 1), p2 = phi(z, 2);
            if (parameters_.integrator == Integrator::etd2) {
                coefficients.q1[i] = h * p1;
                coefficients.f1[i] = h * p2;
            } else {
                const Complex p3 = phi(z, 3), halfP1 = phi(0.5 * z, 1);
                coefficients.e2[i] = std::exp(0.5 * z);
                coefficients.q1[i] = (0.5 * h) * halfP1;
                coefficients.q2[i] = h * p1;
                coefficients.f1[i] = h * (p1 - 3.0 * p2 + 4.0 * p3);
                coefficients.f2[i] = h * (p2 - 2.0 * p3);
                coefficients.f3[i] = h * (-p2 + 4.0 * p3);
                if (parameters_.integrator == Integrator::etd4) {
                    const Complex halfP2 = phi(0.5 * z, 2);
                    coefficients.q2[i] = h * (0.5 * halfP1 - halfP2);
                    coefficients.q3[i] = h * halfP2;
                    coefficients.q4[i] = h * (p1 - 2.0 * p2);
                    coefficients.q5[i] = (2.0 * h) * p2;
                }
            }
        }
        if (!stochasticNoiseScale_.empty()) {
            const double a = linearOperator_[i].real();
            const double ah = a * h;
            const double variance =
                std::abs(ah) < 1.e-8 ? h * (1.0 + ah) : std::expm1(2.0 * ah) / (2.0 * a);
            stochasticNoiseScale_[i] = std::sqrt(variance);
        }
    });
    for (const auto *values : coefficients.fields())
        requireFinite(*values, "time integration coefficients");
    if (!stochasticNoiseScale_.empty() &&
        !std::all_of(stochasticNoiseScale_.begin(), stochasticNoiseScale_.end(),
                     [](double x) { return std::isfinite(x) && x >= 0.0; }))
        throw std::runtime_error("stochastic integration coefficients are non-finite");
}

void Solver::buildForcing() {
    const long mode = parameters_.forcingProfile == ForcingProfile::singleMode
                          ? static_cast<long>(parameters_.forcingWavenumber)
                          : 0;
    const bool normalize = parameters_.targetWaveActionInjectionRate > 0.0;
    // The common amplitude cancels during normalization. Build the envelope
    // at unit amplitude so squaring a very large or small configured value
    // cannot overflow or underflow before that cancellation.
    const double profileAmplitude =
        normalize && parameters_.forcingAmplitude > 0.0 ? 1.0 : parameters_.forcingAmplitude;
    const double maximumLog = std::log(std::numeric_limits<double>::max());
    for (std::size_t y = 0; y < parameters_.ny; ++y) {
        const long kyIndex = signedWave(y, parameters_.ny);
        for (std::size_t x = 0; x < parameters_.nx; ++x) {
            const long kxIndex = signedWave(x, parameters_.nx);
            const double k2 = waveNumberSquared(parameters_, x, y);
            const double k = std::sqrt(k2);
            double amplitude = 0.0;
            if (k > 0.0 && parameters_.forcingProfile == ForcingProfile::annulus &&
                std::abs(k - parameters_.forcingWavenumber) < parameters_.forcingWidth)
                amplitude = profileAmplitude;
            else if (k > 0.0 && parameters_.forcingProfile == ForcingProfile::gaussian)
                amplitude = profileAmplitude *
                            std::exp(-0.5 * std::pow((k - parameters_.forcingWavenumber) /
                                                         parameters_.forcingWidth,
                                                     2.0));
            else if (k > 0.0 && parameters_.forcingProfile == ForcingProfile::exponential) {
                const double logRatio =
                    parameters_.forcingShapeOrder * std::log(k / parameters_.forcingWavenumber);
                if (std::isfinite(logRatio) && logRatio <= maximumLog) {
                    const double ratio = std::exp(logRatio);
                    amplitude = profileAmplitude * std::exp(logRatio - ratio);
                }
            } else if (k > 0.0 && parameters_.forcingProfile == ForcingProfile::logNormal)
                amplitude = profileAmplitude *
                            std::exp(-0.5 * std::pow(std::log(k / parameters_.forcingWavenumber) /
                                                         parameters_.forcingLogWidth,
                                                     2.0));
            else if (parameters_.forcingProfile == ForcingProfile::singleMode &&
                     std::abs(kxIndex) == mode && std::abs(kyIndex) == mode)
                amplitude = profileAmplitude;
            const std::size_t index = spectralIndex(x, y, parameters_.nx);
            forcingAmplitude_[index] = amplitude;
        }
    }
    const double maximumAmplitude =
        *std::max_element(forcingAmplitude_.begin(), forcingAmplitude_.end());
    if (!(maximumAmplitude > 0.0))
        throw std::runtime_error(
            "forcingEnabled is true, but the selected profile contains no modes");
    if (normalize) {
        double scaledPower = 0.0;
        for (double value : forcingAmplitude_) {
            const double relativeAmplitude = value / maximumAmplitude;
            scaledPower += relativeAmplitude * relativeAmplitude;
        }
        const double scale =
            std::sqrt(parameters_.targetWaveActionInjectionRate) / std::sqrt(scaledPower);
        for (double &value : forcingAmplitude_)
            value = (value / maximumAmplitude) * scale;
    }
    long double wavePower = 0.0L, quadraticPower = 0.0L;
    for (std::size_t i = 0; i < forcingAmplitude_.size(); ++i) {
        const double amplitude = forcingAmplitude_[i];
        if (!std::isfinite(amplitude) || amplitude < 0.0)
            throw std::runtime_error("forcing amplitudes are non-finite or negative");
        if (amplitude == 0.0)
            continue;
        forcedIndices_.push_back(i);
        const double k2 = waveNumberSquared(parameters_, i % parameters_.nx, i / parameters_.nx);
        const long double power = static_cast<long double>(amplitude) * amplitude;
        wavePower += power;
        quadraticPower +=
            (-parameters_.dispersionCoefficient * k2 + parameters_.chemicalPotential) * power;
    }
    forcedModeCount_ = forcedIndices_.size();
    const long double coefficientLimit = std::numeric_limits<double>::max();
    if (!std::isfinite(wavePower) || wavePower > coefficientLimit ||
        !std::isfinite(quadraticPower) || std::abs(quadraticPower) > coefficientLimit)
        throw std::runtime_error(
            "forcing injection coefficients overflow or underflow; adjust the amplitude or "
            "targetWaveActionInjectionRate");
    waveActionInjectionCoefficient_ = static_cast<double>(wavePower);
    quadraticEnergyInjectionCoefficient_ = static_cast<double>(quadraticPower);
    if (!std::isfinite(waveActionInjectionCoefficient_) ||
        !std::isfinite(quadraticEnergyInjectionCoefficient_) ||
        !(waveActionInjectionCoefficient_ > 0.0))
        throw std::runtime_error(
            "forcing injection coefficients overflow or underflow; adjust the amplitude or "
            "targetWaveActionInjectionRate");
    if (backendIsRoot() && parameters_.forcingProfile != ForcingProfile::singleMode &&
        parameters_.nonlinearityCoefficient != 0.0) {
        const long minimumX = -static_cast<long>(parameters_.nx / 2);
        const long maximumX = static_cast<long>((parameters_.nx - 1) / 2);
        const long minimumY = -static_cast<long>(parameters_.ny / 2);
        const long maximumY = static_cast<long>((parameters_.ny - 1) / 2);
        const std::size_t stride = parameters_.nx + 1;
        // A summed-area table evaluates the accepted forcing power for every
        // shifted spectral overlap without a nested convolution over all modes.
        std::vector<double> prefix((parameters_.ny + 1) * stride, 0.0);
        for (std::size_t y = 0; y < parameters_.ny; ++y)
            for (std::size_t x = 0; x < parameters_.nx; ++x) {
                const std::size_t centeredX =
                    static_cast<std::size_t>(signedWave(x, parameters_.nx) - minimumX);
                const std::size_t centeredY =
                    static_cast<std::size_t>(signedWave(y, parameters_.ny) - minimumY);
                const double amplitude = forcingAmplitude_[spectralIndex(x, y, parameters_.nx)];
                prefix[(centeredY + 1) * stride + centeredX + 1] = amplitude * amplitude;
            }
        for (std::size_t y = 0; y < parameters_.ny; ++y)
            for (std::size_t x = 0; x < parameters_.nx; ++x) {
                const std::size_t i = (y + 1) * stride + x + 1;
                prefix[i] += prefix[i - 1] + prefix[i - stride] - prefix[i - stride - 1];
            }
        stochasticQuarticInjectionWeight_.resize(parameters_.nx * parameters_.ny);
        for (std::size_t y = 0; y < parameters_.ny; ++y)
            for (std::size_t x = 0; x < parameters_.nx; ++x) {
                const long waveX = signedWave(x, parameters_.nx);
                const long waveY = signedWave(y, parameters_.ny);
                const long firstX = std::max(minimumX, waveX + minimumX + 1);
                const long lastX = std::min(maximumX, waveX + maximumX);
                const long firstY = std::max(minimumY, waveY + minimumY + 1);
                const long lastY = std::min(maximumY, waveY + maximumY);
                const std::size_t x0 = static_cast<std::size_t>(firstX - minimumX);
                const std::size_t x1 = static_cast<std::size_t>(lastX - minimumX + 1);
                const std::size_t y0 = static_cast<std::size_t>(firstY - minimumY);
                const std::size_t y1 = static_cast<std::size_t>(lastY - minimumY + 1);
                const double acceptedForcingPower =
                    prefix[y1 * stride + x1] - prefix[y0 * stride + x1] - prefix[y1 * stride + x0] +
                    prefix[y0 * stride + x0];
                // Ito trace for (g/2)||P rho||^2: g*(Q + local forcing power),
                // where Q=sum f_k^2 and the density projector retains j-i.
                stochasticQuarticInjectionWeight_[spectralIndex(x, y, parameters_.nx)] =
                    parameters_.nonlinearityCoefficient *
                    (waveActionInjectionCoefficient_ +
                     std::clamp(acceptedForcingPower, 0.0, waveActionInjectionCoefficient_));
            }
        if (!std::all_of(stochasticQuarticInjectionWeight_.begin(),
                         stochasticQuarticInjectionWeight_.end(),
                         [](double value) { return std::isfinite(value); }))
            throw std::runtime_error("quartic forcing injection coefficients are non-finite");
    }
    if (!deterministicForcing_.empty())
        forEachIndex(deterministicForcing_.size(),
                     [&](std::size_t i) { deterministicForcing_[i] = forcingAmplitude_[i]; });
    if (backendIsRoot())
        std::cout << "number of forced modes = " << forcedModeCount_
                  << "\nwave-action injection coefficient = " << waveActionInjectionCoefficient_
                  << "\nquadratic-energy injection coefficient = "
                  << quadraticEnergyInjectionCoefficient_ << '\n';
}

void Solver::generateNoise(SpectralField &noise) {
    const bool compact = backend_->noiseLayout() == NonlinearBackend::NoiseLayout::forcedModes;
    if (compact) {
        if (noise.size() != forcedIndices_.size())
            throw std::logic_error("invalid compact stochastic-noise buffer");
    } else {
        std::fill(noise.begin(), noise.end(), Complex{});
    }
    // Consume exactly one key even on ranks with no forced modes.
    const std::uint64_t stepKey = random_();
    forEachIndex(forcedIndices_.size(), [&](std::size_t position) {
        const std::size_t i = forcedIndices_[position];
        const Complex value = stochasticNoiseScale_[position] * indexedComplexNormal(stepKey, i);
        noise[compact ? position : i] = value;
    });
}

void Solver::step() {
    if (parameters_.forcingEnabled && parameters_.forcingProfile != ForcingProfile::singleMode)
        generateNoise(noise_);
    backend_->advanceTimeStep(noise_);
}

void Solver::writeState(const RestartState &state) {
    std::vector<Complex> physical;
    baseTransform_->inverse(state.wavefunction, physical);
    writeState(state, physical);
}

void Solver::writeState(const RestartState &state, const std::vector<Complex> &physical) {
    writePhysicalWavefunction(parameters_, physical, state.time, state.frame);
    std::ostringstream randomState, distributionState;
    randomState << random_;
    distributionState << normal_;
    writeRestart(parameters_, state.time, state.frame, state.wavefunction, randomState.str(),
                 distributionState.str(), state);
}

void Solver::validateRunBounds(const RestartState &state) const {
    if (state.completedSteps >
        std::numeric_limits<std::uint64_t>::max() - parameters_.numberOfSteps)
        throw std::runtime_error("requested run would overflow completed step count");
    const long double finalTime =
        static_cast<long double>(state.time) +
        static_cast<long double>(parameters_.timeStep) * parameters_.numberOfSteps;
    if (finalTime > static_cast<long double>(std::numeric_limits<double>::max()))
        throw std::runtime_error("requested run would overflow simulation time");
    const double roundedFinalTime = static_cast<double>(finalTime);
    if (!(state.time + parameters_.timeStep > state.time) ||
        !(roundedFinalTime + parameters_.timeStep > roundedFinalTime))
        throw std::runtime_error("timeStep is too small to advance the recorded simulation time");

    const std::uint64_t scheduledOutputs =
        parameters_.numberOfSteps / parameters_.outputIntervalSteps +
        (parameters_.numberOfSteps % parameters_.outputIntervalSteps != 0 ? 1 : 0);
    if (state.frame > std::numeric_limits<std::uint64_t>::max() - scheduledOutputs)
        throw std::runtime_error("requested run would overflow output frame count");
}

void Solver::restoreRandomState(const RestartState &state) {
    if (!state.randomEngineState.empty()) {
        std::istringstream savedEngine(state.randomEngineState);
        if (!(savedEngine >> random_))
            throw std::runtime_error("cannot restore random-generator state");
        parameters_.randomSeed = state.randomSeed;
    }
    if (!state.randomDistributionState.empty()) {
        std::istringstream savedDistribution(state.randomDistributionState);
        if (!(savedDistribution >> normal_))
            throw std::runtime_error("cannot restore normal-distribution state");
    } else if (state.restarting) {
        normal_.reset();
    }
}

void Solver::initializeTimeStepping(const SpectralField &wavefunction) {
    backend_->initializeTimeStepping(coefficients_, deterministicForcing_, wavefunction,
                                     forcedIndices_);
    coefficients_ = {};
    SpectralField{}.swap(deterministicForcing_);
}

RestartState Solver::prepareRun() {
    std::filesystem::create_directories(parameters_.dataDirectory);
    std::filesystem::create_directories(parameters_.outputDirectory);
    const bool recoveredFresh = backendIsRoot() && recoverOutputTransaction(parameters_);
    backendBarrier();
    RestartState state = readRestart(parameters_, *baseTransform_, backendIsRoot());
    validateRunBounds(state);
    restoreRandomState(state);

    if (backendIsRoot()) {
        prepareOutputFiles(parameters_, state.restarting || recoveredFresh, state.frame);
        writeRunRecords(parameters_, backendName(), state.time, state.frame, forcingAmplitude_,
                        forcedModeCount_, waveActionInjectionCoefficient_,
                        quadraticEnergyInjectionCoefficient_);
        if (!state.restarting) {
            beginOutputTransaction(parameters_, state.frame);
            writeState(state);
            finishOutputTransaction(parameters_);
        }
        std::cout << "backend = " << backendName() << "\nnx = " << parameters_.nx
                  << " ny = " << parameters_.ny << " timeStep = " << parameters_.timeStep
                  << " numberOfSteps = " << parameters_.numberOfSteps
                  << " outputIntervalSteps = " << parameters_.outputIntervalSteps
                  << " diagnosticSampleIntervalSteps = "
                  << parameters_.diagnosticSampleIntervalSteps
                  << "\nrandom seed = " << parameters_.randomSeed << '\n';
    }
    initializeTimeStepping(state.wavefunction);
    if (!backendIsRoot()) {
        baseTransform_.reset();
        std::vector<double>{}.swap(forcingAmplitude_);
        std::vector<double>{}.swap(stochasticQuarticInjectionWeight_);
    }
    SpectralField{}.swap(state.wavefunction);
    return state;
}

SpectralField Solver::makeBenchmarkState() const {
    SpectralField wavefunction(parameters_.nx * parameters_.ny);
    for (std::size_t y = 0; y < parameters_.ny; ++y) {
        const double ky = static_cast<double>(signedWave(y, parameters_.ny));
        for (std::size_t x = 0; x < parameters_.nx; ++x) {
            const double kx = static_cast<double>(signedWave(x, parameters_.nx));
            const double k2 = kx * kx + ky * ky;
            const double amplitude = 0.5 / ((1.0 + k2) * (1.0 + k2));
            const double phase = 0.31 * kx + 0.17 * ky + 0.011 * std::abs(kx * ky);
            wavefunction[spectralIndex(x, y, parameters_.nx)] =
                amplitude * Complex(std::cos(phase), std::sin(phase));
        }
    }
    enforceStateConstraints(wavefunction, parameters_);
    return wavefunction;
}

double Solver::benchmark(std::uint64_t warmupSteps, std::uint64_t measuredSteps) {
    if (measuredSteps == 0)
        throw std::runtime_error("benchmark requires at least one measured step");
    SpectralField wavefunction = makeBenchmarkState();
    initializeTimeStepping(wavefunction);
    for (std::uint64_t i = 0; i < warmupSteps; ++i)
        step();
    backendBarrier();
    const auto start = std::chrono::steady_clock::now();
    for (std::uint64_t i = 0; i < measuredSteps; ++i)
        step();
    backendBarrier();
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

void Solver::writeOutputFrame(RestartState &state, const DiagnosticsSample &sample,
                              const DiagnosticsAverages &averages) {
    beginOutputTransaction(parameters_, state.frame);
    writeDiagnostics(parameters_, state.time, state.frame, state.wavefunction, sample, averages,
                     state.averages);
    std::vector<Complex> physical;
    baseTransform_->inverse(state.wavefunction, physical);
    writeVortexDiagnostics(parameters_, state.time, state.frame, physical, state.vortexTracking);
    writeState(state, physical);
    finishOutputTransaction(parameters_);
}

void Solver::run() {
    RestartState state = prepareRun();
    const long double startTime = state.time;
    DiagnosticsAverages averages;
    const auto start = std::chrono::steady_clock::now();
    for (std::uint64_t stepIndex = 0; stepIndex < parameters_.numberOfSteps; ++stepIndex) {
        const std::uint64_t stepNumber = stepIndex + 1;
        step();
        ++state.completedSteps;
        const bool outputDue = stepNumber % parameters_.outputIntervalSteps == 0 ||
                               stepNumber == parameters_.numberOfSteps;
        const auto interval = parameters_.diagnosticSampleIntervalSteps;
        const bool sampleDue = interval == 0 ? outputDue : state.completedSteps % interval == 0;
        if (outputDue || sampleDue) {
            state.time = static_cast<double>(startTime + static_cast<long double>(stepNumber) *
                                                             parameters_.timeStep);
            if (outputDue)
                ++state.frame;
            backend_->downloadState(state.wavefunction);
            backend_->evaluateCurrent(diagnosticNonlinearTerm_);
            if (backendIsRoot()) {
                const auto sample = sampleDiagnostics(
                    parameters_, *baseTransform_, state.wavefunction, diagnosticNonlinearTerm_,
                    forcingAmplitude_, stochasticQuarticInjectionWeight_);
                if (sampleDue) {
                    accumulateDiagnostics(sample, averages);
                    accumulateDiagnostics(sample, state.averages);
                }
                if (outputDue) {
                    writeOutputFrame(state, sample, averages);
                    std::cout << "time = " << state.time << " file = " << state.frame
                              << " Energy = " << sample.totalEnergy << '\n';
                }
            }
        }
    }
    if (backendIsRoot()) {
        const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
        std::cout << "time taken for code is = " << elapsed.count() << '\n';
    }
}
