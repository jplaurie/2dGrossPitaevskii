#pragma once

#include "backend.hpp"
#include "fftw_utils.hpp"
#include "vortex_diagnostics.hpp"

#include <cstdint>
#include <string>
#include <vector>

struct DiagnosticsAverages {
    std::vector<double> waveActionSpectrum;
    std::vector<double> quadraticEnergySpectrum;
    std::vector<double> waveActionFlux;
    std::vector<double> fullEnergyFlux;
    std::uint64_t count = 0;
};

struct DiagnosticsSample {
    double totalEnergy = 0.0, kineticEnergy = 0.0, potentialEnergy = 0.0;
    double nonlinearEnergy = 0.0, waveAction = 0.0;
    double waveHypo = 0.0, waveHyper = 0.0, quadraticHypo = 0.0, quadraticHyper = 0.0;
    double totalEnergyHypo = 0.0, totalEnergyHyper = 0.0, expectedFullEnergyInjection = 0.0;
    std::vector<double> waveActionSpectrum, quadraticEnergySpectrum, waveActionFlux, fullEnergyFlux;
};

struct RestartState {
    double time = 0.0;
    std::uint64_t frame = 0;
    std::uint64_t randomSeed = 0;
    SpectralField wavefunction;
    std::string randomEngineState;
    std::string randomDistributionState;
    bool restarting = false;
    std::uint64_t completedSteps = 0;
    DiagnosticsAverages averages;
    VortexTrackingState vortexTracking;
};

bool recoverOutputTransaction(const Parameters &parameters);
void beginOutputTransaction(const Parameters &parameters, std::uint64_t frame);
void finishOutputTransaction(const Parameters &parameters);
void writeRunRecords(const Parameters &parameters, const std::string &backend, double time,
                     std::uint64_t frame, const std::vector<double> &amplitude,
                     std::size_t forcedModes, double waveActionInjectionCoefficient,
                     double quadraticEnergyInjectionCoefficient);

RestartState readRestart(const Parameters &parameters, BaseTransform &transform, bool isRoot);
void prepareOutputFiles(const Parameters &parameters, bool restarting, std::uint64_t restartFrame);
void writePhysicalWavefunction(const Parameters &parameters, const std::vector<Complex> &physical,
                               double time, std::uint64_t frame);
DiagnosticsSample sampleDiagnostics(const Parameters &parameters, BaseTransform &transform,
                                    const SpectralField &wavefunction,
                                    const SpectralField &nonlinear,
                                    const std::vector<double> &forcingAmplitude,
                                    const std::vector<double> &stochasticQuarticInjectionWeight);
void accumulateDiagnostics(const DiagnosticsSample &sample, DiagnosticsAverages &averages);
void writeDiagnostics(const Parameters &parameters, double time, std::uint64_t frame,
                      const SpectralField &wavefunction, const DiagnosticsSample &sample,
                      const DiagnosticsAverages &segmentAverages,
                      const DiagnosticsAverages &persistentAverages);
void writeRestart(const Parameters &parameters, double time, std::uint64_t frame,
                  const SpectralField &wavefunction, const std::string &randomEngineState,
                  const std::string &randomDistributionState, const RestartState &statistics);
void writeForcingFiles(const Parameters &parameters, const std::vector<double> &amplitude,
                       std::size_t forcedModes, double waveActionInjectionCoefficient,
                       double quadraticEnergyInjectionCoefficient);
