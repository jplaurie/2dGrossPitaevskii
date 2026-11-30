#pragma once

#include "backend.hpp"

#include <cstdint>
#include <vector>

struct DetectedVortex {
    int charge = 0;
    double x = 0.0, y = 0.0;
    double coreResidual = 0.0;
    std::size_t cellX = 0, cellY = 0;
};

struct VortexTrack {
    std::uint64_t id = 0;
    int charge = 0;
    double x = 0.0, y = 0.0;
    double unwrappedX = 0.0, unwrappedY = 0.0;
    double birthTime = 0.0;
};

struct VortexTrackingState {
    std::uint64_t nextId = 0;
    bool initialized = false;
    double time = 0.0;
    std::uint64_t frame = 0;
    std::vector<VortexTrack> tracks;
};

struct VortexTrackingSample {
    // Same ordering as detections. New tracks have no measured velocity.
    std::vector<VortexTrack> tracks, born, lost;
    std::vector<bool> matched;
    std::vector<double> velocityX, velocityY;
};

VortexTrackingSample updateVortexTracks(const Parameters &parameters, double time,
                                        std::uint64_t frame,
                                        const std::vector<DetectedVortex> &vortices,
                                        VortexTrackingState &state);

std::vector<DetectedVortex> detectVortices(const Parameters &parameters,
                                           const std::vector<Complex> &physical);

void prepareVortexDiagnostics(const Parameters &parameters, bool restarting);
void writeVortexDiagnostics(const Parameters &parameters, double time, std::uint64_t frame,
                            const std::vector<Complex> &physical, VortexTrackingState &tracking);
