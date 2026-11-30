#include "vortex_diagnostics.hpp"

#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>

namespace {
void require(bool value, const char *message) {
    if (!value)
        throw std::runtime_error(message);
}

template <class F> void rejects(F operation) {
    try {
        operation();
    } catch (const std::runtime_error &) {
        return;
    }
    throw std::runtime_error("invalid tracking operation was accepted");
}

void checkAgainstExhaustiveAssignment() {
    Parameters p;
    p.vortexTrackingMaxDisplacement = 0.3;
    std::mt19937_64 random(85127);
    std::uniform_real_distribution<double> position(1.0, 1.6);
    // Exhaustive enumeration is an independent oracle for both rectangular
    // orientations, including cases where matching must create or lose tracks.
    for (std::size_t oldCount = 0; oldCount <= 4; ++oldCount)
        for (std::size_t newCount = 0; newCount <= 4; ++newCount)
            for (int trial = 0; trial < 8; ++trial) {
                std::vector<DetectedVortex> old(oldCount), now(newCount);
                for (auto *field : {&old, &now})
                    for (auto &vortex : *field)
                        vortex = {1, position(random), position(random)};
                VortexTrackingState state;
                updateVortexTracks(p, 0.0, 0, old, state);
                const auto actual = updateVortexTracks(p, 1.0, 1, now, state);
                const auto cost = [&](std::size_t a, std::size_t b) {
                    const double dx = old[a].x - now[b].x, dy = old[a].y - now[b].y;
                    return (dx * dx + dy * dy) /
                           (p.vortexTrackingMaxDisplacement * p.vortexTrackingMaxDisplacement);
                };
                std::size_t bestCount = 0;
                double bestCost = 0.0;
                std::vector<bool> used(oldCount, false);
                std::function<void(std::size_t, std::size_t, double)> enumerate =
                    [&](std::size_t b, std::size_t count, double sum) {
                        if (b == newCount) {
                            if (count > bestCount || (count == bestCount && sum < bestCost)) {
                                bestCount = count;
                                bestCost = sum;
                            }
                            return;
                        }
                        enumerate(b + 1, count, sum);
                        for (std::size_t a = 0; a < oldCount; ++a)
                            if (!used[a] && cost(a, b) <= 1.0) {
                                used[a] = true;
                                enumerate(b + 1, count + 1, sum + cost(a, b));
                                used[a] = false;
                            }
                    };
                enumerate(0, 0, 0.0);
                std::size_t actualCount = 0;
                double actualCost = 0.0;
                for (std::size_t b = 0; b < newCount; ++b)
                    if (actual.matched[b]) {
                        ++actualCount;
                        actualCost += cost(actual.tracks[b].id, b);
                    }
                require(actualCount == bestCount && std::abs(actualCost - bestCost) < 1.e-12,
                        "tracking disagrees with exhaustive minimum-cost maximum matching");
            }
}
} // namespace

int main() {
    try {
        checkAgainstExhaustiveAssignment();
        Parameters p;
        p.nx = p.ny = 32;
        p.vortexTrackingMaxDisplacement = 0.5;
        VortexTrackingState state;
        auto first =
            updateVortexTracks(p, 0.0, 0, {{1, p.lx() - 0.1, p.ly() - 0.1}, {-1, 2.0, 2.0}}, state);
        require(first.born.size() == 2 && !first.matched[0], "new identities were not recorded");
        const auto positiveId = first.tracks[0].id, negativeId = first.tracks[1].id;
        auto crossed = updateVortexTracks(p, 0.5, 1, {{-1, 2.05, 2.0}, {1, 0.1, 0.2}}, state);
        require(crossed.tracks[1].id == positiveId && crossed.tracks[0].id == negativeId,
                "reordered detections changed identities");
        require(std::abs(crossed.tracks[1].unwrappedX - (p.lx() + 0.1)) < 1.e-12 &&
                    std::abs(crossed.tracks[1].unwrappedY - (p.ly() + 0.2)) < 1.e-12,
                "periodic crossing was not unwrapped");
        require(std::abs(crossed.velocityX[1] - 0.4) < 1.e-12 &&
                    std::abs(crossed.velocityY[1] - 0.6) < 1.e-12,
                "velocity used a wrapped displacement or incorrect time interval");
        auto lost = updateVortexTracks(p, 1.0, 2, {}, state);
        require(lost.lost.size() == 2 && state.tracks.empty(), "disappearances were not recorded");
        auto returned = updateVortexTracks(p, 2.0, 3, {{1, 0.1, 0.2}}, state);
        require(returned.tracks[0].id > negativeId, "a lost identity was reused");
        auto charge = updateVortexTracks(p, 3.0, 4, {{-1, 0.1, 0.2}}, state);
        require(charge.born.size() == 1 && charge.lost.size() == 1,
                "opposite charges were matched");
        auto distant = updateVortexTracks(p, 4.0, 5, {{-1, 2.0, 2.0}}, state);
        require(!distant.matched[0] && distant.lost.size() == 1,
                "a distant vortex was matched beyond the displacement limit");
        rejects([&] { updateVortexTracks(p, 4.0, 6, {}, state); });
        rejects([&] { updateVortexTracks(p, 5.0, 5, {}, state); });
        rejects([&] { updateVortexTracks(p, 5.0, 6, {{0, 1.0, 1.0}}, state); });

        // Greedy matching would give the first detection to old track 0 and
        // lose track 1. A global assignment must retain both identities.
        state = {};
        p.vortexTrackingMaxDisplacement = 0.3;
        first = updateVortexTracks(p, 0.0, 0, {{1, 1.0, 1.0}, {1, 1.3, 1.0}}, state);
        auto global = updateVortexTracks(p, 1.0, 1, {{1, 1.1, 1.0}, {1, 0.8, 1.0}}, state);
        require(global.tracks[0].id == first.tracks[1].id &&
                    global.tracks[1].id == first.tracks[0].id && global.born.empty(),
                "tracking did not maximize the number of valid matches");
        auto shortest = updateVortexTracks(p, 1.5, 2, {{1, 0.85, 1.0}, {1, 1.05, 1.0}}, state);
        require(shortest.tracks[0].id == first.tracks[0].id &&
                    shortest.tracks[1].id == first.tracks[1].id,
                "tracking did not minimize distance among full matchings");
        state.nextId = std::numeric_limits<std::uint64_t>::max();
        rejects([&] { updateVortexTracks(p, 2.0, 3, {{-1, 0.1, 0.1}}, state); });
        require(state.frame == 2, "failed matching partially committed tracker state");
        std::cout << "vortex tracking handles periodicity, assignment, losses, and invalid input\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
