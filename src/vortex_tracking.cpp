#include "vortex_diagnostics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {
// Rectangular Hungarian assignment, using the smaller set as rows and one
// unmatched column per row. Compute costs on demand with linear storage.
// The unmatched penalty first maximizes the number of valid matches, then
// minimizes their summed squared minimum-image displacements.
std::vector<std::size_t> assign(const Parameters &parameters, const std::vector<VortexTrack> &old,
                                const std::vector<DetectedVortex> &now,
                                const std::vector<std::size_t> &rows,
                                const std::vector<std::size_t> &columns, double radius) {
    if (rows.empty() || columns.empty())
        return std::vector<std::size_t>(columns.size(), old.size());
    const bool transpose = rows.size() > columns.size();
    const auto n = std::min(rows.size(), columns.size());
    const auto realColumns = std::max(rows.size(), columns.size());
    const auto m = realColumns + n;
    std::vector<double> u(n + 1), v(m + 1);
    std::vector<std::size_t> p(m + 1), way(m + 1);
    const double unmatched = static_cast<double>(n) + 1.0;
    const double invalid = unmatched * unmatched;
    const auto cost = [&](std::size_t row, std::size_t column) {
        if (column >= realColumns)
            return unmatched;
        const auto &a = old[rows[transpose ? column : row]];
        const auto &b = now[columns[transpose ? row : column]];
        const double dx = std::remainder(b.x - a.x, parameters.lx()) / radius;
        const double dy = std::remainder(b.y - a.y, parameters.ly()) / radius;
        const double distanceSquared = dx * dx + dy * dy;
        return distanceSquared <= 1.0 ? distanceSquared : invalid;
    };
    std::vector<double> minimum(m + 1);
    std::vector<bool> used(m + 1);
    for (std::size_t row = 1; row <= n; ++row) {
        p[0] = row;
        std::size_t column = 0;
        std::fill(minimum.begin(), minimum.end(), std::numeric_limits<double>::infinity());
        std::fill(used.begin(), used.end(), false);
        do {
            used[column] = true;
            const auto active = p[column];
            double delta = std::numeric_limits<double>::infinity();
            std::size_t next = 0;
            for (std::size_t j = 1; j <= m; ++j) {
                if (used[j])
                    continue;
                const double reduced = cost(active - 1, j - 1) - u[active] - v[j];
                if (reduced < minimum[j]) {
                    minimum[j] = reduced;
                    way[j] = column;
                }
                if (minimum[j] < delta) {
                    delta = minimum[j];
                    next = j;
                }
            }
            for (std::size_t j = 0; j <= m; ++j) {
                if (used[j]) {
                    u[p[j]] += delta;
                    v[j] -= delta;
                } else {
                    minimum[j] -= delta;
                }
            }
            column = next;
        } while (p[column] != 0);
        do {
            const auto previous = way[column];
            p[column] = p[previous];
            column = previous;
        } while (column != 0);
    }
    std::vector<std::size_t> result(columns.size(), old.size());
    for (std::size_t j = 1; j <= realColumns; ++j)
        if (p[j] != 0 && cost(p[j] - 1, j - 1) <= 1.0) {
            if (transpose)
                result[p[j] - 1] = rows[j - 1];
            else
                result[j - 1] = rows[p[j] - 1];
        }
    return result;
}
} // namespace

VortexTrackingSample updateVortexTracks(const Parameters &parameters, double time,
                                        std::uint64_t frame,
                                        const std::vector<DetectedVortex> &vortices,
                                        VortexTrackingState &state) {
    if (!std::isfinite(time) || time < 0.0 ||
        (state.initialized && (time <= state.time || frame <= state.frame)))
        throw std::runtime_error("vortex tracking requires increasing times and frames");
    for (const auto &vortex : vortices)
        if ((vortex.charge != 1 && vortex.charge != -1) || !std::isfinite(vortex.x) ||
            vortex.x < 0.0 || vortex.x >= parameters.lx() || !std::isfinite(vortex.y) ||
            vortex.y < 0.0 || vortex.y >= parameters.ly())
            throw std::runtime_error("invalid vortex detection for tracking");
    const double radius = parameters.vortexTrackingMaxDisplacement > 0.0
                              ? parameters.vortexTrackingMaxDisplacement
                              : std::min(4.0 * std::max(parameters.lx() / parameters.nx,
                                                        parameters.ly() / parameters.ny),
                                         0.49 * std::min(parameters.lx(), parameters.ly()));
    if (!std::isfinite(radius) || radius <= 0.0 ||
        radius >= 0.5 * std::min(parameters.lx(), parameters.ly()))
        throw std::runtime_error("invalid vortex tracking displacement limit");
    const auto &old = state.tracks;
    std::vector<std::size_t> matches(vortices.size(), old.size());
    if (state.initialized)
        for (const int charge : {-1, 1}) {
            std::vector<std::size_t> rows, columns;
            for (std::size_t i = 0; i < old.size(); ++i)
                if (old[i].charge == charge)
                    rows.push_back(i);
            for (std::size_t i = 0; i < vortices.size(); ++i)
                if (vortices[i].charge == charge)
                    columns.push_back(i);
            const auto assigned = assign(parameters, old, vortices, rows, columns, radius);
            for (std::size_t i = 0; i < columns.size(); ++i)
                matches[columns[i]] = assigned[i];
        }
    VortexTrackingSample result;
    result.matched.resize(vortices.size(), false);
    result.velocityX.resize(vortices.size());
    result.velocityY.resize(vortices.size());
    std::vector<bool> retained(old.size(), false);
    auto nextId = state.nextId;
    for (std::size_t i = 0; i < vortices.size(); ++i) {
        const auto &vortex = vortices[i];
        VortexTrack track;
        if (matches[i] < old.size()) {
            track = old[matches[i]];
            const double dx = std::remainder(vortex.x - track.x, parameters.lx());
            const double dy = std::remainder(vortex.y - track.y, parameters.ly());
            track.unwrappedX += dx;
            track.unwrappedY += dy;
            result.velocityX[i] = dx / (time - state.time);
            result.velocityY[i] = dy / (time - state.time);
            if (!std::isfinite(track.unwrappedX) || !std::isfinite(track.unwrappedY) ||
                !std::isfinite(result.velocityX[i]) || !std::isfinite(result.velocityY[i]))
                throw std::runtime_error("vortex trajectory or velocity became non-finite");
            retained[matches[i]] = true;
            result.matched[i] = true;
        } else {
            if (nextId == std::numeric_limits<std::uint64_t>::max())
                throw std::runtime_error("vortex track ID overflow");
            track = {nextId++, vortex.charge, vortex.x, vortex.y, vortex.x, vortex.y, time};
            result.born.push_back(track);
        }
        track.x = vortex.x;
        track.y = vortex.y;
        result.tracks.push_back(track);
    }
    for (std::size_t i = 0; i < old.size(); ++i)
        if (!retained[i])
            result.lost.push_back(old[i]);
    state = {nextId, true, time, frame, result.tracks};
    return result;
}
