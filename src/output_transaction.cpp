#include "io_utils.hpp"
#include "output.hpp"

#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>

namespace {
constexpr std::array csvNames{"diagnostics.csv", "spectra.csv",       "fluxes.csv",
                              "modes.csv",       "vortices.csv",      "vortex_positions.csv",
                              "averages.csv",    "vortex_tracks.csv", "vortex_events.csv"};

std::array<std::filesystem::path, 3> frameFiles(const Parameters &parameters, std::uint64_t frame) {
    std::ostringstream suffix;
    suffix << std::setw(8) << std::setfill('0') << frame;
    return {parameters.dataDirectory / ("wavefunction_" + suffix.str() + ".dat"),
            parameters.dataDirectory / ("checkpoint_" + suffix.str() + ".bin"),
            parameters.dataDirectory / ("wavefunction_" + suffix.str() + ".h5")};
}

std::filesystem::path appended(const std::filesystem::path &path, const char *suffix) {
    return path.string() + suffix;
}

std::optional<std::uint64_t> committedFrame(const Parameters &parameters) {
    const auto path = parameters.dataDirectory / "restart_state.txt";
    if (!std::filesystem::exists(path))
        return std::nullopt;
    std::ifstream in(path);
    std::string format, key;
    double time = 0.0;
    std::uint64_t frame = 0;
    if (!(in >> format) || (format != "gp2d_restart_v1" && format != "gp2d_restart_v2") ||
        !(in >> key >> time) || key != "time" || !(in >> key >> frame) || key != "frame")
        throw std::runtime_error("cannot recover output with malformed restart metadata");
    return frame;
}

struct Journal {
    std::uint64_t frame{};
    bool previousMetadata{};
    std::uint64_t previousFrame{};
    std::size_t csvCount = csvNames.size();
    std::array<bool, csvNames.size()> csvExisted{};
    std::array<std::uintmax_t, csvNames.size()> csvSizes{};
    std::size_t frameFileCount = 3;
    std::array<bool, 3> frameExisted{};
};

Journal readJournal(const Parameters &parameters) {
    std::ifstream in(parameters.dataDirectory / "output_transaction.txt");
    std::string format, directory;
    Journal journal;
    if (!(in >> format >> std::quoted(directory) >> journal.frame >> journal.previousMetadata >>
          journal.previousFrame) ||
        (format != "gp2d_output_transaction_v1" && format != "gp2d_output_transaction_v2" &&
         format != "gp2d_output_transaction_v3" && format != "gp2d_output_transaction_v4"))
        throw std::runtime_error("malformed output transaction journal");
    journal.csvCount = format == "gp2d_output_transaction_v1"   ? 4
                       : format == "gp2d_output_transaction_v2" ? 5
                       : format == "gp2d_output_transaction_v3" ? 6
                                                                : csvNames.size();
    journal.frameFileCount =
        (format == "gp2d_output_transaction_v3" || format == "gp2d_output_transaction_v4") ? 3 : 2;
    if (std::filesystem::canonical(parameters.outputDirectory) != std::filesystem::path(directory))
        throw std::runtime_error(
            "recover the interrupted run using its original outputDirectory: " + directory);
    for (std::size_t i = 0; i < journal.csvCount; ++i)
        if (!(in >> journal.csvExisted[i] >> journal.csvSizes[i]))
            throw std::runtime_error("malformed CSV offsets in output journal");
    for (std::size_t i = 0; i < journal.frameFileCount; ++i)
        if (!(in >> journal.frameExisted[i]))
            throw std::runtime_error("malformed frame records in output journal");
    if (!(in >> std::ws).eof())
        throw std::runtime_error("unexpected data in output transaction journal");
    return journal;
}

void removeJournal(const Parameters &parameters) {
    std::filesystem::remove(parameters.dataDirectory / "output_transaction.txt");
    std::filesystem::remove(parameters.dataDirectory / "output_transaction.tmp");
}
} // namespace

bool recoverOutputTransaction(const Parameters &parameters) {
    if (!std::filesystem::exists(parameters.dataDirectory / "output_transaction.txt"))
        return false;
    const Journal journal = readJournal(parameters);
    const auto committed = committedFrame(parameters);
    if (committed && *committed == journal.frame) {
        finishOutputTransaction(parameters);
        return false;
    }
    if (committed.has_value() != journal.previousMetadata ||
        (committed && *committed != journal.previousFrame))
        throw std::runtime_error(
            "restart metadata does not match the interrupted output transaction");
    for (std::size_t i = 0; i < journal.csvCount; ++i) {
        const auto path = parameters.outputDirectory / csvNames[i];
        if (journal.csvExisted[i] && (!std::filesystem::exists(path) ||
                                      std::filesystem::file_size(path) < journal.csvSizes[i]))
            throw std::runtime_error("committed CSV data is missing: " + path.string());
    }
    for (std::size_t i = 0; i < journal.csvCount; ++i) {
        const auto path = parameters.outputDirectory / csvNames[i];
        if (journal.csvExisted[i])
            std::filesystem::resize_file(path, journal.csvSizes[i]);
        else
            std::filesystem::remove(path);
    }
    const auto files = frameFiles(parameters, journal.frame);
    for (std::size_t i = 0; i < journal.frameFileCount; ++i) {
        const auto backup = appended(files[i], ".previous");
        if (std::filesystem::exists(backup))
            std::filesystem::rename(backup, files[i]);
        else if (!journal.frameExisted[i])
            std::filesystem::remove(files[i]);
        std::filesystem::remove(appended(files[i], ".tmp"));
    }
    std::filesystem::remove(parameters.dataDirectory / "restart_state.tmp");
    removeJournal(parameters);
    std::cout << "recovered interrupted output frame " << journal.frame << '\n';
    return journal.frame == 0 && !committed;
}

void beginOutputTransaction(const Parameters &parameters, std::uint64_t frame) {
    if (std::filesystem::exists(parameters.dataDirectory / "output_transaction.txt"))
        throw std::runtime_error("an output transaction is already active");
    Journal journal;
    journal.frame = frame;
    const auto previous = committedFrame(parameters);
    if (previous && frame <= *previous)
        throw std::runtime_error("output transaction frame must follow the committed frame");
    journal.previousMetadata = previous.has_value();
    journal.previousFrame = previous.value_or(0);
    const auto files = frameFiles(parameters, frame);
    for (std::size_t i = 0; i < files.size(); ++i) {
        journal.frameExisted[i] = std::filesystem::exists(files[i]);
        if (journal.frameExisted[i] &&
            (!parameters.overwriteOutput || !std::filesystem::is_regular_file(files[i])))
            throw std::runtime_error("refusing to overwrite output frame file: " +
                                     files[i].string());
        for (const char *suffix : {".tmp", ".previous"})
            if (std::filesystem::exists(appended(files[i], suffix)))
                throw std::runtime_error("untracked temporary output file: " +
                                         appended(files[i], suffix).string());
    }
    for (std::size_t i = 0; i < csvNames.size(); ++i) {
        const auto path = parameters.outputDirectory / csvNames[i];
        journal.csvExisted[i] = std::filesystem::exists(path);
        if (journal.csvExisted[i])
            journal.csvSizes[i] = std::filesystem::file_size(path);
    }
    const auto temporary = parameters.dataDirectory / "output_transaction.tmp";
    std::ofstream out(temporary);
    out << "gp2d_output_transaction_v4\n"
        << std::quoted(std::filesystem::canonical(parameters.outputDirectory).string()) << '\n'
        << journal.frame << ' ' << journal.previousMetadata << ' ' << journal.previousFrame << '\n';
    for (std::size_t i = 0; i < csvNames.size(); ++i)
        out << journal.csvExisted[i] << ' ' << journal.csvSizes[i] << '\n';
    for (const bool existed : journal.frameExisted)
        out << existed << '\n';
    closeChecked(out, "cannot write output transaction journal");
    std::filesystem::rename(temporary, parameters.dataDirectory / "output_transaction.txt");
    for (std::size_t i = 0; i < files.size(); ++i)
        if (journal.frameExisted[i])
            std::filesystem::rename(files[i], appended(files[i], ".previous"));
}

void finishOutputTransaction(const Parameters &parameters) {
    const Journal journal = readJournal(parameters);
    if (committedFrame(parameters) != std::optional{journal.frame})
        throw std::runtime_error("cannot finish an uncommitted output transaction");
    for (const auto &path : frameFiles(parameters, journal.frame)) {
        std::filesystem::remove(appended(path, ".previous"));
        std::filesystem::remove(appended(path, ".tmp"));
    }
    removeJournal(parameters);
}

void writeRunRecords(const Parameters &parameters, const std::string &backend, double time,
                     std::uint64_t frame, const std::vector<double> &amplitude,
                     std::size_t forcedModes, double waveCoefficient,
                     double quadraticEnergyCoefficient) {
    const auto history = parameters.outputDirectory / "segments";
    std::filesystem::create_directories(history);
    std::filesystem::path segment;
    for (std::uint64_t index = 1;; ++index) {
        std::ostringstream name;
        name << "segment_" << std::setw(8) << std::setfill('0') << index;
        segment = history / name.str();
        if (std::filesystem::create_directory(segment))
            break;
    }
    writeParameterRecord(parameters, backend, segment);
    Parameters segmentParameters = parameters;
    segmentParameters.outputDirectory = segment;
    writeForcingFiles(segmentParameters, amplitude, forcedModes, waveCoefficient,
                      quadraticEnergyCoefficient);
    std::ofstream manifest(segment / "segment.txt");
    manifest << std::setprecision(17) << "startTime " << time << "\nstartFrame " << frame
             << "\nnonlinearModel projected_density_v1\n"
             << "stochasticUpdate exact_linear_covariance_indexed_modes_v2\n";
    closeChecked(manifest, "cannot write run segment record");
    for (const char *name :
         {"resolved_parameters.txt", "forcing_summary.csv", "forcing_spectrum.csv"}) {
        const auto temporary = parameters.outputDirectory / (std::string(name) + ".tmp");
        std::filesystem::copy_file(segment / name, temporary,
                                   std::filesystem::copy_options::overwrite_existing);
        std::filesystem::rename(temporary, parameters.outputDirectory / name);
    }
}
