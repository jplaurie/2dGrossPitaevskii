#pragma once

#include "parameters.hpp"

#include <array>
#include <filesystem>

struct DiagnosticCsv {
    const char *name;
    const char *header;
    bool Parameters::*enabled = nullptr;
};

// Journal versions refer to entries by position. Append new files under a new journal version.
inline constexpr std::array diagnosticCsvs{
    DiagnosticCsv{"diagnostics.csv",
                  "time,frame,total_energy,kinetic_energy,potential_energy,nonlinear_"
                  "energy,"
                  "wave_action,wave_action_dissipation_hypo,wave_action_dissipation_hyper,"
                  "quadratic_energy_dissipation_hypo,quadratic_energy_dissipation_hyper,"
                  "total_energy_dissipation_hypo,total_energy_dissipation_hyper,"
                  "expected_full_energy_injection"},
    DiagnosticCsv{"spectra.csv",
                  "time,frame,wavenumber,wave_action_spectrum,quadratic_energy_spectrum,"
                  "segment_mean_wave_action_spectrum,segment_mean_quadratic_energy_"
                  "spectrum"},
    DiagnosticCsv{"fluxes.csv", "time,frame,wavenumber,wave_action_flux,full_energy_flux,"
                                "segment_mean_wave_action_flux,segment_mean_full_energy_flux"},
    DiagnosticCsv{"modes.csv",
                  "time,frame,psi_1_0_real,psi_1_0_imag,psi_0_1_real,"
                  "psi_0_1_imag,psi_1_1_real,psi_1_1_imag,psi_2_1_real,"
                  "psi_2_1_imag,psi_0_3_real,psi_0_3_imag",
                  &Parameters::writeModeDiagnostics},
    DiagnosticCsv{"vortices.csv", "time,frame,positive_vortices,negative_vortices,total_vortices",
                  &Parameters::writeVortexDiagnostics},
    DiagnosticCsv{"vortex_positions.csv",
                  "time,frame,index,x,y,circulation,cell_x,cell_y,core_residual",
                  &Parameters::writeVortexDiagnostics},
    DiagnosticCsv{"averages.csv",
                  "time,frame,wavenumber,sample_count,sample_mean_wave_action_spectrum,"
                  "sample_mean_quadratic_energy_spectrum,sample_mean_wave_action_flux,"
                  "sample_mean_full_energy_flux"},
    DiagnosticCsv{
        "vortex_tracks.csv",
        "time,frame,track_id,circulation,x,y,unwrapped_x,unwrapped_y,velocity_x,velocity_y,age",
        &Parameters::writeVortexDiagnostics},
    DiagnosticCsv{"vortex_events.csv",
                  "time,frame,event,track_id,circulation,last_x,last_y,birth_time,observed_age",
                  &Parameters::writeVortexDiagnostics},
};

std::filesystem::path wavefunctionPath(const Parameters &parameters, std::uint64_t frame);
std::filesystem::path checkpointPath(const Parameters &parameters, std::uint64_t frame);
std::filesystem::path hdf5WavefunctionPath(const Parameters &parameters, std::uint64_t frame);
