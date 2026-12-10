BUILD_DIR ?= build/release
BUILD_TYPE ?= Release
JOBS ?= 4
ifdef CUDA_ARCHITECTURES
CUDA_ARCH_OPTION = "-DGP2D_CUDA_ARCHITECTURES=$(CUDA_ARCHITECTURES)"
endif

.PHONY: all cpu cpu-serial mpi cuda cuda-mixed exporter benchmark-backends initial test clean configure

all: configure
	cmake --build $(BUILD_DIR) -j$(JOBS)

configure:
	cmake -S . -B $(BUILD_DIR) -DCMAKE_BUILD_TYPE=$(BUILD_TYPE) $(CUDA_ARCH_OPTION)

cpu: configure
	cmake --build $(BUILD_DIR) --target gross_pitaevskii_cpu -j$(JOBS)

cpu-serial: configure
	cmake --build $(BUILD_DIR) --target gross_pitaevskii_cpu_serial -j$(JOBS)

mpi: configure
	cmake --build $(BUILD_DIR) --target gross_pitaevskii_mpi -j$(JOBS)

cuda: configure
	cmake --build $(BUILD_DIR) --target gross_pitaevskii_cuda -j$(JOBS)

cuda-mixed: configure
	cmake --build $(BUILD_DIR) --target gross_pitaevskii_cuda_mixed -j$(JOBS)

exporter: configure
	cmake --build $(BUILD_DIR) --target gp2d_hdf5_export -j$(JOBS)

benchmark-backends: configure
	cmake --build $(BUILD_DIR) --target gp2d_benchmark_cpu_serial gp2d_benchmark_cpu \
		gp2d_benchmark_mpi gp2d_benchmark_cuda gp2d_benchmark_cuda_mixed -j$(JOBS)

initial: configure
	cmake --build $(BUILD_DIR) --target gp2d_vortex_imprint gp2d_relax -j$(JOBS)

test: all
	ctest --test-dir $(BUILD_DIR) --output-on-failure

clean:
	cmake -E remove_directory build
