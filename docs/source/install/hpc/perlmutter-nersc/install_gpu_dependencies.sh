#!/bin/bash
#
# Copyright 2023 The ImpactX Community
#
# This file is part of ImpactX.
#
# Author: Axel Huebl
# License: BSD-3-Clause-LBNL

# Exit on first error encountered #############################################
#
set -eu -o pipefail


# Check: ######################################################################
#
#   Was perlmutter_gpu_impactx.profile sourced and configured correctly?
if [ -z ${proj-} ]; then echo "WARNING: The 'proj' variable is not yet set in your perlmutter_gpu_impactx.profile file! Please edit its line 2 to continue!"; exit 1; fi


# Check $proj variable is correct and has a corresponding CFS directory #######
#
if [ ! -d "${CFS}/${proj}/" ]
then
    echo "WARNING: The directory ${CFS}/${proj}/ does not exist!"
    echo "Is the \$proj environment variable of value \"$proj\" correctly set? "
    echo "Please edit line 2 of your perlmutter_gpu_impactx.profile file to continue!"
    exit
fi


# Remove old dependencies #####################################################
#
SW_DIR="${CFS}/${proj}/${USER}/sw/perlmutter/gpu"
rm -rf ${SW_DIR}
mkdir -p ${SW_DIR}

# remove common user mistakes in python, located in .local instead of a venv
python3 -m pip uninstall -qq -y impactx
python3 -m pip uninstall -qqq -y mpi4py 2>/dev/null || true

# clean out caches, e.g., depending on old system modules
python3 -m pip cache purge || true
rm -rf ${HOME}/.cupy/kernel_cache ${HOME}/.nv/ComputeCache ${HOME}/.cache/numba ${HOME}/.triton


# General extra dependencies ##################################################
#

# build parallelism
PARALLEL=16

# tmpfs build directory: avoids issues often seen with $HOME and is faster
build_dir=$(mktemp -d)

# CCache (compiler cache)
curl -Lo ${build_dir}/ccache.tar.xz https://github.com/ccache/ccache/releases/download/v4.10.2/ccache-4.10.2-linux-x86_64.tar.xz
tar -xf ${build_dir}/ccache.tar.xz -C ${build_dir}
mv ${build_dir}/ccache-4.10.2-linux-x86_64 ${SW_DIR}/ccache-4.10.2

# Boost (header-only libraries, for the synmadx MAD-X lattice parser)
curl -Lo ${build_dir}/boost.tar.gz https://archives.boost.io/release/1.82.0/source/boost_1_82_0.tar.gz
tar -xzf ${build_dir}/boost.tar.gz -C ${build_dir}
rm -rf ${build_dir}/boost.tar.gz
(
  cd ${build_dir}/boost_1_82_0
  ./bootstrap.sh --with-libraries=headers --prefix=${SW_DIR}/boost-1.82.0
  ./b2 cxxflags="-std=c++20" install -j ${PARALLEL}
)
rm -rf ${build_dir}/boost_1_82_0

# c-blosc2 (I/O compression)
if [ -d $HOME/src/c-blosc2 ]
then
  cd $HOME/src/c-blosc2
  git fetch --prune --tags
  git checkout v2.23.1
  cd -
else
  git clone -b v2.23.1 https://github.com/Blosc/c-blosc2.git $HOME/src/c-blosc2
fi
cmake -S $HOME/src/c-blosc2 -B ${build_dir}/c-blosc2-pm-gpu-build -DBUILD_STATIC=OFF -DBUILD_TESTS=OFF -DBUILD_FUZZERS=OFF -DBUILD_BENCHMARKS=OFF -DBUILD_EXAMPLES=OFF -DDEACTIVATE_AVX2=OFF -DCMAKE_INSTALL_PREFIX=${SW_DIR}/c-blosc2-2.23.1
cmake --build ${build_dir}/c-blosc2-pm-gpu-build --target install --parallel ${PARALLEL}
rm -rf ${build_dir}/c-blosc2-pm-gpu-build

# ADIOS2
if [ -d $HOME/src/adios2 ]
then
  cd $HOME/src/adios2
  git fetch --prune --tags
  git checkout v2.12.1
  cd -
else
  git clone -b v2.12.1 https://github.com/ornladios/ADIOS2.git $HOME/src/adios2
fi
cmake -S $HOME/src/adios2 -B ${build_dir}/adios2-pm-gpu-build -DADIOS2_USE_Blosc2=ON -DADIOS2_USE_Fortran=OFF -DADIOS2_USE_Python=OFF -DADIOS2_USE_ZeroMQ=OFF -DCMAKE_INSTALL_PREFIX=${SW_DIR}/adios2-2.12.1
cmake --build ${build_dir}/adios2-pm-gpu-build --target install -j ${PARALLEL}
rm -rf ${build_dir}/adios2-pm-gpu-build


# Python ######################################################################
#
python3 -m pip install --upgrade pip
python3 -m pip install --upgrade virtualenv
rm -rf ${SW_DIR}/venvs/impactx
python3 -m venv ${SW_DIR}/venvs/impactx
source ${SW_DIR}/venvs/impactx/bin/activate
python3 -m pip install --upgrade pip
python3 -m pip install --upgrade build
python3 -m pip install --upgrade packaging
python3 -m pip install --upgrade wheel
python3 -m pip install --upgrade setuptools[core]
python3 -m pip install --upgrade cython
python3 -m pip install --upgrade numpy
python3 -m pip install --upgrade pandas
python3 -m pip install --upgrade scipy
MPICC="cc -target-accel=nvidia80 -shared" python3 -m pip install --upgrade mpi4py --no-cache-dir --no-build-isolation --no-binary mpi4py
python3 -m pip install --upgrade openpmd-api
python3 -m pip install --upgrade matplotlib
python3 -m pip install --upgrade yt
# install or update impactx dependencies
python3 -m pip install --upgrade -r $HOME/src/impactx/requirements.txt
python3 -m pip install --upgrade cupy-cuda13x  # CUDA 13 compatible wheel
python3 -m pip install --upgrade torch --index-url https://download.pytorch.org/whl/cu132  # CUDA 13.2 compatible wheel


# Ascent (in situ visualization) ##############################################
#
#   Conduit, Viskores and Ascent: development branches
#   Camp, RAJA and Umpire: CUDA 13 support needs their 2026.07 releases,
#                          which require C++20
#   Python modules of Conduit and Ascent are installed into the venv above.
python_site_packages=$(python3 -c 'import sysconfig; print(sysconfig.get_path("platlib"))')

# Caliper (performance annotations in Conduit and Ascent)
if [ -d $HOME/src/caliper ]
then
  git -C $HOME/src/caliper fetch --prune --tags
else
  git clone https://github.com/LLNL/Caliper.git $HOME/src/caliper
fi
git -C $HOME/src/caliper checkout v2.11.0
cmake -S $HOME/src/caliper -B ${build_dir}/caliper-pm-gpu-build \
  -DCMAKE_BUILD_TYPE=Release           \
  -DCMAKE_INSTALL_LIBDIR=lib           \
  -DBUILD_TESTING=OFF                  \
  -DWITH_MPI=ON                        \
  -DCMAKE_INSTALL_PREFIX=${SW_DIR}/caliper-2.11.0
cmake --build ${build_dir}/caliper-pm-gpu-build --target install --parallel ${PARALLEL}
rm -rf ${build_dir}/caliper-pm-gpu-build

# Conduit (mesh data model, used by AMReX, Catalyst and Ascent)
if [ -d $HOME/src/conduit ]
then
  git -C $HOME/src/conduit fetch --prune --tags
else
  git clone https://github.com/LLNL/conduit.git $HOME/src/conduit
fi
git -C $HOME/src/conduit checkout aeefa9d85ebf92e2d048fe28a3c0bce6fb4898ec  # develop, 2026-11-19
git -C $HOME/src/conduit submodule update --init --recursive
cmake -S $HOME/src/conduit/src -B ${build_dir}/conduit-pm-gpu-build \
  -DCMAKE_BUILD_TYPE=Release           \
  -DBUILD_SHARED_LIBS=ON               \
  -DENABLE_TESTS=OFF                   \
  -DENABLE_EXAMPLES=OFF                \
  -DENABLE_DOCS=OFF                    \
  -DENABLE_FORTRAN=OFF                 \
  -DENABLE_MPI=ON                      \
  -DENABLE_FIND_MPI=OFF                \
  -DENABLE_PYTHON=ON                   \
  -DPYTHON_EXECUTABLE=$(which python3) \
  -DPYTHON_MODULE_INSTALL_PREFIX=${python_site_packages} \
  -DHDF5_DIR=${HDF5_DIR}               \
  -DCALIPER_DIR=${SW_DIR}/caliper-2.11.0 \
  -DCMAKE_INSTALL_PREFIX=${SW_DIR}/conduit-develop-aeefa9d
cmake --build ${build_dir}/conduit-pm-gpu-build --target install --parallel ${PARALLEL}
rm -rf ${build_dir}/conduit-pm-gpu-build

# Catalyst 2 (in situ API; Ascent builds an implementation for it)
if [ -d $HOME/src/catalyst ]
then
  git -C $HOME/src/catalyst fetch --prune --tags
else
  git clone https://gitlab.kitware.com/paraview/catalyst.git $HOME/src/catalyst
fi
git -C $HOME/src/catalyst checkout v2.1.0
cmake -S $HOME/src/catalyst -B ${build_dir}/catalyst-pm-gpu-build \
  -DCMAKE_BUILD_TYPE=Release           \
  -DCMAKE_INSTALL_LIBDIR=lib           \
  -DCATALYST_BUILD_TESTING=OFF         \
  -DCATALYST_USE_MPI=ON                \
  -DCATALYST_WITH_EXTERNAL_CONDUIT=ON  \
  -DConduit_DIR=${SW_DIR}/conduit-develop-aeefa9d/lib/cmake/conduit \
  -DCMAKE_INSTALL_PREFIX=${SW_DIR}/catalyst-2.1.0
cmake --build ${build_dir}/catalyst-pm-gpu-build --target install --parallel ${PARALLEL}
rm -rf ${build_dir}/catalyst-pm-gpu-build

# Viskores (formerly VTK-m, rendering for Ascent)
#   main branch with https://github.com/Viskores/viskores/pull/480 applied,
#   which adds the ScalarRenderer::Render(rays) that Ascent uses
if [ -d $HOME/src/viskores ]
then
  git -C $HOME/src/viskores fetch --prune --tags
else
  git clone https://github.com/Viskores/viskores.git $HOME/src/viskores
fi
git -C $HOME/src/viskores fetch https://github.com/Viskores/viskores.git pull/480/head
#   --force: discards local changes, i.e., PR #480 applied by an earlier run
git -C $HOME/src/viskores checkout --detach --force a42fc8f0cae1c79ba8f70179623e3062cc6ab027  # main, 2026-11-26
git -C $HOME/src/viskores cherry-pick --no-commit a970d48e0e57bb592dd75ab34935cec240584558 d185e29c145e7f335d2faf115d4d3763d5334198
cmake -S $HOME/src/viskores -B ${build_dir}/viskores-pm-gpu-build \
  -DCMAKE_BUILD_TYPE=Release           \
  -DBUILD_SHARED_LIBS=ON               \
  -DBUILD_TESTING=OFF                  \
  -DViskores_ENABLE_TESTING=OFF        \
  -DViskores_ENABLE_EXAMPLES=OFF       \
  -DViskores_ENABLE_BENCHMARKS=OFF     \
  -DViskores_ENABLE_CUDA=ON            \
  -DCMAKE_CUDA_ARCHITECTURES=80        \
  -DViskores_ENABLE_OPENMP=OFF         \
  -DViskores_ENABLE_MPI=ON             \
  -DViskores_ENABLE_RENDERING=ON       \
  -DViskores_USE_64BIT_IDS=OFF         \
  -DViskores_USE_DOUBLE_PRECISION=ON   \
  -DViskores_USE_DEFAULT_TYPES_FOR_ASCENT=OFF \
  -DCMAKE_INSTALL_PREFIX=${SW_DIR}/viskores-main-a42fc8f
cmake --build ${build_dir}/viskores-pm-gpu-build --target install --parallel ${PARALLEL}
rm -rf ${build_dir}/viskores-pm-gpu-build

# Camp (portability metaprogramming for RAJA and Umpire)
if [ -d $HOME/src/camp ]
then
  git -C $HOME/src/camp fetch --prune --tags
else
  git clone https://github.com/LLNL/camp.git $HOME/src/camp
fi
git -C $HOME/src/camp checkout v2026.07.2
git -C $HOME/src/camp submodule update --init --recursive
cmake -S $HOME/src/camp -B ${build_dir}/camp-pm-gpu-build \
  -DCMAKE_BUILD_TYPE=Release           \
  -DBUILD_SHARED_LIBS=ON               \
  -DENABLE_TESTS=OFF                   \
  -DENABLE_EXAMPLES=OFF                \
  -DENABLE_CUDA=ON                     \
  -DCMAKE_CUDA_ARCHITECTURES=80        \
  -DCMAKE_INSTALL_PREFIX=${SW_DIR}/camp-2026.07.2
cmake --build ${build_dir}/camp-pm-gpu-build --target install --parallel ${PARALLEL}
rm -rf ${build_dir}/camp-pm-gpu-build

# RAJA (parallel loops for Ascent expressions and Devil Ray)
#   vectorization off: its AVX2 register types do not compile in CUDA device code
if [ -d $HOME/src/raja ]
then
  git -C $HOME/src/raja fetch --prune --tags
else
  git clone https://github.com/LLNL/RAJA.git $HOME/src/raja
fi
git -C $HOME/src/raja checkout v2026.07.1
git -C $HOME/src/raja submodule update --init --recursive
cmake -S $HOME/src/raja -B ${build_dir}/raja-pm-gpu-build \
  -DCMAKE_BUILD_TYPE=Release           \
  -DBUILD_SHARED_LIBS=ON               \
  -DENABLE_TESTS=OFF                   \
  -DENABLE_EXAMPLES=OFF                \
  -DENABLE_BENCHMARKS=OFF              \
  -DRAJA_ENABLE_EXERCISES=OFF          \
  -DRAJA_ENABLE_VECTORIZATION=OFF      \
  -DENABLE_CUDA=ON                     \
  -DCMAKE_CUDA_ARCHITECTURES=80        \
  -DENABLE_OPENMP=OFF                  \
  -Dcamp_DIR=${SW_DIR}/camp-2026.07.2  \
  -DCMAKE_INSTALL_PREFIX=${SW_DIR}/raja-2026.07.1
cmake --build ${build_dir}/raja-pm-gpu-build --target install --parallel ${PARALLEL}
rm -rf ${build_dir}/raja-pm-gpu-build

# Umpire (memory pools for Ascent and Devil Ray)
if [ -d $HOME/src/umpire ]
then
  git -C $HOME/src/umpire fetch --prune --tags
else
  git clone https://github.com/LLNL/Umpire.git $HOME/src/umpire
fi
git -C $HOME/src/umpire checkout v2026.07.2
git -C $HOME/src/umpire submodule update --init --recursive
cmake -S $HOME/src/umpire -B ${build_dir}/umpire-pm-gpu-build \
  -DCMAKE_BUILD_TYPE=Release           \
  -DBUILD_SHARED_LIBS=ON               \
  -DENABLE_TESTS=OFF                   \
  -DENABLE_EXAMPLES=OFF                \
  -DENABLE_BENCHMARKS=OFF              \
  -DUMPIRE_ENABLE_TOOLS=OFF            \
  -DENABLE_CUDA=ON                     \
  -DCMAKE_CUDA_ARCHITECTURES=80        \
  -DENABLE_OPENMP=OFF                  \
  -Dcamp_DIR=${SW_DIR}/camp-2026.07.2  \
  -DCMAKE_INSTALL_PREFIX=${SW_DIR}/umpire-2026.07.2
cmake --build ${build_dir}/umpire-pm-gpu-build --target install --parallel ${PARALLEL}
rm -rf ${build_dir}/umpire-pm-gpu-build

# Ascent (with VTK-h, Devil Ray and its APComp compositor)
if [ -d $HOME/src/ascent ]
then
  git -C $HOME/src/ascent fetch --prune --tags
else
  git clone https://github.com/Alpine-DAV/ascent.git $HOME/src/ascent
fi
git -C $HOME/src/ascent checkout 766d8abc58845583f866b0dbeeb7d1f75c2d2dfd  # develop, 2026-11-23
git -C $HOME/src/ascent submodule update --init --recursive
cmake -S $HOME/src/ascent/src -B ${build_dir}/ascent-pm-gpu-build \
  -DCMAKE_BUILD_TYPE=Release           \
  -DBUILD_SHARED_LIBS=ON               \
  -DBLT_CXX_STD=c++20                  \
  -DENABLE_TESTS=OFF                   \
  -DENABLE_EXAMPLES=OFF                \
  -DENABLE_DOCS=OFF                    \
  -DENABLE_FORTRAN=OFF                 \
  -DENABLE_MPI=ON                      \
  -DENABLE_FIND_MPI=OFF                \
  -DENABLE_CUDA=ON                     \
  -DCMAKE_CUDA_ARCHITECTURES=80        \
  -DENABLE_OPENMP=OFF                  \
  -DENABLE_PYTHON=ON                   \
  -DPYTHON_EXECUTABLE=$(which python3) \
  -DPYTHON_MODULE_INSTALL_PREFIX=${python_site_packages} \
  -DENABLE_VTKH=ON                     \
  -DENABLE_APCOMP=ON                   \
  -DENABLE_DRAY=ON                     \
  -DCALIPER_DIR=${SW_DIR}/caliper-2.11.0 \
  -DCONDUIT_DIR=${SW_DIR}/conduit-develop-aeefa9d \
  -DCATALYST_DIR=${SW_DIR}/catalyst-2.1.0/lib/cmake/catalyst-2.1 \
  -DVISKORES_DIR=${SW_DIR}/viskores-main-a42fc8f \
  -DCAMP_DIR=${SW_DIR}/camp-2026.07.2  \
  -DRAJA_DIR=${SW_DIR}/raja-2026.07.1  \
  -DUMPIRE_DIR=${SW_DIR}/umpire-2026.07.2 \
  -DCMAKE_INSTALL_PREFIX=${SW_DIR}/ascent-develop-766d8ab
cmake --build ${build_dir}/ascent-pm-gpu-build --target install --parallel ${PARALLEL}
rm -rf ${build_dir}/ascent-pm-gpu-build


# remove build temporary directory
rm -rf ${build_dir}
