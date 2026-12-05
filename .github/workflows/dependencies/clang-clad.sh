#!/usr/bin/env bash
#
# Copyright 2022-2026 The ImpactX Community
#
# License: BSD-3-Clause-LBNL

set -eu -o pipefail

# clad is a plugin of the compiler: it builds against the development files of
# the same clang that compiles ImpactX
sudo apt-get -qqq update
sudo apt-get install -y \
    build-essential     \
    ca-certificates     \
    ccache              \
    clang-18            \
    cmake               \
    gnupg               \
    libclang-18-dev     \
    libfftw3-dev        \
    libomp-18-dev       \
    llvm-18-dev         \
    ninja-build         \
    pkg-config          \
    python3             \
    python3-pip         \
    wget

python3 -m pip install -U pip
python3 -m pip install -U build packaging setuptools[core] wheel
python3 -m pip install -U cmake
python3 -m pip install -U -r requirements.txt
python3 -m pip install -U -r examples/requirements.txt
python3 -m pip install -U -r tests/python/requirements.txt
