#!/usr/bin/env bash
set -euo pipefail
p=$(cd "$(dirname "$0")" && pwd)
arch="${CUDA_ARCH:-sm_120}"
nvcc -O3 -arch="$arch" -std=c++17 -c "$p/${1:-layers}.cu" -o "${1:-layers}.o"
rustc --edition 2024 -O "$p/gpu.rs" -C link-arg="${1:-layers}.o" -L /usr/local/cuda/lib64 -C link-arg=-lcudart -C link-arg=-lstdc++ -C link-arg=-Wl,-rpath,/usr/local/cuda/lib64 -o "${1:-layers}-gpu"
