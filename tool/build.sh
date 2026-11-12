#!/bin/bash
set -e
cd "$(dirname "$0")"
mkdir -p bin
g++ -O3 -march=x86-64-v2 -std=c++17 -pthread -o bin/dbgasm src/asm.cpp
