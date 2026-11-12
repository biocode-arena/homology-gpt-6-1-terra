#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
g++ -O3 -DNDEBUG -Wno-ignored-attributes -std=c++17 -pthread -static-libstdc++ -static-libgcc -march=native "$here/search.cpp" -o "$here/search_bin"
