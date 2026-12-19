set -eu
g++ -std=c++17 -I/usr/include/eigen3 -O3 -march=native -fopenmp -fPIC -shared "$(dirname "$0")/shape.cpp" -o shape.so
