all:
	icpc -std=c++20 main.cpp -o main -Iinclude -qmkl -DUSE_GCC -DUSE_SIMPLE_IMPL_OPT -DUSE_DOUBLE -DUSE_IC_SIN -diag-disable=10441 -g -xHOST -O3 -mtune=native -lopenblas -fsanitize=address
vortex:
	icpc -std=c++20 main.cpp -o main -Iinclude -qmkl -DUSE_GCC -DUSE_BLAS -DUSE_DOUBLE -DUSE_IC_VORTEX -diag-disable=10441 -g -xHOST -O3 -mtune=native -lopenblas
znd:
	icpc -std=c++20 main.cpp -o main -Iinclude -qmkl -DUSE_GCC -DUSE_BLAS -DUSE_DOUBLE -DUSE_IC_ZND -diag-disable=10441 -g -xHOST -O3 -mtune=native -lopenblas
sod:
	icpc -std=c++20 main.cpp -o main -Iinclude -qmkl -DUSE_GCC -DUSE_BLAS -DUSE_DOUBLE -DUSE_IC_SOD -diag-disable=10441 -g -xHOST -O3 -mtune=native -lopenblas
const:
	icpc -std=c++17 main.cpp -o main -Iinclude -qmkl -DUSE_GCC -DUSE_BLAS -DUSE_DOUBLE -DUSE_IC_CONST -diag-disable=10441
tests:
	icpc -std=c++17 test.cpp -o test -Iinclude -qmkl -DUSE_GCC -DUSE_BLAS -DUSE_DOUBLE -DUSE_IC_SIN -diag-disable=10441 -xHOST -O3 -mtune=native -l boost_unit_test_framework
