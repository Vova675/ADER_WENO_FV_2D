#!/bin/bash
for test in "-DUSE_IC_SIN" "-DUSE_IC_SOD"; do
	for type in "-DUSE_SIMPLE_IMPL_OPT" "-DUSE_MKL" "-DUSE_BLAS"; do
		#icpx -std=c++20 main.cpp -o main -Iinclude -qmkl -DUSE_GCC "$type" -DUSE_DOUBLE "$test" -diag-disable=10441 -g -xHOST -O3 -mtune=native
		echo "=== Сборка: test=$test type=$type ==="

		rm -f ./main

        	if ! icpx -xHOST -std=c++20 main.cpp -o main \
            		-Iinclude -qmkl -DUSE_GCC "$type" -DUSE_DOUBLE "$test" \
            		-diag-disable=10441 -g -O3 -mtune=native
        	then
            		echo "!!! Ошибка сборки, пропускаем эту конфигурацию"
           		echo
            		continue
        	fi
			for degree in 1 2; do
				for grid in 20; do
					echo "test=$test; type=$type; degree=$degree; grid=$grid; time=$(./main "$degree" "$grid")"
				done
			done
	done
done
