.PHONY: all test example figures others
all: src/strscan2.so src/agg.so src/pic2.so src/readscan.so src/randomsets.so
src/strscan2.so: src/strscan.c
	gcc -O3 -march=native -shared -fPIC -o $@ $<
src/agg.so: src/agg.c
	gcc -O3 -march=native -shared -fPIC -o $@ $<
src/pic2.so: src/pic.c
	gcc -O3 -march=native -shared -fPIC -o $@ $< -lm
src/readscan.so: src/readscan.c
	gcc -O3 -march=native -shared -fPIC -o $@ $<
src/randomsets.so: src/randomsets.c
	gcc -O3 -march=native -ffast-math -fopenmp-simd -shared -fPIC -o $@ $< -lm
test: all
	python3 tests/test_counts.py
	python3 tests/test_genescreen.py
	python3 tests/test_repository.py
	python3 data/check_manifest.py
example: all
	python3 example/run_example.py
figures:
	python3 figures/make_figures.py
# programs of the later analyses; the scripts look for hairpin as fhb/ir.so and for arrays as hb/arr.so in the work folder
others: src/hpscreen.so src/clinscan.so src/readscan15.so src/hairpin.so src/arrays.so src/empty_site.so src/readloci
src/readloci: src/readloci.c
	gcc -O3 -march=native -o $@ $< -lm
src/%.so: src/%.c
	gcc -O3 -march=native -shared -fPIC -o $@ $< -lm
