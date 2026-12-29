all: src/strscan2.so src/agg.so src/pic2.so src/readscan.so
src/strscan2.so: src/strscan.c
	gcc -O3 -march=native -shared -fPIC -o $@ $<
src/agg.so: src/agg.c
	gcc -O3 -march=native -shared -fPIC -o $@ $<
src/pic2.so: src/pic.c
	gcc -O3 -march=native -shared -fPIC -o $@ $< -lm
src/readscan.so: src/readscan.c
	gcc -O3 -march=native -shared -fPIC -o $@ $<
test: all
	python3 tests/test_counts.py
# programs of the later analyses; the scripts look for hairpin as fhb/ir.so and for arrays as hb/arr.so in the work folder
others: src/hpscreen.so src/clinscan.so src/readscan15.so src/hairpin.so src/arrays.so src/empty_site.so
src/%.so: src/%.c
	gcc -O3 -march=native -shared -fPIC -o $@ $< -lm
