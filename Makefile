# SAMBA: build and checks. `make test` runs everything this machine can run.
PYTHON ?= .venv/bin/python
GLOTTOGENERA ?= ../glottogenera
GLOTTOGENERA_PYTHON ?= $(GLOTTOGENERA)/.venv/bin/python
BUILD ?= build

.PHONY: all c test test-c test-python sanitize bundle golden wasm site preview r-sync lint clean

all: test

$(BUILD)/CMakeCache.txt:
	cmake -S . -B $(BUILD) -DSAMBA_WERROR=ON

c: $(BUILD)/CMakeCache.txt
	cmake --build $(BUILD) -j4

test-c: c
	cd $(BUILD) && ctest --output-on-failure

test-python:
	uv pip install -q -p $(PYTHON) -e ".[test]" --reinstall-package samba_sampler
	$(PYTHON) -m pytest -q

test: test-c test-python

# AddressSanitizer and UndefinedBehaviorSanitizer on the C tests
sanitize:
	cmake -S . -B $(BUILD)-asan -DSAMBA_WERROR=ON -DSAMBA_ENABLE_SANITIZER=address && cmake --build $(BUILD)-asan -j4
	cd $(BUILD)-asan && ctest --output-on-failure
	cmake -S . -B $(BUILD)-ubsan -DSAMBA_WERROR=ON -DSAMBA_ENABLE_SANITIZER=undefined && cmake --build $(BUILD)-ubsan -j4
	cd $(BUILD)-ubsan && UBSAN_OPTIONS=halt_on_error=1 ctest --output-on-failure

# data/bundle/ from glottogenera (its repository and environment)
bundle:
	$(GLOTTOGENERA_PYTHON) tools/build_bundle.py --glottogenera $(GLOTTOGENERA)

# web/samba.js and web/samba.wasm (Emscripten: source ~/emsdk/emsdk_env.sh)
wasm:
	./web/build-wasm.sh

# the web tool as one static directory, build/site/
site:
	python3 tools/build_site.py --out $(BUILD)/site

# a private preview on devbox
PREVIEW ?= $(HOME)/public/samba
preview:
	python3 tools/build_site.py --out $(PREVIEW)

# the copies of the C core, the bundle and the golden samples in r/
r-sync:
	python3 tools/sync_r_sources.py

golden:
	$(PYTHON) tools/regenerate_golden.py

lint:
	uvx ruff check python tools

clean:
	rm -rf $(BUILD) $(BUILD)-asan $(BUILD)-ubsan
