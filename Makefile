# Compiler Selection gcc/clang (default: gcc)
COMPILER ?= gcc
CC = $(COMPILER)
ifeq ($(origin CXX), default)
    ifeq ($(COMPILER),clang)
        CXX = clang++
    else
        CXX = g++
    endif
endif

# Command Definitions
PYTHON ?= python3
ifeq ($(origin AR), default)
    ifeq ($(COMPILER),clang)
        ifneq ($(shell command -v llvm-ar 2>/dev/null),)
            AR = llvm-ar
        else
            AR = ar
        endif
    else ifneq ($(findstring gcc,$(COMPILER)),)
        ifneq ($(shell command -v gcc-ar 2>/dev/null),)
            AR = gcc-ar
        else
            AR = ar
        endif
    else
        AR = ar
    endif
endif
RM ?= rm -f
RMR ?= rm -rf
MKDIR ?= mkdir -p
ECHO ?= echo
LCOV ?= lcov
GENHTML ?= genhtml
DOXYGEN ?= doxygen
CPPCHECK ?= cppcheck

# Base CFLAGS
CFLAGS = -std=c11 -Wall -Wextra -pedantic -Wshadow -Wconversion -Wunreachable-code -I. -DQC2_COMPILER_NAME=\"$(CC)\"

# Base LDFLAGS
LDFLAGS = -lm

# Configuration Defaults
PRECISION ?= DOUBLE
OPENMP ?= 1
OPENCL ?= 0
OPENCL_VERSION ?= 200
ALIGNED_MEMORY ?= 1
USE_TRIG_TABLES ?= 0
U3_TEST_STEP_DEG ?= 10
DEBUG ?= 0
PORTABLE ?= 0
LTO ?= 1
SANITIZE ?= 0
TSAN ?= 0

# Precision flags
ifeq ($(PRECISION),FLOAT)
    CFLAGS += -DQC2_USE_FLOAT
    QC2_CFG_FLOAT = 1
    QC2_CFG_DOUBLE = 0
    QC2_CFG_LDOUBLE = 0
else ifeq ($(PRECISION),DOUBLE)
    CFLAGS += -DQC2_USE_DOUBLE
    QC2_CFG_FLOAT = 0
    QC2_CFG_DOUBLE = 1
    QC2_CFG_LDOUBLE = 0
else ifeq ($(PRECISION),LONG_DOUBLE)
    CFLAGS += -DQC2_USE_LONG_DOUBLE
    QC2_CFG_FLOAT = 0
    QC2_CFG_DOUBLE = 0
    QC2_CFG_LDOUBLE = 1
else
    $(error Invalid PRECISION. Use FLOAT, DOUBLE, or LONG_DOUBLE)
endif

# OpenMP flags
ifeq ($(OPENMP),1)
    CFLAGS += -fopenmp -DQC2_USE_OPENMP
    LDFLAGS += -fopenmp
endif

# OpenCL flags
ifeq ($(OPENCL), 1)
	CFLAGS += -DQC2_USE_OPENCL -DCL_TARGET_OPENCL_VERSION=$(OPENCL_VERSION)
	LDFLAGS += -lOpenCL
endif

# Aligned Memory
ifeq ($(ALIGNED_MEMORY), 0)
	CFLAGS += -DQC2_NO_ALIGNED_MEMORY
endif

# Trig Tables
ifeq ($(USE_TRIG_TABLES), 1)
	CFLAGS += -DQC2_USE_TRIG_TABLES
endif

# U3 Test Step
CFLAGS += -DQC2_U3_TEST_STEP_DEG=$(U3_TEST_STEP_DEG)

# Debug / Optimization Logic
ifeq ($(DEBUG),1)
    # Debug Mode: No optimizations, debug symbols
    CFLAGS += -O0 -g -DQC2_DEBUG
else
    # Release Mode: Max optimizations
    CFLAGS += -O3
    ifeq ($(LTO),1)
        CFLAGS += -flto
    endif
    ifneq ($(PORTABLE),1)
        CFLAGS += -march=native
    endif
endif

# Sanitizers (ASan + UBSan)
ifeq ($(SANITIZE),1)
    CFLAGS += -fsanitize=address,undefined -fno-omit-frame-pointer
    LDFLAGS += -fsanitize=address,undefined
endif

# ThreadSanitizer (TSan - mutually exclusive with ASan)
ifeq ($(TSAN),1)
    ifeq ($(SANITIZE),1)
        $(error Cannot enable both SANITIZE=1 (ASan/UBSan) and TSAN=1 simultaneously)
    endif
    CFLAGS += -fsanitize=thread -fno-omit-frame-pointer
    LDFLAGS += -fsanitize=thread
endif

# Object Files
QC2_OBJS = qc2_core.o qc2_gates.o qc2_opencl.o
QC2_PIC_OBJS = qc2_core.pic.o qc2_gates.pic.o qc2_opencl.pic.o

# Linking & Install Variables
QC2_VERSION = 2.0.0
QC2_SOVERSION = 2
LIB_NAME = qc2
LIB_STATIC = lib$(LIB_NAME).a
LIB_SHARED = lib$(LIB_NAME).so
LIB_SHARED_SONAME = lib$(LIB_NAME).so.$(QC2_SOVERSION)
LIB_SHARED_FULL = lib$(LIB_NAME).so.$(QC2_VERSION)
LIB_PC = $(LIB_NAME).pc
PREFIX ?= /usr/local
INCLUDEDIR ?= $(PREFIX)/include
LIBDIR ?= $(PREFIX)/lib
PKGCONFIGDIR ?= $(LIBDIR)/pkgconfig

# Targets
.PHONY: all shared install uninstall clean distclean test test-cpp benchmark doc serve cppcheck coverage sanitize sanitize-asan sanitize-tsan qc2_config_force

all: $(LIB_STATIC)

ifeq ($(OS),Windows_NT)
shared:
	@$(ECHO) "Shared library build via Makefile is only configured for Unix; use CMake on Windows."
else
shared: $(LIB_SHARED)
endif

$(LIB_SHARED_FULL): $(QC2_PIC_OBJS)
	$(CC) -shared -Wl,-soname,$(LIB_SHARED_SONAME) $(filter -flto -fsanitize=%,$(CFLAGS)) $^ -o $@ $(LDFLAGS)

$(LIB_SHARED_SONAME): $(LIB_SHARED_FULL)
	ln -sf $(LIB_SHARED_FULL) $@

$(LIB_SHARED): $(LIB_SHARED_SONAME)
	ln -sf $(LIB_SHARED_SONAME) $@

qc2_core.pic.o: qc2_core.c qc2.h qc2_internal.h qc2_config.h
	$(CC) $(CFLAGS) -fPIC -c qc2_core.c -o $@

qc2_gates.pic.o: qc2_gates.c qc2.h qc2_internal.h qc2_config.h
	$(CC) $(CFLAGS) -fPIC -c qc2_gates.c -o $@

qc2_opencl.pic.o: qc2_opencl.c qc2.h qc2_internal.h qc2_config.h
	$(CC) $(CFLAGS) -fPIC -c qc2_opencl.c -o $@

$(LIB_PC): qc2.pc.in qc2_config_force
	@sed -e 's|@QC2_PC_PREFIX@|$(PREFIX)|g' \
	     -e 's|@QC2_PC_LIBDIR@|$${exec_prefix}/lib|g' \
	     -e 's|@QC2_PC_INCLUDEDIR@|$${prefix}/include|g' \
	     -e 's|@QC2_PC_VERSION@|$(QC2_VERSION)|g' \
	     -e 's|@QC2_PC_LIBS_PRIVATE@|$(LDFLAGS)|g' \
	     qc2.pc.in > $@.tmp
	@mv $@.tmp $@

ifeq ($(OS),Windows_NT)
install: $(LIB_STATIC) $(LIB_PC)
else
install: $(LIB_STATIC) $(LIB_SHARED) $(LIB_PC)
endif
	install -d "$(DESTDIR)$(INCLUDEDIR)" "$(DESTDIR)$(LIBDIR)" "$(DESTDIR)$(PKGCONFIGDIR)"
	install -m 644 qc2.h qc2_config.h "$(DESTDIR)$(INCLUDEDIR)/"
	install -m 644 $(LIB_STATIC) "$(DESTDIR)$(LIBDIR)/"
ifneq ($(OS),Windows_NT)
	install -m 755 $(LIB_SHARED_FULL) "$(DESTDIR)$(LIBDIR)/"
	ln -sf $(LIB_SHARED_FULL) "$(DESTDIR)$(LIBDIR)/$(LIB_SHARED_SONAME)"
	ln -sf $(LIB_SHARED_SONAME) "$(DESTDIR)$(LIBDIR)/$(LIB_SHARED)"
endif
	install -m 644 $(LIB_PC) "$(DESTDIR)$(PKGCONFIGDIR)/"

uninstall:
	$(RM) "$(DESTDIR)$(INCLUDEDIR)/qc2.h" "$(DESTDIR)$(INCLUDEDIR)/qc2_config.h"
	$(RM) "$(DESTDIR)$(LIBDIR)/$(LIB_STATIC)"
	$(RM) "$(DESTDIR)$(LIBDIR)/$(LIB_SHARED)" "$(DESTDIR)$(LIBDIR)/$(LIB_SHARED_SONAME)" "$(DESTDIR)$(LIBDIR)/$(LIB_SHARED_FULL)"
	$(RM) "$(DESTDIR)$(PKGCONFIGDIR)/$(LIB_PC)"

# Generated ABI configuration header (updated only when build config changes)
qc2_config_force:

qc2_config.h: qc2_config_force
	@printf '%s\n' \
		'/* Auto-generated by Makefile — do not edit manually. */' \
		'#ifndef QC2_CONFIG_H' \
		'#define QC2_CONFIG_H' \
		'#define QC2_CONFIG_PRECISION_FLOAT $(QC2_CFG_FLOAT)' \
		'#define QC2_CONFIG_PRECISION_DOUBLE $(QC2_CFG_DOUBLE)' \
		'#define QC2_CONFIG_PRECISION_LONG_DOUBLE $(QC2_CFG_LDOUBLE)' \
		'#define QC2_CONFIG_OPENCL $(OPENCL)' \
		'#define QC2_CONFIG_OPENMP $(OPENMP)' \
		'#define QC2_CONFIG_ALIGNED_MEMORY $(ALIGNED_MEMORY)' \
		'#define QC2_CONFIG_TRIG_TABLES $(USE_TRIG_TABLES)' \
		'#endif /* QC2_CONFIG_H */' > qc2_config.h.tmp
	@if [ ! -f qc2_config.h ] || ! cmp -s qc2_config.h.tmp qc2_config.h; then \
		mv qc2_config.h.tmp qc2_config.h; \
	else \
		$(RM) qc2_config.h.tmp; \
	fi

# Static Library
$(LIB_STATIC): $(QC2_OBJS)
	$(AR) rcs $@ $^

# Build individual modules
qc2_core.o: qc2_core.c qc2.h qc2_internal.h qc2_config.h
	$(CC) $(CFLAGS) -c qc2_core.c -o qc2_core.o

qc2_gates.o: qc2_gates.c qc2.h qc2_internal.h qc2_config.h
	$(CC) $(CFLAGS) -c qc2_gates.c -o qc2_gates.o

qc2_opencl.o: qc2_opencl.c qc2.h qc2_internal.h qc2_config.h
	$(CC) $(CFLAGS) -c qc2_opencl.c -o qc2_opencl.o

# Output test executable to tests/bin/
# Link against static library
tests/bin/test_suite: tests/test_suite.c $(LIB_STATIC)
	@$(MKDIR) tests/bin
	$(CC) $(CFLAGS) tests/test_suite.c -L. -l$(LIB_NAME) -o tests/bin/test_suite $(LDFLAGS)

tests/bin/bell_state: tests/bell_state.c $(LIB_STATIC)
	@$(MKDIR) tests/bin
	$(CC) $(CFLAGS) tests/bell_state.c -L. -l$(LIB_NAME) -o tests/bin/bell_state $(LDFLAGS)

tests/bin/benchmark: tests/benchmark.c $(LIB_STATIC)
	@$(MKDIR) tests/bin
	$(CC) $(CFLAGS) tests/benchmark.c -L. -l$(LIB_NAME) -o tests/bin/benchmark $(LDFLAGS)

tests/bin/ghz_state: tests/ghz_state.c $(LIB_STATIC)
	@$(MKDIR) tests/bin
	$(CC) $(CFLAGS) tests/ghz_state.c -L. -l$(LIB_NAME) -o tests/bin/ghz_state $(LDFLAGS)

tests/bin/bv_algorithm: tests/bv_algorithm.c $(LIB_STATIC)
	@$(MKDIR) tests/bin
	$(CC) $(CFLAGS) tests/bv_algorithm.c -L. -l$(LIB_NAME) -o tests/bin/bv_algorithm $(LDFLAGS)

tests/bin/dj_algorithm: tests/dj_algorithm.c $(LIB_STATIC)
	@$(MKDIR) tests/bin
	$(CC) $(CFLAGS) tests/dj_algorithm.c -L. -l$(LIB_NAME) -o tests/bin/dj_algorithm $(LDFLAGS)

tests/bin/qft_test: tests/qft_test.c $(LIB_STATIC)
	@$(MKDIR) tests/bin
	$(CC) $(CFLAGS) tests/qft_test.c -L. -l$(LIB_NAME) -o tests/bin/qft_test $(LDFLAGS)

ifeq ($(OS),Windows_NT)
    THREAD_FLAGS =
else
    THREAD_FLAGS = -pthread
endif

tests/bin/thread_safety: tests/thread_safety.c $(LIB_STATIC)
	@$(MKDIR) tests/bin
	$(CC) $(CFLAGS) $(THREAD_FLAGS) tests/thread_safety.c -L. -l$(LIB_NAME) -o tests/bin/thread_safety $(LDFLAGS) $(THREAD_FLAGS)

test: tests/bin/test_suite tests/bin/bell_state tests/bin/ghz_state tests/bin/bv_algorithm tests/bin/dj_algorithm tests/bin/qft_test tests/bin/thread_safety tests/bin/qml_real
	@$(ECHO) "***************** ./tests/bin/test_suite *****************"
	./tests/bin/test_suite
	@$(ECHO) "***************** ./tests/bin/bell_state *****************"
	./tests/bin/bell_state
	@$(ECHO) "***************** ./tests/bin/ghz_state (4 Qubits) *******"
	./tests/bin/ghz_state 4
	@$(ECHO) "***************** ./tests/bin/bv_algorithm (5 Qubits) ****"
	./tests/bin/bv_algorithm 5
	@$(ECHO) "***************** ./tests/bin/dj_algorithm (8 Qubits) ****"
	./tests/bin/dj_algorithm 8
	@$(ECHO) "***************** ./tests/bin/qft_test (6 Qubits) ********"
	./tests/bin/qft_test 6
	@$(ECHO) "***************** ./tests/bin/thread_safety **************"
	./tests/bin/thread_safety
	@$(ECHO) "***************** ./tests/bin/qml_real ***********************"
	./tests/bin/qml_real

tests/bin/qml_real: tests/qml_real.c $(LIB_STATIC) | tests/data/train_samples.bin tests/data/test_samples.bin
	@$(MKDIR) tests/bin
	$(CC) $(CFLAGS) tests/qml_real.c -L. -l$(LIB_NAME) -o tests/bin/qml_real $(LDFLAGS)

tests/data/train_samples.bin tests/data/test_samples.bin:
	@$(ECHO) "Downloading/Generating QML Datasets..."
	$(PYTHON) scripts/preprocess_qml.py

tests/bin/cpp_compat: tests/cpp_compat.cpp $(LIB_STATIC)
	@$(MKDIR) tests/bin
	$(CXX) -std=c++17 -Wall -Wextra -Wpedantic $(filter -O% -g -flto -fsanitize=%,$(CFLAGS)) -I. tests/cpp_compat.cpp -L. -l$(LIB_NAME) -o tests/bin/cpp_compat $(LDFLAGS)

test-cpp: tests/bin/cpp_compat
	@$(ECHO) "***************** ./tests/bin/cpp_compat *****************"
	./tests/bin/cpp_compat

benchmark: tests/bin/benchmark
	@$(ECHO) "***************** ./tests/bin/benchmark *****************"
	./tests/bin/benchmark 30

doc:
	$(DOXYGEN) Doxyfile

serve: doc
	@$(ECHO) "Serving documentation at http://localhost:8000"
	$(PYTHON) -m http.server -d doc/html 8000

# Cleanup build, doc, coverage, and OpenCL cache artifacts (preserves QML datasets)
clean:
	$(RM) *.o *.a *.so *.so.* qc2.pc qc2.pc.tmp tests/bin/* qc2_config.h qc2_config.h.tmp
	$(RMR) doc html
	$(RM) *.gcno *.gcda *.gcov coverage.info
	$(RMR) coverage_report qc2_kernel_cache*.bin

# Full cleanup including downloaded/generated QML datasets
distclean: clean
	$(RM) tests/data/centroids.bin tests/data/train_samples.bin tests/data/test_samples.bin curated.tar.gz*
	$(RMR) temp_dataset

# AddressSanitizer + UndefinedBehaviorSanitizer
sanitize-asan:
	$(MAKE) clean test DEBUG=1 SANITIZE=1

# ThreadSanitizer (OPENMP=0 avoids false positives from uninstrumented system libgomp/libomp)
sanitize-tsan:
	$(MAKE) clean test DEBUG=1 TSAN=1 OPENMP=0

# Run all sanitizers (ASan+UBSan, then TSan)
sanitize: sanitize-asan sanitize-tsan

# Code Quality
cppcheck:
	$(CPPCHECK) --force --enable=all --inconclusive --std=c11 --suppress=missingIncludeSystem $(filter -D% -I%,$(CFLAGS)) .

coverage: CFLAGS += -fprofile-arcs -ftest-coverage
coverage: LDFLAGS += --coverage
coverage: clean test
	$(LCOV) --capture --directory . --output-file coverage.info
	$(LCOV) --remove coverage.info '/usr/*' --output-file coverage.info
	$(GENHTML) coverage.info --output-directory coverage_report
	@$(ECHO) "Coverage report generated in coverage_report/index.html"
