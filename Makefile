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

# Directory Layout
INC_DIR = inc
SRC_DIR = src
BLD_DIR = bld
OBJ_DIR = $(BLD_DIR)/obj
LIB_DIR = $(BLD_DIR)/lib
TEST_BIN_DIR = $(BLD_DIR)/tests

# Base CFLAGS
CFLAGS = -std=c11 -Wall -Wextra -pedantic -Wshadow -Wconversion -Wunreachable-code -I$(INC_DIR) -I$(BLD_DIR) -DQC2_COMPILER_NAME=\"$(CC)\"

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
QC2_CONFIG_H = $(BLD_DIR)/qc2_config.h
QC2_OBJS = $(OBJ_DIR)/qc2_core.o $(OBJ_DIR)/qc2_gates.o $(OBJ_DIR)/qc2_opencl.o
QC2_PIC_OBJS = $(OBJ_DIR)/qc2_core.pic.o $(OBJ_DIR)/qc2_gates.pic.o $(OBJ_DIR)/qc2_opencl.pic.o

# Linking & Install Variables
QC2_VERSION = 2.1.0
QC2_SOVERSION = 2
LIB_NAME = qc2
LIB_STATIC = $(LIB_DIR)/lib$(LIB_NAME).a
LIB_SHARED = $(LIB_DIR)/lib$(LIB_NAME).so
LIB_SHARED_SONAME = $(LIB_DIR)/lib$(LIB_NAME).so.$(QC2_SOVERSION)
LIB_SHARED_FULL = $(LIB_DIR)/lib$(LIB_NAME).so.$(QC2_VERSION)
LIB_PC = $(BLD_DIR)/$(LIB_NAME).pc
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
	@$(MKDIR) $(LIB_DIR)
	$(CC) -shared -Wl,-soname,$(notdir $(LIB_SHARED_SONAME)) $(filter -flto -fsanitize=%,$(CFLAGS)) $^ -o $@ $(LDFLAGS)

$(LIB_SHARED_SONAME): $(LIB_SHARED_FULL)
	ln -sf $(notdir $(LIB_SHARED_FULL)) $@

$(LIB_SHARED): $(LIB_SHARED_SONAME)
	ln -sf $(notdir $(LIB_SHARED_SONAME)) $@

$(OBJ_DIR)/%.pic.o: $(SRC_DIR)/%.c $(INC_DIR)/qc2.h $(INC_DIR)/qc2_internal.h $(QC2_CONFIG_H)
	@$(MKDIR) $(OBJ_DIR)
	$(CC) $(CFLAGS) -fPIC -c $< -o $@

$(LIB_PC): qc2.pc.in qc2_config_force
	@$(MKDIR) $(BLD_DIR)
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
	install -m 644 $(INC_DIR)/qc2.h $(QC2_CONFIG_H) "$(DESTDIR)$(INCLUDEDIR)/"
	install -m 644 $(LIB_STATIC) "$(DESTDIR)$(LIBDIR)/"
ifneq ($(OS),Windows_NT)
	install -m 755 $(LIB_SHARED_FULL) "$(DESTDIR)$(LIBDIR)/"
	ln -sf $(notdir $(LIB_SHARED_FULL)) "$(DESTDIR)$(LIBDIR)/$(notdir $(LIB_SHARED_SONAME))"
	ln -sf $(notdir $(LIB_SHARED_SONAME)) "$(DESTDIR)$(LIBDIR)/$(notdir $(LIB_SHARED))"
endif
	install -m 644 $(LIB_PC) "$(DESTDIR)$(PKGCONFIGDIR)/"

uninstall:
	$(RM) "$(DESTDIR)$(INCLUDEDIR)/qc2.h" "$(DESTDIR)$(INCLUDEDIR)/qc2_config.h"
	$(RM) "$(DESTDIR)$(LIBDIR)/$(notdir $(LIB_STATIC))"
	$(RM) "$(DESTDIR)$(LIBDIR)/$(notdir $(LIB_SHARED))" "$(DESTDIR)$(LIBDIR)/$(notdir $(LIB_SHARED_SONAME))" "$(DESTDIR)$(LIBDIR)/$(notdir $(LIB_SHARED_FULL))"
	$(RM) "$(DESTDIR)$(PKGCONFIGDIR)/$(notdir $(LIB_PC))"

# Generated ABI configuration header (updated only when build config changes)
qc2_config_force:

$(QC2_CONFIG_H): qc2_config_force
	@$(MKDIR) $(BLD_DIR)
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
		'#endif /* QC2_CONFIG_H */' > $(QC2_CONFIG_H).tmp
	@if [ ! -f $(QC2_CONFIG_H) ] || ! cmp -s $(QC2_CONFIG_H).tmp $(QC2_CONFIG_H); then \
		mv $(QC2_CONFIG_H).tmp $(QC2_CONFIG_H); \
	else \
		$(RM) $(QC2_CONFIG_H).tmp; \
	fi

# Static Library
$(LIB_STATIC): $(QC2_OBJS)
	@$(MKDIR) $(LIB_DIR)
	$(AR) rcs $@ $^

# Build individual modules
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/qc2.h $(INC_DIR)/qc2_internal.h $(QC2_CONFIG_H)
	@$(MKDIR) $(OBJ_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Output test executable to $(TEST_BIN_DIR)/
# Link against static library
$(TEST_BIN_DIR)/test_suite: tests/test_suite.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/test_suite.c $(LIB_STATIC) -o $@ $(LDFLAGS)

$(TEST_BIN_DIR)/bell_state: tests/bell_state.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/bell_state.c $(LIB_STATIC) -o $@ $(LDFLAGS)

$(TEST_BIN_DIR)/benchmark: tests/benchmark.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/benchmark.c $(LIB_STATIC) -o $@ $(LDFLAGS)

$(TEST_BIN_DIR)/ghz_state: tests/ghz_state.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/ghz_state.c $(LIB_STATIC) -o $@ $(LDFLAGS)

$(TEST_BIN_DIR)/bv_algorithm: tests/bv_algorithm.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/bv_algorithm.c $(LIB_STATIC) -o $@ $(LDFLAGS)

$(TEST_BIN_DIR)/dj_algorithm: tests/dj_algorithm.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/dj_algorithm.c $(LIB_STATIC) -o $@ $(LDFLAGS)

$(TEST_BIN_DIR)/qft_test: tests/qft_test.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/qft_test.c $(LIB_STATIC) -o $@ $(LDFLAGS)

$(TEST_BIN_DIR)/grover_search: tests/grover_search.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/grover_search.c $(LIB_STATIC) -o $@ $(LDFLAGS)

$(TEST_BIN_DIR)/qpe_test: tests/qpe_test.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/qpe_test.c $(LIB_STATIC) -o $@ $(LDFLAGS)

$(TEST_BIN_DIR)/teleportation: tests/teleportation.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/teleportation.c $(LIB_STATIC) -o $@ $(LDFLAGS)

ifeq ($(OS),Windows_NT)
    THREAD_FLAGS =
else
    THREAD_FLAGS = -pthread
endif

$(TEST_BIN_DIR)/thread_safety: tests/thread_safety.c $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) $(THREAD_FLAGS) tests/thread_safety.c $(LIB_STATIC) -o $@ $(LDFLAGS) $(THREAD_FLAGS)

test: $(TEST_BIN_DIR)/test_suite $(TEST_BIN_DIR)/bell_state $(TEST_BIN_DIR)/ghz_state $(TEST_BIN_DIR)/bv_algorithm $(TEST_BIN_DIR)/dj_algorithm $(TEST_BIN_DIR)/qft_test $(TEST_BIN_DIR)/grover_search $(TEST_BIN_DIR)/qpe_test $(TEST_BIN_DIR)/teleportation $(TEST_BIN_DIR)/thread_safety $(TEST_BIN_DIR)/qml_real
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/test_suite *****************"
	./$(TEST_BIN_DIR)/test_suite
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/bell_state *****************"
	./$(TEST_BIN_DIR)/bell_state
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/ghz_state (4 Qubits) *******"
	./$(TEST_BIN_DIR)/ghz_state 4
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/bv_algorithm (5 Qubits) ****"
	./$(TEST_BIN_DIR)/bv_algorithm 5
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/dj_algorithm (8 Qubits) ****"
	./$(TEST_BIN_DIR)/dj_algorithm 8
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/qft_test (6 Qubits) ********"
	./$(TEST_BIN_DIR)/qft_test 6
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/grover_search *************"
	./$(TEST_BIN_DIR)/grover_search
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/qpe_test ******************"
	./$(TEST_BIN_DIR)/qpe_test
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/teleportation *************"
	./$(TEST_BIN_DIR)/teleportation
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/thread_safety **************"
	./$(TEST_BIN_DIR)/thread_safety
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/qml_real ***********************"
	./$(TEST_BIN_DIR)/qml_real

$(TEST_BIN_DIR)/qml_real: tests/qml_real.c $(LIB_STATIC) | tests/data/train_samples.bin tests/data/test_samples.bin
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CC) $(CFLAGS) tests/qml_real.c $(LIB_STATIC) -o $@ $(LDFLAGS)

tests/data/train_samples.bin tests/data/test_samples.bin:
	@$(ECHO) "Downloading/Generating QML Datasets..."
	$(PYTHON) scripts/preprocess_qml.py

$(TEST_BIN_DIR)/cpp_compat: tests/cpp_compat.cpp $(LIB_STATIC)
	@$(MKDIR) $(TEST_BIN_DIR)
	$(CXX) -std=c++17 -Wall -Wextra -Wpedantic $(filter -O% -g -flto -fsanitize=% -DCL_TARGET_OPENCL_VERSION=%,$(CFLAGS)) -I$(INC_DIR) -I$(BLD_DIR) tests/cpp_compat.cpp $(LIB_STATIC) -o $@ $(LDFLAGS)

test-cpp: $(TEST_BIN_DIR)/cpp_compat
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/cpp_compat *****************"
	./$(TEST_BIN_DIR)/cpp_compat

benchmark: $(TEST_BIN_DIR)/benchmark
	@$(ECHO) "***************** ./$(TEST_BIN_DIR)/benchmark *****************"
	./$(TEST_BIN_DIR)/benchmark 30

doc:
	@$(MKDIR) $(BLD_DIR)/doc
	$(DOXYGEN) Doxyfile

serve: doc
	@$(ECHO) "Serving documentation at http://localhost:8000"
	$(PYTHON) -m http.server -d $(BLD_DIR)/doc/html 8000

# Cleanup build, doc, coverage, and OpenCL cache artifacts (preserves QML datasets)
clean:
	$(RMR) $(BLD_DIR)
	$(RM) qc2_kernel_cache*.bin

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
cppcheck: $(QC2_CONFIG_H)
	$(CPPCHECK) --force --enable=all --inconclusive --std=c11 --suppress=missingIncludeSystem $(filter -D% -I%,$(CFLAGS)) $(SRC_DIR) tests

coverage: CFLAGS += -fprofile-arcs -ftest-coverage
coverage: LDFLAGS += --coverage
coverage: clean test
	$(LCOV) --capture --directory $(BLD_DIR) --output-file $(BLD_DIR)/coverage.info
	$(LCOV) --remove $(BLD_DIR)/coverage.info '/usr/*' --output-file $(BLD_DIR)/coverage.info
	$(GENHTML) $(BLD_DIR)/coverage.info --output-directory $(BLD_DIR)/coverage_report
	@$(ECHO) "Coverage report generated in $(BLD_DIR)/coverage_report/index.html"
