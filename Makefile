CC ?= cc
CXX ?= c++
CXXFLAGS ?= -O3
PREFIX ?= /usr/local
CPPFLAGS ?=
PROJECT_CPPFLAGS = -D_GNU_SOURCE -D_POSIX_C_SOURCE=200809L -Iinclude
CFLAGS ?= -O2 -g
WARNFLAGS = -std=c11 -Wall -Wextra -Wpedantic -Wconversion -Wshadow
LDFLAGS ?=
LDLIBS ?= -lm
TARGET ?= tevox
OBJDIR ?= build
PYTHON ?= python3
BINDIR ?= $(PREFIX)/bin
MACOS_PREFIX ?= $(HOME)/.local
SOURCES = $(sort $(wildcard src/*.c))
OBJECTS = $(SOURCES:src/%.c=$(OBJDIR)/%.o)
.PHONY: all continuity-scan install-continuity host-scan install-host period-scan install-period discover-scan install-discover ultrashort-scan install-ultrashort ancestor-scan install-ancestor ancient-scan install-ancient clean check test asan install uninstall check-python macos macos-universal macos-package macos-install macos-uninstall
.DELETE_ON_ERROR:
all: $(TARGET)
$(TARGET): $(OBJECTS)
	mkdir -p "$(dir $@)"
	$(CC) $(CFLAGS) $(LDFLAGS) $(OBJECTS) $(LDLIBS) -o "$@"
$(OBJDIR)/%.o: src/%.c include/tevox.h
	mkdir -p "$(dir $@)"
	$(CC) $(PROJECT_CPPFLAGS) $(CPPFLAGS) $(CFLAGS) $(WARNFLAGS) -MMD -MP -c "$<" -o "$@"
-include $(OBJECTS:.o=.d)
$(OBJDIR)/index_test: tests/index_test.c src/index.c include/tevox.h
	mkdir -p "$(dir $@)"
	$(CC) $(PROJECT_CPPFLAGS) $(CPPFLAGS) $(CFLAGS) $(WARNFLAGS) $(LDFLAGS) tests/index_test.c src/index.c -o "$@"
$(OBJDIR)/delta_test: tests/delta_test.c src/aln_mummer_delta.c src/io.c src/sha256.c src/util.c src/dna.c src/index.c include/tevox.h include/sha256.h
	mkdir -p "$(dir $@)"
	$(CC) $(PROJECT_CPPFLAGS) $(CPPFLAGS) $(CFLAGS) $(WARNFLAGS) $(LDFLAGS) tests/delta_test.c src/aln_mummer_delta.c src/io.c src/sha256.c src/util.c src/dna.c src/index.c $(LDLIBS) -o "$@"
check-python:
	$(PYTHON) -c 'import sys; sys.exit("Python 3.8+ is required for tests and helper commands" if sys.version_info < (3, 8) else 0)'
check test: check-python $(TARGET) $(OBJDIR)/index_test $(OBJDIR)/delta_test
	"$(abspath $(OBJDIR))/index_test"
	"$(abspath $(OBJDIR))/delta_test" tests/data/conflict/A.fa tests/data/conflict/A.gff3 tests/data/conflict/B.fa tests/data/reverse/B.gff3 tests/data/v04/delta/plus.delta tests/data/v04/delta/reverse.delta
	TEVOX_BIN="$(abspath $(TARGET))" PYTHON="$(PYTHON)" bash ./tests/run_tests.sh
asan:
	ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 $(MAKE) OBJDIR=build/asan TARGET=build/asan/tevox CFLAGS="-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer" LDFLAGS="-fsanitize=address,undefined" check
ultrashort-scan: $(OBJDIR)/tevox-ultrashort-scan
$(OBJDIR)/tevox-ultrashort-scan: scripts/tevox_ultrashort_scan.cpp
	mkdir -p "$(dir $@)"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(LDFLAGS) "$<" -o "$@"
install-ultrashort: install ultrashort-scan
	install -m 0755 "$(OBJDIR)/tevox-ultrashort-scan" "$(DESTDIR)$(BINDIR)/tevox-ultrashort-scan"
discover-scan: $(OBJDIR)/tevox-discover-scan
$(OBJDIR)/tevox-discover-scan: scripts/tevox_discover_scan.cpp
	mkdir -p "$(dir $@)"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(LDFLAGS) "$<" -o "$@"
install-discover: install discover-scan
	install -m 0755 "$(OBJDIR)/tevox-discover-scan" "$(DESTDIR)$(BINDIR)/tevox-discover-scan"
host-scan: $(OBJDIR)/tevox-host-scan
$(OBJDIR)/tevox-host-scan: scripts/tevox_host_scan.cpp
	mkdir -p "$(dir $@)"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(LDFLAGS) "$<" -o "$@"
install-host: install host-scan
	install -m 0755 "$(OBJDIR)/tevox-host-scan" "$(DESTDIR)$(BINDIR)/tevox-host-scan"
continuity-scan: $(OBJDIR)/tevox-continuity-scan
$(OBJDIR)/tevox-continuity-scan: scripts/tevox_continuity_scan.cpp
	mkdir -p "$(dir $@)"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(LDFLAGS) "$<" -o "$@"
install-continuity: install continuity-scan
	install -m 0755 "$(OBJDIR)/tevox-continuity-scan" "$(DESTDIR)$(BINDIR)/tevox-continuity-scan"
period-scan: $(OBJDIR)/tevox-period-scan
$(OBJDIR)/tevox-period-scan: scripts/tevox_period_scan.cpp scripts/tevox_ultrashort_scan.cpp
	mkdir -p "$(dir $@)"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(LDFLAGS) "$<" -o "$@"
install-period: install period-scan
	install -m 0755 "$(OBJDIR)/tevox-period-scan" "$(DESTDIR)$(BINDIR)/tevox-period-scan"
ancient-scan: $(OBJDIR)/tevox-ancient-scan
$(OBJDIR)/tevox-ancient-scan: scripts/tevox_ancient_scan.cpp
	mkdir -p "$(dir $@)"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(LDFLAGS) "$<" -o "$@"
install-ancient: install ancient-scan
	install -m 0755 "$(OBJDIR)/tevox-ancient-scan" "$(DESTDIR)$(BINDIR)/tevox-ancient-scan"
ancestor-scan: $(OBJDIR)/tevox-ancestor-scan
$(OBJDIR)/tevox-ancestor-scan: scripts/tevox_ancestor_scan.cpp
	mkdir -p "$(dir $@)"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(LDFLAGS) "$<" -o "$@"
install-ancestor: install ancestor-scan
	install -m 0755 "$(OBJDIR)/tevox-ancestor-scan" "$(DESTDIR)$(BINDIR)/tevox-ancestor-scan"
install: $(TARGET)
	install -d "$(DESTDIR)$(BINDIR)"
	install -m 0755 "$(TARGET)" "$(DESTDIR)$(BINDIR)/tevox"
	install -m 0755 scripts/tevox_phylo.py "$(DESTDIR)$(BINDIR)/tevox-phylo"
	install -m 0644 scripts/tevox_nj.py "$(DESTDIR)$(BINDIR)/tevox_nj.py"
	install -m 0644 scripts/tevox_quartets.py "$(DESTDIR)$(BINDIR)/tevox_quartets.py"
	install -m 0644 scripts/tevox_compatibility.py "$(DESTDIR)$(BINDIR)/tevox_compatibility.py"
	install -m 0644 scripts/tevox_orthology.py "$(DESTDIR)$(BINDIR)/tevox_orthology.py"
	install -m 0644 scripts/tevox_chains.py "$(DESTDIR)$(BINDIR)/tevox_chains.py"
	install -m 0644 scripts/tevox_anchors.py "$(DESTDIR)$(BINDIR)/tevox_anchors.py"
	install -m 0644 scripts/tevox_junctions.py "$(DESTDIR)$(BINDIR)/tevox_junctions.py"
	install -m 0644 scripts/tevox_direct.py "$(DESTDIR)$(BINDIR)/tevox_direct.py"
	install -m 0755 scripts/tevox_orthology.py "$(DESTDIR)$(BINDIR)/tevox-orthology"
	install -m 0755 scripts/tevox_fragments.py "$(DESTDIR)$(BINDIR)/tevox-fragments"
	install -m 0755 scripts/tevox_refine.py "$(DESTDIR)$(BINDIR)/tevox-refine"
	install -m 0755 scripts/tevox_verify.py "$(DESTDIR)$(BINDIR)/tevox-verify"
	install -m 0755 scripts/tevox_remap.py "$(DESTDIR)$(BINDIR)/tevox-remap"
	install -m 0755 scripts/tevox_tree.py "$(DESTDIR)$(BINDIR)/tevox-tree"
	install -m 0755 scripts/tevox_distant.py "$(DESTDIR)$(BINDIR)/tevox-distant"
	install -m 0755 scripts/tevox_score_audit.py "$(DESTDIR)$(BINDIR)/tevox-score-audit"
	install -m 0755 scripts/tevox_benchmark.py "$(DESTDIR)$(BINDIR)/tevox-benchmark"
	install -m 0755 scripts/tevox_export_training.py "$(DESTDIR)$(BINDIR)/tevox-export-training"
	install -m 0755 scripts/tevox_split_audit.py "$(DESTDIR)$(BINDIR)/tevox-split-audit"
	install -m 0755 scripts/tevox_ancient.py "$(DESTDIR)$(BINDIR)/tevox-ancient"
	install -m 0644 scripts/tevox_reciprocal.py "$(DESTDIR)$(BINDIR)/tevox_reciprocal.py"
	install -m 0644 scripts/tevox_windows.py "$(DESTDIR)$(BINDIR)/tevox_windows.py"
	install -m 0755 scripts/tevox_bridge_check.py "$(DESTDIR)$(BINDIR)/tevox-bridge-check"
	install -m 0644 scripts/tevox_locate.py "$(DESTDIR)$(BINDIR)/tevox_locate.py"
	install -m 0755 scripts/tevox_bridge.py "$(DESTDIR)$(BINDIR)/tevox-bridge"
	install -m 0755 scripts/tevox_locate.py "$(DESTDIR)$(BINDIR)/tevox-locate"
	install -m 0755 scripts/tevox_reciprocal.py "$(DESTDIR)$(BINDIR)/tevox-reciprocal"
	install -m 0755 scripts/tevox_joint.py "$(DESTDIR)$(BINDIR)/tevox-joint"
	install -m 0644 scripts/tevox_bridge.py "$(DESTDIR)$(BINDIR)/tevox_bridge.py"
	install -m 0644 scripts/tevox_bridge_check.py "$(DESTDIR)$(BINDIR)/tevox_bridge_check.py"
	install -m 0644 scripts/tevox_remap.py "$(DESTDIR)$(BINDIR)/tevox_remap.py"
	install -m 0755 scripts/tevox_multihop.py "$(DESTDIR)$(BINDIR)/tevox-multihop"
	install -m 0755 scripts/tevox_copy.py "$(DESTDIR)$(BINDIR)/tevox-copy"
	install -m 0755 scripts/tevox_relic.py "$(DESTDIR)$(BINDIR)/tevox-relic"
	install -m 0644 scripts/tevox_multihop.py "$(DESTDIR)$(BINDIR)/tevox_multihop.py"
	install -m 0755 scripts/tevox_relay.py "$(DESTDIR)$(BINDIR)/tevox-relay"
	install -m 0644 scripts/tevox_relay.py "$(DESTDIR)$(BINDIR)/tevox_relay.py"
	install -m 0644 scripts/tevox_relic.py "$(DESTDIR)$(BINDIR)/tevox_relic.py"
	install -m 0755 scripts/tevox_ancestor.py "$(DESTDIR)$(BINDIR)/tevox-ancestor"
	install -m 0755 scripts/tevox_denovo.py "$(DESTDIR)$(BINDIR)/tevox-denovo"
	install -m 0755 scripts/tevox_alias.py "$(DESTDIR)$(BINDIR)/tevox-alias"
	install -m 0755 scripts/tevox_concordance.py "$(DESTDIR)$(BINDIR)/tevox-concordance"
	install -m 0755 scripts/tevox_mosaic.py "$(DESTDIR)$(BINDIR)/tevox-mosaic"
	install -m 0644 scripts/tevox_mosaic.py "$(DESTDIR)$(BINDIR)/tevox_mosaic.py"
	install -m 0644 scripts/tevox_transcripts.py "$(DESTDIR)$(BINDIR)/tevox_transcripts.py"
	install -m 0644 scripts/tevox_ultrashort.py "$(DESTDIR)$(BINDIR)/tevox_ultrashort.py"
	install -m 0755 scripts/tevox_ultrashort.py "$(DESTDIR)$(BINDIR)/tevox-ultrashort"
	install -m 0755 scripts/tevox_origin.py "$(DESTDIR)$(BINDIR)/tevox-origin"
	install -m 0755 scripts/tevox_families.py "$(DESTDIR)$(BINDIR)/tevox-families"
	install -m 0755 scripts/tevox_discover.py "$(DESTDIR)$(BINDIR)/tevox-discover"
	install -m 0755 scripts/tevox_breakpoint.py "$(DESTDIR)$(BINDIR)/tevox-breakpoint"
	install -m 0755 scripts/tevox_host.py "$(DESTDIR)$(BINDIR)/tevox-host"
	install -m 0755 scripts/tevox_continuity.py "$(DESTDIR)$(BINDIR)/tevox-continuity"
	install -m 0755 scripts/tevox_replicate.py "$(DESTDIR)$(BINDIR)/tevox-replicate"
	install -m 0755 scripts/tevox_structural.py "$(DESTDIR)$(BINDIR)/tevox-structural"
	install -m 0644 scripts/tevox_structural.py "$(DESTDIR)$(BINDIR)/tevox_structural.py"
	install -m 0755 scripts/tevox_graph.py "$(DESTDIR)$(BINDIR)/tevox-graph"
	install -m 0755 scripts/tevox_nonauto.py "$(DESTDIR)$(BINDIR)/tevox-nonauto"
	install -m 0644 scripts/tevox_reads.py "$(DESTDIR)$(BINDIR)/tevox_reads.py"
	install -m 0755 scripts/tevox_mixture.py "$(DESTDIR)$(BINDIR)/tevox-mixture"
	install -m 0755 scripts/tevox_reads.py "$(DESTDIR)$(BINDIR)/tevox-reads"
	install -m 0755 scripts/tevox_purify.py "$(DESTDIR)$(BINDIR)/tevox-purify"
	install -m 0755 scripts/tevox_period.py "$(DESTDIR)$(BINDIR)/tevox-period"
uninstall:
	rm -f "$(DESTDIR)$(BINDIR)/tevox-mixture" "$(DESTDIR)$(BINDIR)/tevox_reads.py"
	rm -f "$(DESTDIR)$(BINDIR)/tevox_structural.py" "$(DESTDIR)$(BINDIR)/tevox-graph" "$(DESTDIR)$(BINDIR)/tevox-nonauto" "$(DESTDIR)$(BINDIR)/tevox-reads"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-structural" "$(DESTDIR)$(BINDIR)/tevox-purify"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-continuity" "$(DESTDIR)$(BINDIR)/tevox-continuity-scan" "$(DESTDIR)$(BINDIR)/tevox-replicate"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-breakpoint" "$(DESTDIR)$(BINDIR)/tevox-host" "$(DESTDIR)$(BINDIR)/tevox-host-scan" "$(DESTDIR)$(BINDIR)/tevox-period" "$(DESTDIR)$(BINDIR)/tevox-period-scan"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-families" "$(DESTDIR)$(BINDIR)/tevox-discover" "$(DESTDIR)$(BINDIR)/tevox-discover-scan"
	rm -f "$(DESTDIR)$(BINDIR)/tevox_mosaic.py" "$(DESTDIR)$(BINDIR)/tevox_ultrashort.py" "$(DESTDIR)$(BINDIR)/tevox_transcripts.py" "$(DESTDIR)$(BINDIR)/tevox-ultrashort" "$(DESTDIR)$(BINDIR)/tevox-ultrashort-scan" "$(DESTDIR)$(BINDIR)/tevox-origin"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-alias" "$(DESTDIR)$(BINDIR)/tevox-concordance" "$(DESTDIR)$(BINDIR)/tevox-mosaic"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-ancestor" "$(DESTDIR)$(BINDIR)/tevox-ancestor-scan" "$(DESTDIR)$(BINDIR)/tevox-denovo"
	rm -f "$(DESTDIR)$(BINDIR)/tevox_relay.py" "$(DESTDIR)$(BINDIR)/tevox_relic.py"
	rm -f "$(DESTDIR)$(BINDIR)/tevox_multihop.py" "$(DESTDIR)$(BINDIR)/tevox-relay"
	rm -f "$(DESTDIR)$(BINDIR)/tevox_bridge.py" "$(DESTDIR)$(BINDIR)/tevox_bridge_check.py" "$(DESTDIR)$(BINDIR)/tevox_remap.py"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-multihop" "$(DESTDIR)$(BINDIR)/tevox-copy" "$(DESTDIR)$(BINDIR)/tevox-relic"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-bridge-check" "$(DESTDIR)$(BINDIR)/tevox_reciprocal.py" "$(DESTDIR)$(BINDIR)/tevox_windows.py"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-bridge" "$(DESTDIR)$(BINDIR)/tevox_locate.py"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-locate" "$(DESTDIR)$(BINDIR)/tevox-reciprocal" "$(DESTDIR)$(BINDIR)/tevox-joint"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-ancient" "$(DESTDIR)$(BINDIR)/tevox-ancient-scan"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-refine" "$(DESTDIR)$(BINDIR)/tevox-verify" "$(DESTDIR)$(BINDIR)/tevox-remap"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-orthology" "$(DESTDIR)$(BINDIR)/tevox-fragments" "$(DESTDIR)$(BINDIR)/tevox_orthology.py" "$(DESTDIR)$(BINDIR)/tevox_chains.py" "$(DESTDIR)$(BINDIR)/tevox_anchors.py" "$(DESTDIR)$(BINDIR)/tevox_junctions.py" "$(DESTDIR)$(BINDIR)/tevox_direct.py"
	rm -f "$(DESTDIR)$(BINDIR)/tevox-distant" "$(DESTDIR)$(BINDIR)/tevox-tree" "$(DESTDIR)$(BINDIR)/tevox_nj.py" "$(DESTDIR)$(BINDIR)/tevox_quartets.py" "$(DESTDIR)$(BINDIR)/tevox_compatibility.py"
	rm -f "$(DESTDIR)$(BINDIR)/tevox" "$(DESTDIR)$(BINDIR)/tevox-phylo" "$(DESTDIR)$(BINDIR)/tevox-score-audit" "$(DESTDIR)$(BINDIR)/tevox-benchmark" "$(DESTDIR)$(BINDIR)/tevox-export-training" "$(DESTDIR)$(BINDIR)/tevox-split-audit"
clean:
	$(RM) "$(OBJDIR)/tevox-continuity-scan" "$(OBJDIR)/tevox-period-scan" "$(OBJDIR)/tevox-host-scan" "$(OBJDIR)/tevox-discover-scan" "$(OBJDIR)/tevox-ultrashort-scan" "$(OBJDIR)/tevox-ancestor-scan" "$(OBJDIR)/tevox-ancient-scan" $(OBJECTS) $(OBJECTS:.o=.d) "$(TARGET)" "$(OBJDIR)/index_test" "$(OBJDIR)/delta_test"
macos:
	PYTHON="$(PYTHON)" sh scripts/build-macos.sh
macos-universal:
	PYTHON="$(PYTHON)" sh scripts/build-macos.sh --universal
macos-package:
	PYTHON="$(PYTHON)" sh scripts/package-macos.sh --universal
macos-install:
	PYTHON="$(PYTHON)" sh scripts/install-macos.sh --prefix "$(MACOS_PREFIX)"
macos-uninstall:
	@test -n "$(strip $(MACOS_PREFIX))" || { echo "MACOS_PREFIX must be set" >&2; exit 1; }
	$(MAKE) uninstall BINDIR="$(MACOS_PREFIX)/bin"
