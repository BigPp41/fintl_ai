# rhf-lib Makefile
# Builds a shared library (librhf.so) and a test executable

FC      = gfortran
FFLAGS  = -O2 -Wall -Wextra -fPIC -std=f2008 -fimplicit-none
LDFLAGS = -shared
LIBNAME = librhf.so

SRCDIR  = src
BUILDDIR = build

# Source files in dependency order (modules must come before their users)
SRCS = $(SRCDIR)/precision.f90 \
       $(SRCDIR)/boys.f90 \
       $(SRCDIR)/basis.f90 \
       $(SRCDIR)/overlap.f90 \
       $(SRCDIR)/kinetic.f90 \
       $(SRCDIR)/nuclear.f90 \
       $(SRCDIR)/eri.f90 \
       $(SRCDIR)/integrals.f90

OBJS = $(patsubst $(SRCDIR)/%.f90,$(BUILDDIR)/%.o,$(SRCS))

TEST_SRC = $(SRCDIR)/main.f90
TEST_EXE = rhf_test

.PHONY: all lib test clean

all: lib test

# Shared library for FFI (Python, Java, etc.)
lib: $(BUILDDIR) $(LIBNAME)

$(LIBNAME): $(OBJS)
	$(FC) $(LDFLAGS) -o $@ $^

# Test executable
test: $(BUILDDIR) $(TEST_EXE)

$(TEST_EXE): $(OBJS) $(BUILDDIR)/main.o
	$(FC) $(FFLAGS) -o $@ $^

# Compile .f90 -> .o with module output to build/
$(BUILDDIR)/%.o: $(SRCDIR)/%.f90 | $(BUILDDIR)
	$(FC) $(FFLAGS) -J$(BUILDDIR) -I$(BUILDDIR) -c $< -o $@

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

clean:
	rm -rf $(BUILDDIR) $(LIBNAME) $(TEST_EXE) *.mod

# Dependencies (module USE ordering)
$(BUILDDIR)/boys.o:       $(BUILDDIR)/precision.o
$(BUILDDIR)/basis.o:      $(BUILDDIR)/precision.o
$(BUILDDIR)/overlap.o:    $(BUILDDIR)/precision.o $(BUILDDIR)/basis.o
$(BUILDDIR)/kinetic.o:    $(BUILDDIR)/precision.o $(BUILDDIR)/basis.o $(BUILDDIR)/overlap.o
$(BUILDDIR)/nuclear.o:    $(BUILDDIR)/precision.o $(BUILDDIR)/basis.o $(BUILDDIR)/boys.o
$(BUILDDIR)/eri.o:        $(BUILDDIR)/precision.o $(BUILDDIR)/basis.o $(BUILDDIR)/boys.o
$(BUILDDIR)/integrals.o:  $(BUILDDIR)/precision.o $(BUILDDIR)/basis.o $(BUILDDIR)/overlap.o $(BUILDDIR)/kinetic.o $(BUILDDIR)/nuclear.o $(BUILDDIR)/eri.o
$(BUILDDIR)/main.o:       $(BUILDDIR)/precision.o $(BUILDDIR)/basis.o $(BUILDDIR)/integrals.o
