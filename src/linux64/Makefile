# Makefile for Linux

EXE       = prst
LIB_GWNUM = ../../framework/gwnum/linux64/gwnum.a

COMPOBJS_COMMON = md5.o arithmetic.o arith_gwnum.o arith_ref.o group.o giant.o lucas.o config.o inputnum.o integer.o logging.o file.o container.o task.o exp.o fermat.o order.o pocklington.o lucasmul.o morrison.o proof.o testing.o support.o batch.o abc_parser.o
COMPOBJS   = $(COMPOBJS_COMMON) prst.o

# Source directories

VPATH     = ..:../../framework:../../framework/arithmetic

# insert proper dummy file to get _GWDATA data segment aligned
# on a 32 byte boundary.  Use proper dummyNN.o to do the alignment

DUMMY2 = ../../framework/gwnum/linux64/gwnum.ld
LIBS2  = -lm -lpthread -lstdc++ -lgmp -static

CC  = gcc
CXX = g++
CFLAGS   = -I.. -I../../framework/gwnum                                                -DGMP -DX86_64 -O2 -std=c99     -Wall -Wextra
CXXFLAGS = -I.. -I../../framework -I../../framework/arithmetic -I../../framework/gwnum -DGMP -DX86_64 -O2 -std=gnu++17 -Wall -Wextra
# the code is too noisy for all warnings
CXXFLAGS += -Wno-sign-compare -Wno-unused-parameter

#########################################################################

all: $(EXE)

$(EXE): $(COMPOBJS)
	$(CC) -o $@ $(COMPOBJS) $(LIB_GWNUM) $(DUMMY2) $(LIBS2)

clean:
	rm -f $(EXE) $(COMPOBJS)
