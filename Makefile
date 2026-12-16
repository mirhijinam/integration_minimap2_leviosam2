CFLAGS=		-g -Wall -O2 -Wc++-compat #-fsanitize=address #-Wextra
CPPFLAGS=	-DHAVE_KALLOC
INCLUDES=
OBJS=		kthread.o kalloc.o misc.o bseq.o sketch.o sdust.o options.o index.o \
			lchain.o align.o hit.o seed.o jump.o linked_vcf_list.o map.o format.o pe.o esterr.o splitidx.o \
			ksw2_ll_sse.o
PROG=		minimap2
PROG_EXTRA=	sdust minimap2-lite
LIFT_TESTS=	test_lift lift_sam
LIBS=		-lm -lz -lpthread -lhts

# htslib из homebrew для clang.
ifeq ($(shell uname -s),Darwin)
	BREW_PREFIX := $(shell brew --prefix 2>/dev/null)
	ifneq ($(wildcard $(BREW_PREFIX)/include/htslib/hts.h),)
		INCLUDES += -I$(BREW_PREFIX)/include
		LIBS += -L$(BREW_PREFIX)/lib
	endif
endif

ifneq ($(aarch64),)
	arm_neon=1
endif

ifeq ($(arm_neon),) # if arm_neon is not defined
ifeq ($(sse2only),) # if sse2only is not defined
	OBJS+=ksw2_extz2_sse41.o ksw2_extd2_sse41.o ksw2_exts2_sse41.o ksw2_extz2_sse2.o ksw2_extd2_sse2.o ksw2_exts2_sse2.o ksw2_dispatch.o
else                # if sse2only is defined
	OBJS+=ksw2_extz2_sse.o ksw2_extd2_sse.o ksw2_exts2_sse.o
endif
else				# if arm_neon is defined
	OBJS+=ksw2_extz2_neon.o ksw2_extd2_neon.o ksw2_exts2_neon.o
    INCLUDES+=-Isse2neon
ifeq ($(aarch64),)	#if aarch64 is not defined
	CFLAGS+=-D_FILE_OFFSET_BITS=64 -mfpu=neon -fsigned-char
else				#if aarch64 is defined
	CFLAGS+=-D_FILE_OFFSET_BITS=64 -fsigned-char
endif
endif

ifneq ($(asan),)
	CFLAGS+=-fsanitize=address
	LIBS+=-fsanitize=address -ldl
endif

ifneq ($(tsan),)
	CFLAGS+=-fsanitize=thread
	LIBS+=-fsanitize=thread -ldl
endif

.PHONY:all extra clean depend
.SUFFIXES:.c .o

.c.o:
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

all:$(PROG)

extra:all $(PROG_EXTRA)

MAIN_OBJS = main.o
LINK = $(CC)
ifeq ($(LEVIOSAM),1)
	LS2_DIR = tools/integrate-liftover/leviosam2
	LIFT_OBJS = lift_ls2.o chain.ls2.o cigar.ls2.o
	MAIN_OBJS = main.ls2.o map.ls2.o format.ls2.o $(LIFT_OBJS)
	LINK = $(CXX)

# Версии с переносом линкуем перед обычной C-библиотекой libminimap2.a.
main.ls2.o map.ls2.o format.ls2.o: %.ls2.o: %.c
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) -DMM_HAVE_LEVIOSAM $< -o $@

lift_ls2.o: lift_ls2.cpp lift.h minimap.h $(LS2_DIR)/chain.hpp Makefile
chain.ls2.o: $(LS2_DIR)/chain.cpp $(LS2_DIR)/chain.hpp $(LS2_DIR)/cigar.hpp Makefile
cigar.ls2.o: $(LS2_DIR)/cigar.cpp $(LS2_DIR)/cigar.hpp Makefile
$(LIFT_OBJS):
		$(CXX) -c $(filter-out -Wc++-compat,$(CFLAGS)) $(CXXFLAGS) -std=c++17 $(INCLUDES) -I$(LS2_DIR) $< -o $@

$(addsuffix .o,$(LIFT_TESTS)): %.o: test/%.c lift.h minimap.h Makefile
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) -I. $< -o $@

$(LIFT_TESTS): %: %.o $(LIFT_OBJS) libminimap2.a
		$(CXX) $(CFLAGS) $^ -o $@ $(LIBS)
else
.PHONY: $(LIFT_TESTS)
$(LIFT_TESTS):
		@echo "$@ requires make LEVIOSAM=1 $@" >&2
		@exit 1
endif

# При смене режима перелинковываем minimap2, даже если все .o старше него.
ifneq ($(shell cat .minimap2.mode 2>/dev/null),$(MAIN_OBJS))
.PHONY: minimap2
endif

minimap2:$(MAIN_OBJS) libminimap2.a
		$(LINK) $(CFLAGS) $^ -o $@ $(LIBS)
		@echo $(MAIN_OBJS) > .$@.mode

minimap2-lite:example.o libminimap2.a
		$(CC) $(CFLAGS) $< -o $@ -L. -lminimap2 $(LIBS)

# Сначала собираем новый архив, чтобы в нём не остались устаревшие модули.
libminimap2.a:$(OBJS) Makefile
		$(AR) -csr $@.tmp $(OBJS) && mv $@.tmp $@

sdust:sdust.c kalloc.o kalloc.h kdq.h kvec.h kseq.h ketopt.h sdust.h linked_vcf_list.h
		$(CC) -D_SDUST_MAIN $(CFLAGS) $< kalloc.o -o $@ -lz

# SSE-specific targets on x86/x86_64

ifeq ($(arm_neon),)   # if arm_neon is defined, compile this target with the default setting (i.e. no -msse2)
ksw2_ll_sse.o:ksw2_ll_sse.c ksw2.h kalloc.h
		$(CC) -c $(CFLAGS) -msse2 $(CPPFLAGS) $(INCLUDES) $< -o $@
endif

ksw2_extz2_sse41.o:ksw2_extz2_sse.c ksw2.h kalloc.h
		$(CC) -c $(CFLAGS) -msse4.1 $(CPPFLAGS) -DKSW_CPU_DISPATCH $(INCLUDES) $< -o $@

ksw2_extz2_sse2.o:ksw2_extz2_sse.c ksw2.h kalloc.h
		$(CC) -c $(CFLAGS) -msse2 -mno-sse4.1 $(CPPFLAGS) -DKSW_CPU_DISPATCH -DKSW_SSE2_ONLY $(INCLUDES) $< -o $@

ksw2_extd2_sse41.o:ksw2_extd2_sse.c ksw2.h kalloc.h
		$(CC) -c $(CFLAGS) -msse4.1 $(CPPFLAGS) -DKSW_CPU_DISPATCH $(INCLUDES) $< -o $@

ksw2_extd2_sse2.o:ksw2_extd2_sse.c ksw2.h kalloc.h
		$(CC) -c $(CFLAGS) -msse2 -mno-sse4.1 $(CPPFLAGS) -DKSW_CPU_DISPATCH -DKSW_SSE2_ONLY $(INCLUDES) $< -o $@

ksw2_exts2_sse41.o:ksw2_exts2_sse.c ksw2.h kalloc.h
		$(CC) -c $(CFLAGS) -msse4.1 $(CPPFLAGS) -DKSW_CPU_DISPATCH $(INCLUDES) $< -o $@

ksw2_exts2_sse2.o:ksw2_exts2_sse.c ksw2.h kalloc.h
		$(CC) -c $(CFLAGS) -msse2 -mno-sse4.1 $(CPPFLAGS) -DKSW_CPU_DISPATCH -DKSW_SSE2_ONLY $(INCLUDES) $< -o $@

ksw2_dispatch.o:ksw2_dispatch.c ksw2.h
		$(CC) -c $(CFLAGS) -msse4.1 $(CPPFLAGS) -DKSW_CPU_DISPATCH $(INCLUDES) $< -o $@

# NEON-specific targets on ARM

ksw2_extz2_neon.o:ksw2_extz2_sse.c ksw2.h kalloc.h
		$(CC) -c $(CFLAGS) $(CPPFLAGS) -DKSW_SSE2_ONLY -D__SSE2__ $(INCLUDES) $< -o $@

ksw2_extd2_neon.o:ksw2_extd2_sse.c ksw2.h kalloc.h
		$(CC) -c $(CFLAGS) $(CPPFLAGS) -DKSW_SSE2_ONLY -D__SSE2__ $(INCLUDES) $< -o $@

ksw2_exts2_neon.o:ksw2_exts2_sse.c ksw2.h kalloc.h
		$(CC) -c $(CFLAGS) $(CPPFLAGS) -DKSW_SSE2_ONLY -D__SSE2__ $(INCLUDES) $< -o $@

# other non-file targets

clean:
		rm -fr gmon.out .minimap2.mode libminimap2.a.tmp *.o a.out $(PROG) $(PROG_EXTRA) $(LIFT_TESTS) *~ *.a *.dSYM build dist mappy*.so mappy.c python/mappy.c mappy.egg*

depend:
		(LC_ALL=C; export LC_ALL; makedepend -Y -- $(CFLAGS) $(CPPFLAGS) -- *.c)

# DO NOT DELETE

align.o: minimap.h mmpriv.h bseq.h kseq.h ksw2.h kalloc.h
bseq.o: bseq.h kvec.h kalloc.h kseq.h
esterr.o: mmpriv.h minimap.h bseq.h kseq.h
example.o: minimap.h kseq.h
format.o format.ls2.o: kalloc.h mmpriv.h minimap.h bseq.h kseq.h lift.h
hit.o: mmpriv.h minimap.h bseq.h kseq.h kalloc.h khash.h
index.o: kthread.h bseq.h minimap.h mmpriv.h kseq.h ksw2.h kalloc.h kvec.h
index.o: khash.h ksort.h
jump.o: mmpriv.h minimap.h bseq.h kseq.h
kalloc.o: kalloc.h
ksw2_extd2_sse.o: ksw2.h kalloc.h
ksw2_exts2_sse.o: ksw2.h kalloc.h
ksw2_extz2_sse.o: ksw2.h kalloc.h
ksw2_ll_sse.o: ksw2.h kalloc.h
kthread.o: kthread.h
lchain.o: mmpriv.h minimap.h bseq.h kseq.h kalloc.h krmq.h
main.o main.ls2.o: bseq.h minimap.h mmpriv.h kseq.h ketopt.h lift.h
map.o map.ls2.o: kthread.h kvec.h kalloc.h sdust.h mmpriv.h minimap.h bseq.h kseq.h lift.h
map.o map.ls2.o: khash.h ksort.h
misc.o: mmpriv.h minimap.h bseq.h kseq.h ksort.h
options.o: mmpriv.h minimap.h bseq.h kseq.h
pe.o: mmpriv.h minimap.h bseq.h kseq.h kvec.h kalloc.h ksort.h
sdust.o: kalloc.h kdq.h kvec.h sdust.h
seed.o: mmpriv.h minimap.h bseq.h kseq.h kalloc.h ksort.h
linked_vcf_list.o: mmpriv.h minimap.h linked_vcf_list.h
sketch.o: kvec.h kalloc.h mmpriv.h minimap.h bseq.h kseq.h linked_vcf_list.h
splitidx.o: mmpriv.h minimap.h bseq.h kseq.h
