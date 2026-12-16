/* Модульные проверки mm_lift_load и mm_lift_reg на коротких цепочках. */
#define _POSIX_C_SOURCE 200809L
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <htslib/sam.h>
#include "lift.h"

#define CG(len, op) bam_cigar_gen(len, op)
#define COUNT(a) (sizeof(a) / sizeof((a)[0]))
#define CHECK(expr) do { \
	if (!(expr)) { fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #expr); exit(1); } \
} while (0)

/* Для проверки переноса достаточно имён и длин последовательностей без самих оснований. */
static mm_idx_t *make_test_index(void)
{
	const char *names[] = {"chr10", "segment"};
	const uint32_t lengths[] = {100, 30};
	mm_idx_t *mi = (mm_idx_t*)calloc(1, sizeof(*mi));
	uint32_t i;
	CHECK(mi);
	mi->n_seq = COUNT(names);
	mi->seq = (mm_idx_seq_t*)calloc(mi->n_seq, sizeof(*mi->seq));
	CHECK(mi->seq);
	for (i = 0; i < mi->n_seq; ++i) {
		mi->seq[i].name = strdup(names[i]);
		CHECK(mi->seq[i].name);
		mi->seq[i].len = lengths[i];
	}
	CHECK(mm_idx_index_name(mi) == 0);
	return mi;
}

/* Перед каждой проверкой записываем в один временный файл очередной вариант chain. */
static void write_chain(const char *path, const char *data)
{
	FILE *fp = fopen(path, "w");
	CHECK(fp);
	CHECK(fputs(data, fp) >= 0);
	CHECK(fclose(fp) == 0);
}

/* Буфер вмещает только 12M. При добавлении операций адаптер должен его расширить. */
static mm_reg1_t make_match(void)
{
	mm_reg1_t r = {0};
	size_t bytes = sizeof(mm_extra_t) + sizeof(uint32_t);
	r.rid = 1, r.rs = 6, r.re = 18, r.qe = 12;
	r.p = (mm_extra_t*)calloc(1, bytes);
	CHECK(r.p);
	r.p->capacity = bytes / sizeof(uint32_t), r.p->n_cigar = 1;
	r.p->cigar[0] = CG(12, BAM_CMATCH);
	r.p->dp_score = 73;
	return r;
}

static void test_single_block(const char *path, const mm_idx_t *mi)
{
	mm_reg1_t r = make_match();
	mm_lift_t *lf;
	int crossed;
	write_chain(path, "chain 30 segment 30 + 0 30 chr10 100 + 20 50 1\n30\n");
	lf = mm_lift_load(path, mi, 0);
	CHECK(lf && mm_lift_reg(lf, &r, &crossed) == MM_LIFT_OK && !crossed);
	CHECK(r.rid == 0 && r.rs == 26 && r.re == 38);
	CHECK(r.p->n_cigar == 1 && r.p->cigar[0] == CG(12, BAM_CMATCH));
	free(r.p);
	mm_lift_destroy(lf);
}

static void test_insertion(const char *path, const mm_idx_t *mi)
{
	mm_reg1_t r = make_match();
	mm_lift_t *lf;
	int crossed;
	write_chain(path, "chain 30 segment 30 + 0 30 chr10 100 + 20 48 1\n12 2 0\n16\n");
	// При нулевом пороге перенос должен завершиться отказом и сохранить исходный хит.
	lf = mm_lift_load(path, mi, 0);
	CHECK(lf && mm_lift_is_source_only(lf, 1) && !mm_lift_is_source_only(lf, 0));
	CHECK(mm_lift_reg(lf, &r, &crossed) == MM_LIFT_UNLIFTABLE && crossed);
	CHECK(r.rid == 1 && r.rs == 6 && r.re == 18 && r.p->cigar[0] == CG(12, BAM_CMATCH));
	mm_lift_destroy(lf);
	// При пороге 2 ожидаем на обратной цепи ДНК 6M2I4M с прежней оценкой DP.
	lf = mm_lift_load(path, mi, 2);
	CHECK(lf);
	r.rev = 1;
	CHECK(mm_lift_reg(lf, &r, &crossed) == MM_LIFT_OK && crossed);
	CHECK(r.rid == 0 && r.rs == 26 && r.re == 36 && r.p->n_cigar == 3);
	CHECK(r.p->cigar[0] == CG(6, BAM_CMATCH) && r.p->cigar[1] == CG(2, BAM_CINS));
	CHECK(r.p->cigar[2] == CG(4, BAM_CMATCH) && r.p->dp_score == 73);
	CHECK(mm_lift_reg(lf, &r, &crossed) == MM_LIFT_NOOP && !crossed);
	free(r.p);
	mm_lift_destroy(lf);
}

static void test_deletion_and_identity(const char *path, const mm_idx_t *mi)
{
	mm_reg1_t r = make_match();
	mm_lift_t *lf;
	int crossed;
	write_chain(path, "chain 30 segment 30 + 0 30 chr10 100 + 20 53 1\n12 0 3\n18\n\n"
	                  "chain 100 chr10 100 + 0 100 chr10 100 + 0 100 2\n100\n");
	lf = mm_lift_load(path, mi, 3);
	CHECK(lf && mm_lift_reg(lf, &r, &crossed) == MM_LIFT_OK && crossed);
	CHECK(r.rid == 0 && r.rs == 26 && r.re == 41 && r.p->n_cigar == 3);
	CHECK(r.p->cigar[0] == CG(6, BAM_CMATCH) && r.p->cigar[1] == CG(3, BAM_CDEL));
	CHECK(r.p->cigar[2] == CG(6, BAM_CMATCH));
	// Для chr10 есть явное тождественное соответствие, поэтому ожидаем OK.
	CHECK(mm_lift_reg(lf, &r, &crossed) == MM_LIFT_OK && !crossed);
	CHECK(r.rid == 0 && r.rs == 26 && r.re == 41 && r.p->n_cigar == 3);
	free(r.p);
	mm_lift_destroy(lf);
}

static void test_invalid_chains(const char *path, const mm_idx_t *mi)
{
	// Незавершённая запись, обратная ориентация в chain и пустой последний блок.
	write_chain(path, "chain 30 segment 30 + 0 30 chr10 100 + 20 48 1\n12 2 0\n");
	CHECK(!mm_lift_load(path, mi, 2));
	write_chain(path, "chain 30 segment 30 + 0 30 chr10 100 - 20 50 1\n30\n");
	CHECK(!mm_lift_load(path, mi, 2));
	write_chain(path, "chain 30 segment 30 + 0 30 chr10 100 + 20 48 1\n28 2 0\n0\n");
	CHECK(!mm_lift_load(path, mi, 2));
}

int main(int argc, char **argv)
{
	char path[] = "/tmp/mm2-ls2-test.XXXXXX";
	mm_idx_t *mi;
	int fd;
	if (argc != 1) {
		fprintf(stderr, "Usage: %s\n", argv[0]);
		return 1;
	}
	fd = mkstemp(path);
	CHECK(fd >= 0 && close(fd) == 0);
	mi = make_test_index();
	test_single_block(path, mi);
	test_insertion(path, mi);
	test_deletion_and_identity(path, mi);
	test_invalid_chains(path, mi);
	mm_idx_destroy(mi);
	CHECK(unlink(path) == 0);
	puts("ok: ChainMap gap limit, reverse read, insertion, deletion, identity and invalid input");
	return 0;
}
