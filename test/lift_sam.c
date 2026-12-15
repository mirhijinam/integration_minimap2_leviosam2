/* Сверка адаптера с внешним LevioSAM2 на одних и тех же записях SAM/BAM. */
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <htslib/sam.h>
#include "lift.h"

/* Проверяем, что индекс состоит из одной части, и строим таблицу поиска по имени. */
static mm_idx_t *open_index(const char *path)
{
	FILE *fp = fopen(path, "rb");
	mm_idx_t *mi;
	if (!fp) {
		perror(path);
		return 0;
	}
	mi = mm_idx_load(fp);
	if (!mi || fgetc(fp) != EOF || ferror(fp) || mm_idx_index_name(mi) != 0) {
		fprintf(stderr, "expected a single index with unique names: %s\n", path);
		mm_idx_destroy(mi);
		mi = 0;
	}
	fclose(fp);
	return mi;
}

/* Переносим готовое выравнивание через mm_lift_reg и печатаем QNAME, RNAME, POS и CIGAR. */
static int dump_record(const mm_lift_t *lf, const mm_idx_t *mi, const sam_hdr_t *hdr,
		       const bam1_t *record, int all)
{
	const bam1_core_t *core = &record->core;
	const char *name = bam_get_qname(record);
	const uint32_t *cigar = bam_get_cigar(record);
	uint32_t i, first = 0, last = core->n_cigar;
	int rid, ret, side, qlen;
	int64_t hard[2] = {0, 0}, soft[2] = {0, 0}, read_len;
	hts_pos_t end;
	mm_reg1_t r = {0};
	if (!all && (core->flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY))) return 0;
	if (core->flag & BAM_FUNMAP) {
		printf("%s\t*\t0\t*\n", name);
		return 0;
	}
	if (core->tid < 0 || core->tid >= sam_hdr_nref(hdr) || last == 0 || last > INT_MAX) return -1;
	rid = mm_idx_name2id(mi, sam_hdr_tid2name(hdr, core->tid));
	end = bam_endpos(record);
	if (rid < 0 || core->pos < 0 || end > INT32_MAX || end <= core->pos) return -1;
	/* В mm_reg1_t клиппирование задаётся границами рида. Длины H запоминаем
	 * отдельно, чтобы при печати сохранить их как H. */
	for (side = 0; side < 2; ++side) {
		while (first < last) {
			uint32_t cg = cigar[side ? last - 1 : first];
			uint32_t op = bam_cigar_op(cg), len = bam_cigar_oplen(cg);
			if (len == 0) return -1;
			if (op == BAM_CHARD_CLIP) hard[side] += len;
			else if (op == BAM_CSOFT_CLIP) soft[side] += len;
			else break;
			if (side) --last;
			else ++first;
		}
	}
	if (first == last) return -1;
	read_len = bam_cigar2qlen(last - first, cigar + first) + hard[0] + hard[1] + soft[0] + soft[1];
	if (read_len > INT32_MAX) return -1;
	qlen = (int)read_len;
	r.rid = rid, r.rs = core->pos, r.re = end;
	r.p = (mm_extra_t*)calloc(1, sizeof(mm_extra_t) + (last - first) * sizeof(*cigar));
	if (!r.p) return -1;
	r.p->n_cigar = last - first;
	r.p->capacity = sizeof(mm_extra_t) / sizeof(uint32_t) + r.p->n_cigar;
	memcpy(r.p->cigar, cigar + first, r.p->n_cigar * sizeof(*cigar));
	r.rev = !!(core->flag & BAM_FREVERSE);
	// В CIGAR операции идут по референсу, а qs и qe отсчитываются от начала исходного рида.
	r.qs = hard[r.rev] + soft[r.rev];
	r.qe = qlen - hard[!r.rev] - soft[!r.rev];
	ret = mm_lift_reg(lf, &r, 0);
	if (ret == MM_LIFT_UNLIFTABLE) printf("%s\t*\t0\t*\n", name);
	else if (ret != MM_LIFT_ERR) {
		int left_soft = (r.rev ? qlen - r.qe : r.qs) - hard[0];
		int right_soft = (r.rev ? r.qs : qlen - r.qe) - hard[1];
		printf("%s\t%s\t%d\t", name, mi->seq[r.rid].name, r.rs + 1);
		if (hard[0]) printf("%dH", (int)hard[0]);
		if (left_soft) printf("%dS", left_soft);
		for (i = 0; i < r.p->n_cigar; ++i)
			printf("%u%c", bam_cigar_oplen(r.p->cigar[i]), bam_cigar_opchr(r.p->cigar[i]));
		if (right_soft) printf("%dS", right_soft);
		if (hard[1]) printf("%dH", (int)hard[1]);
		putchar('\n');
	}
	free(r.p);
	return ret == MM_LIFT_ERR ? -1 : 0;
}

/* Читаем SAM или BAM по одной записи и используем общую карту переноса для всего файла. */
static int dump_sam(const char *index, const char *chain, const char *input, int max_gap, int all)
{
	mm_idx_t *mi = open_index(index);
	mm_lift_t *lf;
	samFile *fp;
	sam_hdr_t *hdr;
	bam1_t *record;
	int ret = 1;
	if (!mi) return 1;
	lf = mm_lift_load(chain, mi, max_gap);
	fp = sam_open(input, "r");
	hdr = fp ? sam_hdr_read(fp) : 0;
	record = bam_init1();
	if (lf && hdr && record) {
		while ((ret = sam_read1(fp, hdr, record)) >= 0) {
			if (dump_record(lf, mi, hdr, record, all) < 0) {
				fprintf(stderr, "invalid input or lift failed for %s\n", bam_get_qname(record));
				ret = -2;
				break;
			}
		}
	} else fprintf(stderr, "could not load the chain or read %s\n", input);
	bam_destroy1(record);
	sam_hdr_destroy(hdr);
	if (fp && sam_close(fp) != 0) ret = -2;
	mm_lift_destroy(lf);
	mm_idx_destroy(mi);
	return ret == -1 && fflush(stdout) == 0 ? 0 : 1;
}

int main(int argc, char **argv)
{
	int all = argc > 1 && strcmp(argv[1], "--all") == 0;
	char *end;
	long gap;
	if (argc != 5 + all) {
		fprintf(stderr, "Usage: %s [--all] INDEX CHAIN SAM_OR_BAM GAP\n", argv[0]);
		return 1;
	}
	argv += all;
	errno = 0;
	gap = strtol(argv[4], &end, 10);
	if (errno || end == argv[4] || *end || gap < 0 || gap > INT_MAX) {
		fprintf(stderr, "invalid gap: %s\n", argv[4]);
		return 1;
	}
	return dump_sam(argv[1], argv[2], argv[3], (int)gap, all);
}
